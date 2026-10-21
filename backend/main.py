"""
main.py — FastAPI application for Cancer Gene Network Explorer.

Startup sequence:
  1. Load graph from CSV (graph_loader.init_graph)
  2. Precompute baseline metrics (perturbation.precompute_baseline)
  3. Serve requests

Routes:
  GET  /api/graph/{cancer_type}  → GraphResponse
  POST /api/perturb              → PerturbResponse
"""
from __future__ import annotations

import csv
import asyncio
import json
import logging
import os
import re
from contextlib import asynccontextmanager
from pathlib import Path
from typing import Literal

from fastapi import FastAPI, HTTPException, Request, Response
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse
from fastapi.responses import FileResponse
from fastapi.staticfiles import StaticFiles
from starlette.concurrency import run_in_threadpool

import auth as auth_module
import graph_loader
import perturbation as perturb_module
import synergy as synergy_module
from analysis.attack_tolerance import analyze_attack_tolerance
from analysis.expression_correlation import analyze_structural_expression
from analysis.open_targets import open_targets
from models import (
    EdgeModel,
    AccountRequest,
    AuthResponse,
    CandidateDossierResponse,
    CandidateRowModel,
    CandidateTableResponse,
    LoginRequest,
    GraphResponse,
    NodeModel,
    PerturbRequest,
    PerturbResponse,
    PropagationResponse,
    SynergyRequest,
    SCOPE_FRAMING,
)
from propagation import compute_perturbation_propagation, compute_combinatorial_synergy

# ── Logging ───────────────────────────────────────────────────────────────────
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s  %(levelname)-8s  %(name)s — %(message)s",
)
logger = logging.getLogger(__name__)

_CANDIDATE_TABLE_CACHE: dict[tuple[str, str], tuple[int, list[CandidateRowModel]]] = {}
_CANDIDATE_SIMULATION_LOCKS: dict[tuple[str, str, str], asyncio.Lock] = {}


# ── Lifespan (replaces deprecated @app.on_event) ─────────────────────────────
@asynccontextmanager
async def lifespan(app: FastAPI):
    # ── Startup ──
    logger.info("=== Cancer Gene Network Explorer — startup ===")
    auth_module.initialize_auth_store()
    graph_loader.init_graph()                          # loads CSV → G
    perturb_module.precompute_baseline(graph_loader.G) # cache baseline metrics
    logger.info("=== Startup complete — ready to serve requests ===")
    yield
    # ── Shutdown ──
    logger.info("=== Shutting down ===")


# ── App ───────────────────────────────────────────────────────────────────────
app = FastAPI(
    title="Cancer Gene Network Explorer API",
    description=(
        "FastAPI backend for the Cancer Gene Network Explorer research dashboard. "
        "GenX is an Interactive Exploratory Network Analysis & Computational Hypothesis Generation Workbench. "
        "Its outputs prioritize candidate target combinations for downstream wet-lab validation, rather than serving as clinical diagnostic predictors."
    ),
    version="1.0.0",
    lifespan=lifespan,
)

# ── CORS ──────────────────────────────────────────────────────────────────────
app.add_middleware(
    CORSMiddleware,
    allow_origins=[
        "http://localhost:3000",   # React / Next.js dev server
        "http://localhost:5500",   # VS Code Live Server
        "http://127.0.0.1:5500",  # Live Server alternate
        "http://localhost:5173",   # Vite dev server
        "http://127.0.0.1:3000",
        "http://localhost:8000",   # Same-origin (static files served here)
        "http://127.0.0.1:8000",
        "null",                    # file:// origin (local dev fallback)
    ],
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
    expose_headers=["X-GenX-Scope"],
)


@app.middleware("http")
async def require_jwt_for_api(request: Request, call_next):
    """Protect analysis APIs while leaving registration and login public."""
    public_paths = {"/api/auth/register", "/api/auth/login"}
    if request.url.path.startswith("/api/") and request.url.path not in public_paths:
        authorization = request.headers.get("authorization", "")
        scheme, _, token = authorization.partition(" ")
        if scheme.lower() != "bearer" or not token:
            token = request.cookies.get("genx_access", "")
        if not token:
            return JSONResponse({"detail": "Sign in is required to use the GenX API."}, status_code=401)
        try:
            request.state.user = auth_module.decode_access_token(token)
        except HTTPException as exc:
            return JSONResponse({"detail": exc.detail}, status_code=exc.status_code)
    return await call_next(request)


@app.middleware("http")
async def attach_scope_header(request: Request, call_next):
    """Expose the exploratory-use scope on every API response, including list payloads."""
    response = await call_next(request)
    if request.url.path.startswith("/api/"):
        response.headers["X-GenX-Scope"] = SCOPE_FRAMING
    return response


@app.post("/api/auth/register", response_model=AuthResponse, tags=["Authentication"])
async def register_account(request: AccountRequest, response: Response):
    """Create an account for an institution and issue an eight-hour JWT."""
    user = auth_module.create_user(request.institution, request.email, request.password)
    _set_auth_cookie(response, auth_module.issue_access_token(user))
    return AuthResponse(user=user)


@app.post("/api/auth/login", response_model=AuthResponse, tags=["Authentication"])
async def login_account(request: LoginRequest, response: Response):
    """Authenticate with the institutional email and password."""
    user = auth_module.authenticate_user(request.email, request.password)
    _set_auth_cookie(response, auth_module.issue_access_token(user))
    return AuthResponse(user=user)


def _set_auth_cookie(response: Response, token: str) -> None:
    response.set_cookie(
        key="genx_access", value=token, httponly=True,
        secure=os.environ.get("GENX_COOKIE_SECURE", "false").lower() == "true",
        samesite="strict", max_age=auth_module.TOKEN_TTL_SECONDS, path="/api",
    )


@app.post("/api/auth/logout", tags=["Authentication"])
async def logout_account(response: Response):
    response.delete_cookie("genx_access", path="/api", httponly=True, samesite="strict")
    return {"status": "signed_out"}


@app.get("/api/auth/me", tags=["Authentication"])
async def current_account(request: Request):
    """Return the identity attached to the caller's valid JWT."""
    return {"id": int(request.state.user["sub"]), "institution": request.state.user["institution"], "email": request.state.user["email"]}




# ─────────────────────────────────────────────────────────────────────────────
# ENDPOINT 1 — GET /api/graph/{cancer_type}
# ─────────────────────────────────────────────────────────────────────────────
@app.get("/api/config/seeds", tags=["Graph"])
async def get_seed_configuration() -> dict:
    """Expose the checked-in graph provenance used by the client overview."""
    try:
        return graph_loader.load_seed_config()
    except (OSError, ValueError, json.JSONDecodeError) as exc:
        logger.exception("Seed gene configuration could not be loaded")
        raise HTTPException(status_code=500, detail="Seed gene configuration is invalid or unavailable.") from exc


@app.get(
    "/api/graph/{cancer_type}",
    response_model=GraphResponse,
    summary="Fetch the full gene interaction graph",
    tags=["Graph"],
)
async def get_graph(cancer_type: str, coverage: Literal["observed", "imputed"] | None = None) -> GraphResponse:
    """
    Return the full graph as a node-link JSON suitable for D3 rendering.

    Currently only **breast_cancer** is supported.  Other cancer types will
    return a 404 until additional CSV files are added.
    """
    # `/api/graph/load` is the stable workbench alias for the current breast graph.
    supported = {"breast_cancer", "load"}
    if cancer_type not in supported:
        raise HTTPException(
            status_code=404,
            detail=(
                f"Cancer type '{cancer_type}' is not supported. "
                f"Supported types: {sorted(supported)}"
            ),
        )

    G = graph_loader.get_graph_for_coverage(coverage) if coverage else graph_loader.G
    if G.number_of_nodes() == 0:
        raise HTTPException(status_code=503, detail="Graph data is not available.")

    nodes = [
        NodeModel(
            id=node,
            label=attrs.get("label", node),
            degree=attrs.get("degree", G.degree(node)),
            disease_score=attrs.get("disease_score"),
            expression_source=attrs.get("expression_source"),
        )
        for node, attrs in G.nodes(data=True)
    ]

    edges = [
        EdgeModel(
            source=str(u),
            target=str(v),
            # Keep the UI threshold expressed in STRING's original confidence
            # scale while returning tissue conductance separately for display.
            weight=round(data.get("string_weight", data.get("weight", 0.0)), 4),
            tissue_weight=round(data.get("tissue_weight", data.get("weight", 0.0)), 6),
        )
        for u, v, data in G.edges(data=True)
    ]

    return GraphResponse(
        nodes=nodes, edges=edges,
        expression_coverage_mode=G.graph.get("expression_coverage_mode"),
        expression_observed_count=G.graph.get("expression_observed_count"),
        expression_imputed_count=G.graph.get("expression_imputed_count"),
    )


# ─────────────────────────────────────────────────────────────────────────────
# ENDPOINT 2 — POST /api/perturb
# ─────────────────────────────────────────────────────────────────────────────
@app.post(
    "/api/perturb/knockout",
    response_model=PerturbResponse | PropagationResponse,
    summary="Run a virtual topological knockout",
    tags=["Perturbation"],
)
@app.post(
    "/api/perturb/propagate",
    response_model=PerturbResponse | PropagationResponse,
    summary="Run differential RWR propagation",
    tags=["Perturbation"],
)
@app.post(
    "/api/perturb",
    response_model=PerturbResponse | PropagationResponse,
    summary="Run a gene perturbation simulation",
    tags=["Perturbation"],
)
async def perturb_gene(request: PerturbRequest) -> PerturbResponse | PropagationResponse:
    """
    Run a virtual topological knockout or fixed-graph confidence-weighted RWR.
    """
    G = graph_loader.G

    # ── 404 if gene not in graph ──
    if request.gene_id not in G:
        raise HTTPException(
            status_code=404,
            detail=f"Gene not found: {request.gene_id}",
        )

    # ── Run perturbation ──
    try:
        if request.perturbation_type == "knockout":
            result = await run_in_threadpool(
                perturb_module.run_perturbation,
                G=G,
                gene_id=request.gene_id,
                perturbation_type="knockout",
                strength=request.strength,
            )
            return PerturbResponse(**result)
        def calculate_propagation():
            ensemble_graphs = None
            if G.graph.get("expression_coverage_mode") in {"observed", "imputed"}:
                ensemble_graphs = {
                    threshold: graph_loader.get_graph_at_threshold(threshold, G)
                    for threshold in (800, 900, 950)
                }
            return compute_perturbation_propagation(
                G, request.gene_id, request.perturbation_type, request.strength,
                ensemble_graphs=ensemble_graphs,
            )
        result = await run_in_threadpool(calculate_propagation)
    except Exception as exc:
        logger.exception("Perturbation computation failed for gene '%s'", request.gene_id)
        raise HTTPException(
            status_code=500,
            detail=f"Computation error: {str(exc)}",
        )

    return PropagationResponse(**result)


# ─────────────────────────────────────────────────────────────────────────────
# ENDPOINT 3 — POST /api/synergy
# ─────────────────────────────────────────────────────────────────────────────
@app.post(
    "/api/synergy",
    summary="Two-gene combinatorial synergy (model-derived non-additivity)",
    tags=["Perturbation"],
)
async def combinatorial_synergy(request: SynergyRequest) -> dict:
    """
    Compute per-gene non-additive RWR signal shifts for a gene pair.

    Synergy(i) = Δr_(a+b)(i) − Δr_a(i) − Δr_b(i)

    This is a mathematical property of the restart-seed model on the fixed
    STRING confidence-weighted graph.  It is **not** synthetic lethality
    evidence and has not been calibrated against experimental data.
    """
    G = graph_loader.G
    for gid in (request.gene_a, request.gene_b):
        if gid not in G:
            raise HTTPException(status_code=404, detail=f"Gene not found: {gid}")
    if request.gene_a == request.gene_b:
        raise HTTPException(status_code=422, detail="gene_a and gene_b must be different genes")
    try:
        scores = await run_in_threadpool(compute_combinatorial_synergy, G, request.gene_a, request.gene_b)
        evidence = await run_in_threadpool(
            synergy_module.classify_pair_evidence, request.gene_a, request.gene_b
        )
    except Exception as exc:
        logger.exception(
            "Synergy computation failed for pair '%s' / '%s'",
            request.gene_a, request.gene_b,
        )
        raise HTTPException(status_code=500, detail=f"Computation error: {str(exc)}")

    top_n = min(request.top_n, len(scores))
    ranked = sorted(scores.items(), key=lambda kv: -abs(kv[1]))[:top_n]
    return {
        "gene_a": request.gene_a,
        "gene_b": request.gene_b,
        **evidence,
        "synergy_scores": scores,
        "top_synergy_genes": [
            {"gene": g, "rank": i + 1, "synergy_score": s}
            for i, (g, s) in enumerate(ranked)
        ],
        "interpretation": (
            "Model-derived non-additivity of the restart-seed RWR signal "
            "on the fixed STRING confidence-weighted graph. "
            "Not synthetic lethality evidence."
        ),
        "scope_framing": SCOPE_FRAMING,
    }


@app.get("/api/analysis/attack-tolerance", tags=["Analysis"])
async def attack_tolerance_analysis(
    strategy: Literal["degree", "betweenness", "random"],
):
    """Run attack-tolerance analysis on a copy of the loaded graph."""
    try:
        result = analyze_attack_tolerance(
            graph_loader.G,
            strategy=strategy,
            n_random_trials=50,
        )
        if isinstance(result, dict):
            result["scope_framing"] = SCOPE_FRAMING
        return result
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    except Exception as exc:
        logger.exception("Attack-tolerance analysis failed")
        raise HTTPException(status_code=500, detail=f"Analysis error: {str(exc)}") from exc


@app.get("/api/analysis/threshold-sensitivity", tags=["Analysis"])
async def threshold_sensitivity():
    """Return the pre-generated threshold sensitivity report."""
    report_path = Path(__file__).parent / "data" / "analysis_outputs" / "threshold_sensitivity.csv"
    if not report_path.exists():
        raise HTTPException(status_code=404, detail="Threshold sensitivity report is not available.")
    with report_path.open(newline="", encoding="utf-8") as report_file:
        return list(csv.DictReader(report_file))


@app.get("/api/analysis/cosmic-benchmark", tags=["Analysis"])
async def cosmic_benchmark():
    """Return the pre-generated COSMIC benchmark report."""
    report_path = Path(__file__).parent / "data" / "analysis_outputs" / "cosmic_benchmark.csv"
    if not report_path.exists():
        raise HTTPException(
            status_code=404,
            detail="COSMIC benchmark is not available. Run analysis/benchmark_cosmic.py first.",
        )
    with report_path.open(newline="", encoding="utf-8") as report_file:
        rows = []
        for row in csv.DictReader(report_file):
            row["top_n"] = int(row["top_n"])
            for key in ("precision", "recall", "f1"):
                row[key] = float(row[key])
            for key in ("n_positives_in_graph", "n_positives_total", "n_positives_excluded_from_graph"):
                row[key] = int(row[key])
            rows.append(row)
        return rows


@app.get("/api/analysis/cosmic-gene-annotations", tags=["Analysis"])
async def cosmic_gene_annotations():
    """Left-join the local COSMIC breast annotations onto every graph node."""
    annotation_path = Path(__file__).parent / "data" / "processed" / "cosmic_breast_genes.csv"
    if not annotation_path.exists():
        raise HTTPException(status_code=404, detail="COSMIC breast annotations are not available.")
    try:
        with annotation_path.open(newline="", encoding="utf-8") as source:
            reader = csv.DictReader(source)
            required = {"gene_symbol", "cosmic_tier", "breast_annotated", "matched_term", "is_tier1"}
            if not reader.fieldnames or not required.issubset(reader.fieldnames):
                raise ValueError("COSMIC annotation CSV has an invalid schema")
            by_gene = {
                row["gene_symbol"].strip().upper(): row
                for row in reader if row.get("gene_symbol", "").strip()
            }
        joined = {}
        for gene in graph_loader.G.nodes:
            annotation = by_gene.get(str(gene).upper())
            if annotation is None:
                joined[str(gene)] = {
                    "gene_symbol": str(gene), "cosmic_tier": None,
                    "breast_annotated": False, "matched_term": "",
                    "is_tier1": False, "annotation_status": "not_annotated",
                }
                continue
            joined[str(gene)] = {
                "gene_symbol": str(gene),
                "cosmic_tier": int(annotation["cosmic_tier"]) if annotation.get("cosmic_tier") else None,
                "breast_annotated": annotation.get("breast_annotated", "").strip().casefold() in {"true", "1", "yes"},
                "matched_term": annotation.get("matched_term") or "",
                "is_tier1": annotation.get("is_tier1", "").strip().casefold() in {"true", "1", "yes"},
                "annotation_status": "annotated",
            }
        return {"gene_annotations": joined, "graph_node_count": graph_loader.G.number_of_nodes(),
                "scope_framing": SCOPE_FRAMING}
    except (OSError, ValueError) as exc:
        logger.exception("COSMIC gene annotations could not be left-joined to the graph")
        raise HTTPException(status_code=422, detail="COSMIC annotations are malformed or unavailable.") from exc


@app.get("/api/annotations/dgidb", tags=["Analysis"])
@app.get("/api/analysis/dgidb-target-annotations", tags=["Analysis"])
async def dgidb_interaction_analysis(top_n: int = 20):
    """Return high-impact genes split by DGIdb interaction-claim coverage."""
    if top_n <= 0:
        raise HTTPException(status_code=422, detail="top_n must be a positive integer")
    annotations_path = Path(__file__).parent / "data" / "processed" / "dgidb_gene_annotations.csv"
    try:
        result = await run_in_threadpool(open_targets, graph_loader.G, annotations_path, top_n)
        result["scope_framing"] = SCOPE_FRAMING
        return result
    except FileNotFoundError as exc:
        raise HTTPException(
            status_code=404,
            detail="DGIdb annotations are not available. Run pipeline/filter_dgidb.py first.",
        ) from exc
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    except Exception as exc:
        logger.exception("DGIdb interaction analysis failed")
        raise HTTPException(status_code=500, detail=f"Analysis error: {str(exc)}") from exc


def _candidate_table_rows(coverage: str, cancer: str = "breast") -> list[CandidateRowModel]:
    """Load cache keyed by both cancer and expression coverage."""
    path = Path(__file__).parent / "data" / "analysis_outputs" / f"candidate_table_{cancer}_{coverage}.csv"
    if not path.exists():
        raise HTTPException(
            status_code=503,
            detail=f"Candidate table for {cancer}/{coverage} is not available. Build it with pipeline/build_candidate_table.py --cancer {cancer} --coverage {coverage}.",
        )
    modified = path.stat().st_mtime_ns
    cache_key = (cancer, coverage)
    cached = _CANDIDATE_TABLE_CACHE.get(cache_key)
    if cached and cached[0] == modified:
        return cached[1]
    rows: list[CandidateRowModel] = []
    try:
        with path.open(newline="", encoding="utf-8") as source:
            for row in csv.DictReader(source):
                raw_tpm = row.get("median_tpm", "")
                def optional_float(key: str):
                    return float(row[key]) if row.get(key) not in {None, ""} else None
                def optional_int(key: str):
                    return int(row[key]) if row.get(key) not in {None, ""} else None
                rows.append(CandidateRowModel(
                    gene_symbol=row["gene_symbol"], simulated=(row.get("simulated") or "false").casefold() in {"true", "1", "yes"},
                    impact_score=optional_float("impact_score"), delta_bc_rank=optional_int("delta_bc_rank"),
                    delta_bc_total_abs=optional_float("delta_bc_total_abs"), rwr_total_abs_delta=optional_float("rwr_total_abs_delta"),
                    rwr_total_abs_delta_with_self=optional_float("rwr_total_abs_delta_with_self"), rwr_self_abs_delta=optional_float("rwr_self_abs_delta"),
                    rwr_n_shifted=optional_int("rwr_n_shifted"), rwr_n_shifted_1e4_max=optional_int("rwr_n_shifted_1e4_max"),
                    rwr_n_shifted_5pct_max=optional_int("rwr_n_shifted_5pct_max"), rwr_n_shifted_10pct_max=optional_int("rwr_n_shifted_10pct_max"),
                    rwr_participation_ratio_mean=optional_float("rwr_participation_ratio_mean"), rwr_participation_ratio_std=optional_float("rwr_participation_ratio_std"),
                    rank_pct_mean=optional_float("rank_pct_mean"), rank_pct_std=optional_float("rank_pct_std"),
                    rwr_total_abs_delta_degree_resid_pct=optional_float("rwr_total_abs_delta_degree_resid_pct"),
                    impact_score_degree_resid_pct=optional_float("impact_score_degree_resid_pct"),
                    rank_pct_mean_degree_resid_pct=optional_float("rank_pct_mean_degree_resid_pct"),
                    tsi_target=optional_float("tsi_target"), tsi_band=row.get("tsi_band") or None,
                    median_tpm=float(raw_tpm) if raw_tpm not in {None, ""} else None,
                    expression_source=row.get("expression_source") or "unavailable", n_interactions=int(row.get("n_interactions") or 0),
                    drug_names=[name for name in (row.get("drug_names") or "").split("|") if name],
                    has_approved_drug=(row.get("has_approved_drug") or "").strip().casefold() in {"true", "1", "yes"},
                    top50_signed_response_genes=json.loads(row["top50_signed_response_genes"]) if row.get("top50_signed_response_genes") else None,
                    degree=int(row.get("degree") or 0), network_centrality=float(row.get("network_centrality") or 0),
                    cheap_score=optional_float("cheap_score"), sample_stratum=row.get("sample_stratum") or "full_cohort",
                    is_seed=(row.get("is_seed") or "").strip().casefold() in {"true", "1", "yes"},
                    is_top_degree=(row.get("is_top_degree") or "").strip().casefold() in {"true", "1", "yes"},
                ))
    except (OSError, KeyError, TypeError, ValueError) as exc:
        logger.exception("Candidate table is malformed: %s", path)
        raise HTTPException(status_code=500, detail="Candidate table is malformed or unreadable.") from exc
    _CANDIDATE_TABLE_CACHE[cache_key] = (modified, rows)
    return rows


def _candidate_csv_path(coverage: str, cancer: str, suffix: str = "") -> Path:
    return Path(__file__).parent / "data" / "analysis_outputs" / f"candidate_table_{cancer}_{coverage}{suffix}.csv"


def _resolve_coverage(coverage: str | None) -> str:
    mode = (coverage or os.environ.get("GENX_EXPRESSION_COVERAGE", graph_loader.EXPRESSION_COVERAGE_MODE)).strip().lower()
    if mode not in {"observed", "imputed"}:
        raise HTTPException(status_code=422, detail="coverage must be 'observed' or 'imputed'")
    return mode


def _resolve_cancer(cancer: str | None) -> str:
    name = (cancer or "breast").strip().lower()
    if not re.fullmatch(r"[a-z0-9_-]+", name):
        raise HTTPException(status_code=422, detail="cancer must be a simple configured name")
    return name


@app.get("/api/candidates", response_model=CandidateTableResponse, tags=["Candidates"])
async def candidate_table(coverage: Literal["observed", "imputed"] | None = None,
                          cancer: str = "breast") -> CandidateTableResponse:
    """Return all graph genes; rank percentiles and TSI exist only for the simulated pool and are pool-relative."""
    mode = _resolve_coverage(coverage)
    cancer_name = _resolve_cancer(cancer)
    rows = _candidate_table_rows(mode, cancer_name)
    return CandidateTableResponse(coverage=mode, cancer=cancer_name, count=len(rows), rows=rows)


@app.get("/api/candidates/dev/cheap", response_model=CandidateTableResponse, tags=["Candidates"])
async def cheap_candidate_table(coverage: Literal["observed", "imputed"] | None = None,
                                cancer: str = "breast") -> CandidateTableResponse:
    """Development view of the simulation-free all-node table."""
    mode, cancer_name = _resolve_coverage(coverage), _resolve_cancer(cancer)
    path = _candidate_csv_path(mode, cancer_name)
    if not path.exists():
        raise HTTPException(status_code=503, detail="Cheap candidate table is not available yet.")
    # Reuse the typed loader/cache, which reads the cheap table before pool builds
    # and the merged cheap+simulation table after a pool build completes.
    rows = _candidate_table_rows(mode, cancer_name)
    return CandidateTableResponse(coverage=mode, cancer=cancer_name, count=len(rows), rows=rows)


@app.get("/api/candidates/dev/pool", tags=["Candidates"])
@app.get("/api/candidates/dev/pool.csv", tags=["Candidates"])
async def candidate_pool_csv(coverage: Literal["observed", "imputed"] | None = None,
                             cancer: str = "breast"):
    """Download the completed simulated-pool CSV for development inspection."""
    mode, cancer_name = _resolve_coverage(coverage), _resolve_cancer(cancer)
    path = _candidate_csv_path(mode, cancer_name, "_pool")
    if not path.exists():
        raise HTTPException(status_code=503, detail="Candidate simulation pool is not available yet.")
    return FileResponse(path, media_type="text/csv", filename=path.name)


@app.get("/api/candidates/{gene}", response_model=CandidateDossierResponse, tags=["Candidates"])
async def candidate_dossier(gene: str, coverage: Literal["observed", "imputed"] | None = None,
                            cancer: str = "breast") -> CandidateDossierResponse:
    """Return one candidate's precomputed dossier for the selected coverage."""
    mode = _resolve_coverage(coverage)
    cancer_name = _resolve_cancer(cancer)
    rows = _candidate_table_rows(mode, cancer_name)
    row = next((item for item in rows if item.gene_symbol.casefold() == gene.strip().casefold()), None)
    if row is None:
        raise HTTPException(status_code=404, detail=f"Candidate not found: {gene}")
    return CandidateDossierResponse(**row.model_dump(), coverage=mode, cancer=cancer_name)


@app.post("/api/candidates/{gene}/simulate", response_model=CandidateDossierResponse, tags=["Candidates"])
async def simulate_candidate(gene: str, coverage: Literal["observed", "imputed"] | None = None,
                             cancer: str = "breast") -> CandidateDossierResponse:
    """Run knockout plus the nine-cell RWR ensemble for one gene and update its cache row."""
    mode = _resolve_coverage(coverage)
    cancer_name = _resolve_cancer(cancer)
    gene_name = gene.strip().upper()
    lock_key = (cancer_name, mode, gene_name)
    lock = _CANDIDATE_SIMULATION_LOCKS.setdefault(lock_key, asyncio.Lock())
    async with lock:
        rows = _candidate_table_rows(mode, cancer_name)
        row = next((item for item in rows if item.gene_symbol.casefold() == gene_name.casefold()), None)
        if row is None:
            raise HTTPException(status_code=404, detail=f"Candidate not found: {gene}")
        # A second request, including one queued behind the first, reuses the
        # persisted candidate row and does not launch another simulation.
        if row.simulated:
            return CandidateDossierResponse(**row.model_dump(), coverage=mode, cancer=cancer_name)
        try:
            from pipeline.build_candidate_table import simulate_single_gene
            await run_in_threadpool(simulate_single_gene, gene_name, mode, cancer=cancer_name)
        except FileNotFoundError as exc:
            raise HTTPException(status_code=404, detail=f"Cancer configuration or graph data not found: {cancer_name}") from exc
        except ValueError as exc:
            raise HTTPException(status_code=404, detail=str(exc)) from exc
        _CANDIDATE_TABLE_CACHE.pop((cancer_name, mode), None)
        rows = _candidate_table_rows(mode, cancer_name)
        row = next((item for item in rows if item.gene_symbol.casefold() == gene_name.casefold()), None)
        if row is None:
            raise HTTPException(status_code=404, detail=f"Candidate not found: {gene}")
        return CandidateDossierResponse(**row.model_dump(), coverage=mode, cancer=cancer_name)


@app.get("/api/analysis/structural-expression", tags=["Analysis"])
async def structural_expression_analysis():
    """Compare knockout network impact with TCGA BRCA median expression z-scores."""
    expression_path = Path(__file__).parent / "data" / "processed" / "tcga_expression_scores.csv"
    try:
        return analyze_structural_expression(graph_loader.G, expression_path)
    except FileNotFoundError as exc:
        raise HTTPException(
            status_code=404,
            detail="TCGA expression scores are not available. Run pipeline/fetch_tcga_expression.py first.",
        ) from exc
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    except Exception as exc:
        logger.exception("Structural-expression analysis failed")
        raise HTTPException(status_code=500, detail=f"Analysis error: {str(exc)}") from exc


@app.get("/api/analysis/depmap-validation", tags=["Analysis"])
async def depmap_validation_analysis():
    """Serve the frozen target-level DepMap validation and sensitivity summaries."""
    repo_root = Path(__file__).resolve().parents[1]
    results_dir = repo_root / "validation" / "results"
    target_path = repo_root / "validation" / "depmap_validation_target_table.csv"
    primary_path = results_dir / "depmap_primary_result.csv"
    sensitivity_path = results_dir / "depmap_sensitivity_results.csv"
    manifest_path = repo_root / "validation" / "depmap_validation_analysis_manifest.json"
    completeness_path = repo_root / "validation" / "audit" / "depmap_numeric_completeness_summary.csv"
    rwr_comparison_path = results_dir / "depmap_tissue_rwr_comparison.csv"
    if not all(path.exists() for path in (target_path, primary_path, sensitivity_path, manifest_path, completeness_path)):
        raise HTTPException(status_code=404, detail="Frozen DepMap validation artifacts are not available.")
    try:
        with primary_path.open(newline="", encoding="utf-8") as f:
            primary_row = next(csv.DictReader(f))
        with sensitivity_path.open(newline="", encoding="utf-8") as f:
            sensitivity_rows = list(csv.DictReader(f))
        with manifest_path.open(encoding="utf-8") as f:
            manifest = json.load(f)
        with completeness_path.open(newline="", encoding="utf-8") as f:
            completeness = {row["quantity"]: int(row["result"]) for row in csv.DictReader(f)}
        sensitivity = {row["analysis"]: row for row in sensitivity_rows}
        integer_fields = {"N", "bootstrap_B", "bootstrap_valid_replicates", "bootstrap_seed", "permutation_B", "permutation_seed", "degree_matched_permutation_B", "degree_matched_permutation_seed"}
        primary = {key: int(value) if key in integer_fields else float(value) for key, value in primary_row.items()}
        degree_row = sensitivity["degree_baseline"]
        degree = {"N": int(degree_row["N"]), "spearman_rho": float(degree_row["spearman_rho"]), "p_value": float(degree_row["p_value"]), "details": degree_row["details"]}
        selected_sensitivities = []
        for name in ("partial_spearman_controlling_degree", "mean_chronos_sensitivity", "minimum_20_finite_models", "degree_matched_permutation_null"):
            row = sensitivity.get(name)
            if row:
                selected_sensitivities.append({"analysis": name, "N": int(row["N"]), "spearman_rho": float(row["spearman_rho"]), "p_value": float(row["p_value"]), "details": row["details"]})
        points = []
        with target_path.open(newline="", encoding="utf-8") as f:
            for row in csv.DictReader(f):
                try:
                    points.append({"gene": row["genx_gene"], "impact": float(row["genx_absolute_knockout_impact_unrounded"]),
                                   "dependency": float(row["dependency_score_negative_median_chronos"]), "median_chronos": float(row["median_chronos"]),
                                   "n_models": int(row["finite_breast_model_dependency_count"]), "degree": int(row["baseline_graph_degree"])})
                except (KeyError, TypeError, ValueError):
                    continue
        depmap_meta = manifest["depmap"]
        rwr_comparison = []
        if rwr_comparison_path.exists():
            with rwr_comparison_path.open(newline="", encoding="utf-8") as f:
                for row in csv.DictReader(f):
                    rwr_comparison.append({
                        "predictor": row["predictor"], "N": int(row["N"]),
                        "spearman_rho": float(row["spearman_rho"]),
                        "two_sided_p_value": float(row["two_sided_p_value"]),
                        "bootstrap_ci_lower": float(row["bootstrap_ci_lower"]),
                        "bootstrap_ci_upper": float(row["bootstrap_ci_upper"]),
                        "bootstrap_replicates": int(row["bootstrap_replicates_requested"]),
                        "fdr_q_value": float(row["fdr_q_value"]),
                        "fdr_significant_q_lt_0_05": row["fdr_significant_q_lt_0_05"].casefold() == "true",
                    })
        return {"provenance": depmap_meta["release"],
                "cohort": {"breast_metadata_models": int(depmap_meta["breast_metadata_models"]),
                           "breast_models_with_matrix_rows": int(depmap_meta["breast_models_with_matrix_rows"]),
                           "missing_gene_model_cells": completeness["Missing mapped cells among breast models present in matrix"],
                           "minimum_finite_models_per_target": int(manifest["primary_target_eligibility"]["minimum_finite_breast_model_values"])},
                "primary": primary, "degree_baseline": degree, "sensitivities": selected_sensitivities,
                "tissue_weighted_rwr_comparison": rwr_comparison, "points": points,
                "methodology_note": "Frozen retrospective target-level association; predictor is absolute unrounded signed global-efficiency change after virtual node deletion. Outcome is negative median finite raw Chronos gene-effect score across represented breast models; missing values were not imputed. This is not a trained prediction model.",
                "scope_framing": SCOPE_FRAMING}
    except (KeyError, ValueError, StopIteration, OSError) as exc:
        logger.exception("Could not read frozen DepMap validation artifacts")
        raise HTTPException(status_code=500, detail="Frozen DepMap validation artifacts are malformed or incomplete.") from exc


# ─────────────────────────────────────────────────────────────────────────────
# HEALTH CHECK
# ─────────────────────────────────────────────────────────────────────────────
@app.get("/health", tags=["Utility"])
async def health_check() -> dict:
    G = graph_loader.G
    return {
        "status": "ok",
        "nodes": G.number_of_nodes(),
        "edges": G.number_of_edges(),
        "baseline_efficiency": round(perturb_module._baseline_efficiency, 6),
        "approximation_method": perturb_module.APPROXIMATION_METHOD,
        "scope_framing": SCOPE_FRAMING,
    }


# ───────────────────────────────────────────────────────────────────────────────
# STATIC FRONTEND  — MUST be last so /api/* routes match first
# ───────────────────────────────────────────────────────────────────────────────
# Serve the isolated frontend bundle from /.
_frontend_dir = Path(__file__).parents[1] / "frontend"
app.mount("/", StaticFiles(directory=str(_frontend_dir), html=True), name="frontend")


# ───────────────────────────────────────────────────────────────────────────────
# DEV ENTRY POINT
# ───────────────────────────────────────────────────────────────────────────────
if __name__ == "__main__":
    import uvicorn

    uvicorn.run("main:app", host="0.0.0.0", port=8000, reload=True)
