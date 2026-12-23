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
import time
from contextlib import asynccontextmanager
from pathlib import Path
from typing import Literal
from urllib.parse import urlsplit

from fastapi import FastAPI, HTTPException, Request, Response
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse, Response as FastAPIResponse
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
    EmailRequest,
    CandidateDossierResponse,
    CandidateRowModel,
    CandidateTableResponse,
    DossierPdfRequest,
    LoginRequest,
    ResetPasswordRequest,
    SignupRequest,
    VerifyEmailRequest,
    GraphResponse,
    NodeModel,
    PerturbRequest,
    PerturbResponse,
    PathwayEnrichmentRequest,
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

_CANDIDATE_TABLE_CACHE: dict[str, tuple[int, list[CandidateRowModel]]] = {}
_CANDIDATE_SIMULATION_LOCKS: dict[tuple[str, str], asyncio.Lock] = {}
_ATTACK_TOLERANCE_CACHE: dict[tuple[int, str], list[dict]] = {}
SUPPORTED_CANCERS: dict[str, str] = {
    "breast": "Breast Cancer (BRCA)",
    "colorectal": "Colorectal Cancer (COAD)",
    "lung": "Lung Adenocarcinoma (LUAD)",
    "ovary": "Ovarian Serous Carcinoma (OV)",
    "melanoma": "Skin Cutaneous Melanoma (SKCM)",
}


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
_dev_origins = [
    "http://localhost:3000", "http://localhost:5500", "http://127.0.0.1:5500",
    "http://localhost:5173", "http://127.0.0.1:3000", "http://localhost:8000",
    "http://127.0.0.1:8000",
]
_configured_origins = []
for _origin in (os.environ.get("FRONTEND_URL", ""), os.environ.get("APP_URL", "")):
    for _value in _origin.split(","):
        _value = _value.strip().rstrip("/")
        if _value:
            _configured_origins.append(_value)
_cors_origins = list(dict.fromkeys(_configured_origins or _dev_origins))
app.add_middleware(
    CORSMiddleware,
    allow_origins=_cors_origins,
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
    expose_headers=["X-GenX-Scope"],
)


@app.middleware("http")
async def require_session_for_api(request: Request, call_next):
    """Require a revocable server-side session for every private API route."""
    public_paths = {
        "/api/auth/signup", "/api/auth/login", "/api/auth/logout",
        "/api/auth/verify-email", "/api/auth/resend-verification",
        "/api/auth/forgot-password", "/api/auth/reset-password",
    }
    if request.url.path.startswith("/api/"):
        if request.method not in {"GET", "HEAD", "OPTIONS"} and request.headers.get("x-genx-request") != "1":
            return JSONResponse({"detail": "This request could not be verified. Refresh the page and try again."}, status_code=403)
        if request.url.path not in public_paths:
            user = auth_module.get_session_user(request.cookies.get("genx_session"))
            if not user:
                return JSONResponse({"detail": "Sign in is required to use the GenX API."}, status_code=401)
            request.state.user = user
    return await call_next(request)


@app.middleware("http")
async def attach_scope_header(request: Request, call_next):
    """Expose the exploratory-use scope on every API response, including list payloads."""
    response = await call_next(request)
    if request.url.path.startswith("/api/"):
        response.headers["X-GenX-Scope"] = SCOPE_FRAMING
    return response


def _set_session_cookie(response: Response, raw_id: str, expires_at: int, remember: bool) -> None:
    same_site = os.environ.get("COOKIE_SAMESITE", "lax").casefold()
    if same_site not in {"lax", "strict", "none"}:
        same_site = "lax"
    cookie_options = {"key": "genx_session", "value": raw_id, "httponly": True,
        "secure": os.environ.get("COOKIE_SECURE", "true" if os.environ.get("APP_ENV", "").casefold() == "production" else "false").casefold() == "true",
                      "samesite": same_site, "path": "/"}
    if remember:
        cookie_options["max_age"] = max(0, expires_at - int(time.time()))
    response.set_cookie(**cookie_options)


@app.post("/api/auth/signup", tags=["Authentication"])
async def signup_account(request: SignupRequest, http_request: Request):
    email = request.email.strip().lower()
    auth_module._limit("signup", http_request, email)
    created = auth_module.create_account(request.name, email, request.institution, request.password)
    if not created:
        auth_module._try_send_email(email, "Your GenX account already exists", "Someone tried to create another GenX account with this email. If that was you, sign in or request a password reset.\n")
    return {"message": auth_module.SIGNUP_GENERIC}


@app.post("/api/auth/login", tags=["Authentication"])
async def login_account(request: LoginRequest, http_request: Request, response: Response):
    email = request.email.strip().lower()
    auth_module._limit("login", http_request, email)
    user = auth_module.authenticate_user(email, request.password)
    raw_id, expires_at = auth_module.create_session(user, http_request, request.remember_me)
    _set_session_cookie(response, raw_id, expires_at, request.remember_me)
    return {"user": user}


@app.post("/api/auth/logout", tags=["Authentication"])
async def logout_account(http_request: Request, response: Response):
    auth_module.delete_session(http_request.cookies.get("genx_session"))
    response.delete_cookie("genx_session", path="/", httponly=True, samesite="lax")
    return {"status": "signed_out"}


@app.get("/api/auth/me", tags=["Authentication"])
async def current_account(request: Request):
    """Return the identity attached to the caller's active session."""
    return request.state.user


@app.post("/api/auth/verify-email", tags=["Authentication"])
async def verify_email(request: VerifyEmailRequest):
    if not auth_module.verify_email(request.token):
        raise HTTPException(status_code=410, detail="This verification link is invalid or expired. Request a new link.")
    return {"message": "Your email is verified."}


@app.post("/api/auth/resend-verification", tags=["Authentication"])
async def resend_verification(request: EmailRequest, http_request: Request):
    email = request.email.strip().lower()
    auth_module._limit("resend-verification", http_request, email)
    auth_module.resend_verification(email)
    return {"message": "If your account needs verification, a new link is on its way."}


@app.post("/api/auth/forgot-password", tags=["Authentication"])
async def forgot_password(request: EmailRequest, http_request: Request):
    email = request.email.strip().lower()
    auth_module._limit("forgot-password", http_request, email)
    auth_module.forgot_password(email)
    return {"message": auth_module.EMAIL_GENERIC}


@app.post("/api/auth/reset-password", tags=["Authentication"])
async def reset_password(request: ResetPasswordRequest):
    if not auth_module.reset_password(request.token, request.newPassword):
        raise HTTPException(status_code=410, detail="This reset link is invalid or expired. Send a new link.")
    return {"message": "Your password has been reset. Sign in with your new password."}


@app.get("/api/profile")
async def profile_get(request: Request):
    return auth_module.profile_for_user(request.state.user["id"])


@app.patch("/api/profile")
async def profile_update(payload: dict, request: Request):
    return auth_module.update_profile(request.state.user["id"], payload.get("name", ""), payload.get("institution"), payload.get("researchArea"))


@app.post("/api/profile/change-password")
async def profile_change_password(payload: dict, request: Request):
    auth_module._limit("change-password", request, request.state.user["email"])
    auth_module.change_password(request.state.user["id"], payload.get("currentPassword", ""), payload.get("newPassword", ""), request.cookies.get("genx_session"))
    return {"message": "Your password was changed."}


@app.get("/api/profile/sessions")
async def profile_sessions(request: Request):
    return {"sessions": auth_module.list_sessions(request.state.user["id"], request.cookies.get("genx_session"))}


@app.delete("/api/profile/sessions/{session_id}")
async def profile_revoke_session(session_id: str, request: Request):
    if not auth_module.revoke_session(request.state.user["id"], session_id): raise HTTPException(status_code=404, detail="Session not found.")
    return {"status": "signed_out"}


@app.delete("/api/profile/sessions")
async def profile_revoke_others(request: Request):
    auth_module.revoke_other_sessions(request.state.user["id"], request.cookies.get("genx_session"))
    return {"status": "other_sessions_signed_out"}


@app.get("/api/profile/preferences")
async def profile_preferences(request: Request):
    return auth_module.preferences(request.state.user["id"])


@app.put("/api/profile/preferences")
async def profile_save_preferences(payload: dict, request: Request):
    return auth_module.save_preferences(request.state.user["id"], payload)


@app.get("/api/profile/analyses/summary")
async def profile_analysis_summary():
    return {"count": 0, "lastRunAt": None, "recent": []}


@app.get("/api/profile/export")
async def profile_export(request: Request):
    data = {"profile": auth_module.profile_for_user(request.state.user["id"]), "preferences": auth_module.preferences(request.state.user["id"]), "analyses": {"count": 0, "lastRunAt": None, "recent": []}}
    return JSONResponse(data, headers={"Content-Disposition": 'attachment; filename="genx-profile-export.json"'})


@app.delete("/api/profile")
async def profile_delete(payload: dict, request: Request, response: Response):
    if payload.get("email", "").strip().lower() != request.state.user["email"] or not auth_module.verify_user_password(request.state.user["id"], payload.get("password", "")):
        raise HTTPException(status_code=401, detail="Email or password is incorrect.")
    auth_module.admin_delete_user(request.state.user["email"])
    response.delete_cookie("genx_session", path="/", httponly=True, samesite="lax")
    return {"message": "Your account has been deleted."}


@app.get("/auth", include_in_schema=False)
@app.get("/auth/{auth_path:path}", include_in_schema=False)
async def auth_page(auth_path: str = ""):
    page = FileResponse(Path(__file__).parents[1] / "frontend" / "auth.html")
    page.headers["Referrer-Policy"] = "no-referrer"
    page.headers["Cache-Control"] = "no-store"
    return page


@app.get("/profile", include_in_schema=False)
async def profile_page():
    return FileResponse(Path(__file__).parents[1] / "frontend" / "profile.html", headers={"Cache-Control": "no-store"})




# ─────────────────────────────────────────────────────────────────────────────
# ENDPOINT 1 — GET /api/graph/{cancer_type}
# ─────────────────────────────────────────────────────────────────────────────
@app.get("/api/config/cancers", tags=["Graph"])
async def get_cancer_configuration() -> dict:
    """Return configured cohorts with counts derived from their current tables."""
    cancers = []
    for cancer, label in SUPPORTED_CANCERS.items():
        try:
            rows = _candidate_table_rows(cancer)
            simulated = sum(row.simulated for row in rows)
            node_count = len(rows)
        except HTTPException as exc:
            if exc.status_code != 503:
                raise
            node_count = simulated = 0
        cancers.append({
            "id": cancer,
            "label": label,
            "node_count": node_count,
            "simulated_count": simulated,
        })
    return {"supported_cancers": cancers, "default": "breast"}


@app.get("/api/config/seeds", tags=["Graph"])
async def get_seed_configuration(cancer: str = "breast") -> dict:
    """Expose the checked-in graph provenance used by the client overview."""
    try:
        return graph_loader.load_seed_config(_resolve_cancer(cancer))
    except HTTPException:
        raise
    except (OSError, ValueError, json.JSONDecodeError) as exc:
        logger.exception("Seed gene configuration could not be loaded")
        raise HTTPException(status_code=500, detail="Seed gene configuration is invalid or unavailable.") from exc


@app.get(
    "/api/graph/{cancer_type}",
    response_model=GraphResponse,
    summary="Fetch the full gene interaction graph",
    tags=["Graph"],
)
async def get_graph(cancer_type: str) -> GraphResponse:
    """
    Return the full graph as a node-link JSON suitable for D3 rendering.

    Graph artifacts and seed configuration are selected by cohort.
    """
    # Preserve the historic route names while making cohort IDs canonical.
    aliases = {"breast_cancer": "breast", "load": "breast"}
    cancer = aliases.get(cancer_type.strip().lower(), cancer_type.strip().lower())
    if cancer not in SUPPORTED_CANCERS:
        raise HTTPException(
            status_code=404,
            detail=(
                f"Cancer type '{cancer_type}' is not supported. "
                f"Supported types: {sorted(SUPPORTED_CANCERS)}"
            ),
        )

    try:
        G = graph_loader.load_graph(cancer)
    except FileNotFoundError as exc:
        raise HTTPException(status_code=503, detail=f"Graph data for {cancer} is not available.") from exc
    except (ValueError, OSError) as exc:
        raise HTTPException(status_code=503, detail=f"Graph data for {cancer} could not be loaded.") from exc
    if G.number_of_nodes() == 0:
        raise HTTPException(status_code=503, detail="Graph data is not available.")

    nodes = [
        NodeModel(
            id=node,
            label=attrs.get("label", node),
            degree=attrs.get("degree", G.degree(node)),
            disease_score=attrs.get("disease_score"),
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

    return GraphResponse(nodes=nodes, edges=edges, expression_provenance=G.graph.get("expression_provenance", {}))


# ─────────────────────────────────────────────────────────────────────────────
# ENDPOINT 2 — POST /api/perturb
# ─────────────────────────────────────────────────────────────────────────────
def _run_cancer_knockout(graph, gene_id: str, strength: float) -> dict:
    perturb_module.precompute_baseline(graph)
    return perturb_module.run_perturbation(graph, gene_id, "knockout", strength)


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
    cancer = _resolve_cancer(request.cancer)
    try:
        G = graph_loader.G if cancer == "breast" else await run_in_threadpool(graph_loader.load_graph, cancer)
    except (FileNotFoundError, ValueError, OSError) as exc:
        raise HTTPException(status_code=503, detail=f"Graph data for {cancer} is not available.") from exc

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
                _run_cancer_knockout, G, request.gene_id, request.strength,
            )
            return PerturbResponse(**result)
        def calculate_propagation():
            ensemble_graphs = ({
                threshold: graph_loader.get_graph_at_threshold(threshold, G)
                for threshold in (800, 900, 950)
            } if request.include_stability else None)
            return compute_perturbation_propagation(
                G, request.gene_id, request.perturbation_type, request.strength,
                ensemble_graphs=ensemble_graphs,
                include_stability=request.include_stability,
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
    cancer = _resolve_cancer(request.cancer)
    try:
        G = graph_loader.G if cancer == "breast" else await run_in_threadpool(graph_loader.load_graph, cancer)
    except (FileNotFoundError, ValueError, OSError) as exc:
        raise HTTPException(status_code=503, detail=f"Graph data for {cancer} is not available.") from exc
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
        "cancer": cancer,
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
    graph = graph_loader.G
    cache_key = (id(graph), strategy)
    cached = _ATTACK_TOLERANCE_CACHE.get(cache_key)
    if cached is not None:
        return cached
    try:
        # This CPU-heavy analysis must not run on the event loop: doing so can
        # interrupt unrelated API requests and cause the browser to report
        # "Failed to fetch" even though the analysis is still running.
        result = await run_in_threadpool(
            analyze_attack_tolerance,
            graph,
            strategy,
            50,
            report_points=30,
        )
        if isinstance(result, dict):
            result["scope_framing"] = SCOPE_FRAMING
        _ATTACK_TOLERANCE_CACHE[cache_key] = result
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


def _candidate_table_rows(cancer: str = "breast") -> list[CandidateRowModel]:
    """Load the canonical candidate table, scoped by cancer."""
    path = _candidate_csv_path(cancer)
    if not path.exists():
        raise HTTPException(status_code=503, detail=f"Candidate table for {cancer} is not available yet.")
    modified = path.stat().st_mtime_ns
    cached = _CANDIDATE_TABLE_CACHE.get(cancer)
    if cached and cached[0] == modified:
        return cached[1]
    rows: list[CandidateRowModel] = []
    def fl(row, key): return float(row[key]) if row.get(key) not in {None, ""} else None
    def it(row, key): return int(row[key]) if row.get(key) not in {None, ""} else None
    try:
        with path.open(newline="", encoding="utf-8") as source:
            for row in csv.DictReader(source):
                rows.append(CandidateRowModel(
                    gene_symbol=row["gene_symbol"], simulated=(row.get("simulated") or "false").casefold() in {"true", "1", "yes"},
                    impact_score=fl(row,"impact_score"), delta_bc_rank=it(row,"delta_bc_rank"), delta_bc_total_abs=fl(row,"delta_bc_total_abs"),
                    rwr_total_abs_delta=fl(row,"rwr_total_abs_delta"), rwr_total_abs_delta_with_self=fl(row,"rwr_total_abs_delta_with_self"),
                    rwr_self_abs_delta=fl(row,"rwr_self_abs_delta"), rwr_n_shifted=it(row,"rwr_n_shifted"), rwr_n_shifted_1e4_max=it(row,"rwr_n_shifted_1e4_max"),
                    rwr_n_shifted_5pct_max=it(row,"rwr_n_shifted_5pct_max"), rwr_n_shifted_10pct_max=it(row,"rwr_n_shifted_10pct_max"),
                    rwr_participation_ratio_mean=fl(row,"rwr_participation_ratio_mean"), rwr_participation_ratio_std=fl(row,"rwr_participation_ratio_std"),
                    rank_pct_mean=fl(row,"rank_pct_mean"), rank_pct_std=fl(row,"rank_pct_std"),
                    rwr_total_abs_delta_degree_resid_pct=fl(row,"rwr_total_abs_delta_degree_resid_pct"), impact_score_degree_resid_pct=fl(row,"impact_score_degree_resid_pct"),
                    rank_pct_mean_degree_resid_pct=fl(row,"rank_pct_mean_degree_resid_pct"), tsi_target=fl(row,"tsi_target"), tsi_band=row.get("tsi_band") or None,
                    median_tpm=fl(row,"median_tpm"), has_observed_expression=(row.get("has_observed_expression") or "true").casefold() in {"true","1","yes"}, n_interactions=int(row.get("n_interactions") or 0),
                    drug_names=[n for n in (row.get("drug_names") or "").split("|") if n], has_approved_drug=(row.get("has_approved_drug") or "").casefold() in {"true","1","yes"},
                    top50_signed_response_genes=json.loads(row["top50_signed_response_genes"]) if row.get("top50_signed_response_genes") else None,
                    degree=int(row.get("degree") or 0), network_centrality=float(row.get("network_centrality") or 0), cheap_score=fl(row,"cheap_score"),
                    sample_stratum=row.get("sample_stratum") or "full_cohort", is_seed=(row.get("is_seed") or "").casefold() in {"true","1","yes"},
                    is_top_degree=(row.get("is_top_degree") or "").casefold() in {"true","1","yes"},
                ))
    except (OSError, KeyError, TypeError, ValueError) as exc:
        logger.exception("Candidate table is malformed: %s", path)
        raise HTTPException(status_code=500, detail="Candidate table is malformed or unreadable.") from exc
    _CANDIDATE_TABLE_CACHE[cancer] = (modified, rows)
    return rows


def _candidate_csv_path(cancer: str, suffix: str = "") -> Path:
    return Path(__file__).parent / "data" / "analysis_outputs" / f"candidate_table_{cancer}{suffix}.csv"


def _candidate_pool_count(cancer: str) -> int | None:
    path = _candidate_csv_path(cancer, "_pool")
    if not path.exists():
        return None
    try:
        with path.open(newline="", encoding="utf-8") as source:
            return sum(1 for _ in csv.DictReader(source))
    except (OSError, csv.Error):
        logger.exception("Could not read candidate pool count from %s", path)
        return None


def _resolve_cancer(cancer: str | None) -> str:
    name = (cancer or "breast").strip().lower()
    if name not in SUPPORTED_CANCERS:
        raise HTTPException(status_code=422, detail=f"Unsupported cancer type. Choose one of: {', '.join(SUPPORTED_CANCERS)}")
    return name


@app.get("/api/candidates", response_model=CandidateTableResponse, tags=["Candidates"])
async def candidate_table(cancer: str = "breast") -> CandidateTableResponse:
    cancer_name = _resolve_cancer(cancer)
    rows = _candidate_table_rows(cancer_name)
    return CandidateTableResponse(cancer=cancer_name, count=len(rows),
                                  pool_count=_candidate_pool_count(cancer_name), rows=rows)


@app.get("/api/candidates/dev/cheap", response_model=CandidateTableResponse, tags=["Candidates"])
async def cheap_candidate_table(cancer: str = "breast") -> CandidateTableResponse:
    cancer_name = _resolve_cancer(cancer)
    if not _candidate_csv_path(cancer_name).exists():
        raise HTTPException(status_code=503, detail="Cheap candidate table is not available yet.")
    rows = _candidate_table_rows(cancer_name)
    return CandidateTableResponse(cancer=cancer_name, count=len(rows),
                                  pool_count=_candidate_pool_count(cancer_name), rows=rows)


@app.get("/api/candidates/dev/pool", tags=["Candidates"])
@app.get("/api/candidates/dev/pool.csv", tags=["Candidates"])
async def candidate_pool_csv(cancer: str = "breast"):
    cancer_name = _resolve_cancer(cancer)
    path = _candidate_csv_path(cancer_name, "_pool")
    if not path.exists():
        raise HTTPException(status_code=503, detail="Candidate simulation pool is not available yet.")
    return FileResponse(path, media_type="text/csv", filename=path.name)


@app.get("/api/candidates/{gene}", response_model=CandidateDossierResponse, tags=["Candidates"])
async def candidate_dossier(gene: str, cancer: str = "breast") -> CandidateDossierResponse:
    cancer_name = _resolve_cancer(cancer)
    row = next((item for item in _candidate_table_rows(cancer_name) if item.gene_symbol.casefold() == gene.strip().casefold()), None)
    if row is None:
        raise HTTPException(status_code=404, detail=f"Candidate not found: {gene}")
    return CandidateDossierResponse(**row.model_dump(), cancer=cancer_name)


@app.post("/api/export/dossier-pdf", tags=["Export"])
async def export_dossier_pdf(request: DossierPdfRequest):
    cancer = _resolve_cancer(request.cancer)
    row = next((item for item in _candidate_table_rows(cancer)
                if item.gene_symbol.casefold() == request.gene.casefold()), None)
    if row is None:
        raise HTTPException(status_code=404, detail=f"Candidate not found: {request.gene}")
    from analysis.dossier_pdf import build_dossier_pdf
    try:
        content = await run_in_threadpool(build_dossier_pdf, row, cancer_label=SUPPORTED_CANCERS[cancer])
    except RuntimeError as exc:
        raise HTTPException(status_code=503, detail=str(exc)) from exc
    filename = f"genx-{cancer}-{request.gene}-target-brief.pdf"
    return Response(content=content, media_type="application/pdf",
                    headers={"Content-Disposition": f'attachment; filename="{filename}"'})


@app.post("/api/candidates/{gene}/simulate", response_model=CandidateDossierResponse, tags=["Candidates"])
async def simulate_candidate(gene: str, cancer: str = "breast") -> CandidateDossierResponse:
    cancer_name = _resolve_cancer(cancer)
    gene_name = gene.strip().upper()
    lock_key = (cancer_name, gene_name)
    lock = _CANDIDATE_SIMULATION_LOCKS.setdefault(lock_key, asyncio.Lock())
    async with lock:
        rows = _candidate_table_rows(cancer_name)
        row = next((item for item in rows if item.gene_symbol.casefold() == gene_name.casefold()), None)
        if row is None:
            raise HTTPException(status_code=404, detail=f"Candidate not found: {gene}")
        if row.simulated:
            return CandidateDossierResponse(**row.model_dump(), cancer=cancer_name)
        try:
            from pipeline.build_candidate_table import simulate_single_gene
            await run_in_threadpool(simulate_single_gene, gene_name, cancer=cancer_name)
        except FileNotFoundError as exc:
            raise HTTPException(status_code=404, detail=f"Cancer configuration or graph data not found: {cancer_name}") from exc
        except ValueError as exc:
            raise HTTPException(status_code=404, detail=str(exc)) from exc
        _CANDIDATE_TABLE_CACHE.pop(cancer_name, None)
        row = next((item for item in _candidate_table_rows(cancer_name) if item.gene_symbol.casefold() == gene_name.casefold()), None)
        if row is None:
            raise HTTPException(status_code=404, detail=f"Candidate not found: {gene}")
        return CandidateDossierResponse(**row.model_dump(), cancer=cancer_name)


@app.post("/api/analysis/pathway-enrichment", tags=["Analysis"])
async def pathway_enrichment(request: PathwayEnrichmentRequest) -> dict:
    cancer = _resolve_cancer(request.cancer)
    try:
        graph = await run_in_threadpool(graph_loader.load_graph, cancer)
        from analysis.pathway_enrichment import enrich_pathways
        pathways = await run_in_threadpool(
            enrich_pathways, request.genes, set(graph.nodes),
        )
    except FileNotFoundError as exc:
        raise HTTPException(status_code=503, detail=(
            "Reactome GMT data is unavailable. Place ReactomePathways.gmt in "
            "backend/data/pathways/ or set REACTOME_GMT_PATH."
        )) from exc
    except (OSError, ValueError) as exc:
        logger.exception("Reactome pathway enrichment could not be completed")
        raise HTTPException(status_code=503, detail=f"Reactome pathway data could not be read: {exc}") from exc
    return {
        "cancer": cancer,
        "analysis_type": request.analysis_type,
        "context": request.context,
        "query_gene_count": len(set(request.genes) & set(graph.nodes)),
        "universe_gene_count": graph.number_of_nodes(),
        "pathways": pathways,
        "method": "one-sided hypergeometric over-representation with Benjamini-Hochberg FDR correction",
        "interpretation": "Pathway gene-set enrichment is descriptive overlap, not causal pathway activity or proof of pathway disruption.",
        "source": "Reactome Pathways Gene Set",
    }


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
async def depmap_validation_analysis(cancer: Literal["breast", "colorectal", "lung", "ovary", "melanoma"] = "breast"):
    """Serve target-level DepMap validation metrics for a configured cohort."""
    if cancer not in SUPPORTED_CANCERS:
        raise HTTPException(status_code=422, detail=f"Unsupported cancer type. Choose one of: {', '.join(SUPPORTED_CANCERS)}")
    repo_root = Path(__file__).resolve().parents[1]
    results_dir = repo_root / "validation" / "results"
    multi_path = results_dir / "multi_cohort_depmap_metrics.json"
    if multi_path.exists():
        try:
            with multi_path.open(encoding="utf-8") as f:
                document = json.load(f)
            if cancer not in document.get("cohorts", {}):
                raise HTTPException(
                    status_code=404,
                    detail=f"DepMap validation artifacts do not contain the requested {cancer} cohort. Regenerate the multi-cohort benchmark after supplying its graph and expression inputs.",
                )
            cohort = document["cohorts"][cancer]
            metric_rows = cohort["metrics"]
            primary_row = next(row for row in metric_rows if row["metric"] == "global_efficiency_collapse_abs_pct")
            degree_row = next(row for row in metric_rows if row["metric"] == "degree_centrality")
            display_names = {
                "degree_centrality": "Degree centrality",
                "betweenness_centrality": "Betweenness centrality",
                "global_efficiency_collapse_abs_pct": "Global efficiency collapse |ΔE%|",
                "unweighted_rwr_differential_flux": "Unweighted RWR differential flux",
                "tissue_weighted_rwr_differential_flux": "Tissue-weighted RWR differential flux",
            }
            metric_summaries = [{"metric": row["metric"], "label": display_names.get(row["metric"], row["metric"]),
                                 "N": row["target_count"], "spearman_rho": row["spearman_rho"],
                                 "asymptotic_p_value": row["asymptotic_p_value"], "fdr_q_value": row["fdr_q_value"],
                                 "bootstrap_ci_lower": row["bootstrap_ci_lower"], "bootstrap_ci_upper": row["bootstrap_ci_upper"],
                                 "bootstrap_replicates": row["bootstrap_replicates"], "bootstrap_seed": row["bootstrap_seed"]}
                                for row in metric_rows]
            points = [{"gene": row["gene"], "impact": row["global_efficiency_collapse_abs_pct"],
                       "dependency": row["dependency"], "median_chronos": row["median_chronos"],
                       "n_models": row["n_models"], "degree": row["degree_centrality"]} for row in cohort["points"]]
            primary = {"N": primary_row["target_count"], "spearman_rho": primary_row["spearman_rho"],
                       "p_value": primary_row["asymptotic_p_value"], "fdr_q_value": primary_row["fdr_q_value"],
                       "bootstrap_ci_lower": primary_row["bootstrap_ci_lower"], "bootstrap_ci_upper": primary_row["bootstrap_ci_upper"],
                       "bootstrap_B": primary_row["bootstrap_replicates"], "bootstrap_seed": primary_row["bootstrap_seed"]}
            degree = {"N": degree_row["target_count"], "spearman_rho": degree_row["spearman_rho"],
                      "p_value": degree_row["asymptotic_p_value"], "fdr_q_value": degree_row["fdr_q_value"],
                      "details": "Spearman(baseline unweighted degree centrality, negative median Chronos)"}
            return {"provenance": document["provenance"], "cancer": cancer,
                    "cohort": {"lineage": cohort["lineage"], "graph_nodes": cohort["nodes"], "graph_edges": cohort["edges"],
                               "metadata_models": cohort["metadata_model_count"], "represented_models": cohort["represented_model_count"],
                               "target_count": cohort["target_count"]},
                    "primary": {**primary, "asymptotic_p": primary["p_value"]}, "degree_baseline": degree,
                    "metric_summaries": metric_summaries, "sensitivities": [],
                    "methodology": document.get("methodology", {}),
                    "tissue_weighted_rwr_comparison": [
                        {"predictor": row["metric"], "N": row["target_count"], "spearman_rho": row["spearman_rho"],
                         "two_sided_p_value": row["asymptotic_p_value"], "bootstrap_ci_lower": row["bootstrap_ci_lower"],
                         "bootstrap_ci_upper": row["bootstrap_ci_upper"], "bootstrap_replicates": row["bootstrap_replicates"],
                         "fdr_q_value": row["fdr_q_value"], "fdr_significant_q_lt_0_05": row["fdr_q_value"] < 0.05}
                        for row in metric_rows if "rwr" in row["metric"]],
                    "points": points,
                    "methodology_note": f"Retrospective target-level association; outcome is negative median finite Chronos score across lineage-matched represented DepMap models. Global efficiency uses {document.get('methodology', {}).get('global_efficiency_source_count', 25)} deterministic sampled sources. Missing values were not imputed. This is not a trained prediction model.",
                    "scope_framing": SCOPE_FRAMING}
        except (KeyError, ValueError, StopIteration, OSError, TypeError) as exc:
            logger.exception("Could not read multi-cohort DepMap validation artifacts")
            raise HTTPException(status_code=500, detail="Multi-cohort DepMap validation artifacts are malformed or incomplete.") from exc
    if cancer != "breast":
        raise HTTPException(status_code=404, detail="Multi-cohort DepMap validation artifacts are not available.")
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


# Descriptive alias used by direct endpoint tests and API consumers.
get_depmap_validation = depmap_validation_analysis


# ─────────────────────────────────────────────────────────────────────────────
# HEALTH CHECK
# ─────────────────────────────────────────────────────────────────────────────
@app.get("/healthz", tags=["Utility"])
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

    uvicorn.run("main:app", host="0.0.0.0", port=8000, reload=True, access_log=False)
