"""Fetch and preprocess the inputs for a cancer-specific GenX graph.

Examples::

    python backend/pipeline/fetch_data.py --cancer breast
    python backend/pipeline/fetch_data.py --cancer ovary --seed-file path/to/ovary_seeds.csv
    python backend/pipeline/fetch_data.py --cancer lung --seed-file path/to/luad_seeds.csv
    python backend/pipeline/fetch_data.py --cancer colorectal --seed-file backend/data/cancers/colorectal/seed_genes.csv
    python backend/pipeline/fetch_data.py --cancer prostate --seed-file backend/data/cancers/prostate/seed_genes.csv

The lung alias intentionally means TCGA lung adenocarcinoma (LUAD), not every
lung-cancer histology. Raw STRING files are shared and cached by STRING version;
all derived files and metadata are isolated under ``data/cancers/<cancer>/``.
Only the Python standard library is required.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import logging
import os
import shutil
import socket
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path
from statistics import median
from typing import Any
from urllib.error import HTTPError, URLError
from urllib.parse import quote
from urllib.request import Request, urlopen

try:  # supports both ``python -m backend.pipeline.fetch_data`` and direct CLI
    from .expand_via_string import expand_via_string
except ImportError:  # pragma: no cover - exercised by direct script invocation
    from expand_via_string import expand_via_string

LOGGER = logging.getLogger("genx.fetch_data")
API_BASE = "https://www.cbioportal.org/api"
STRING_VERSION = "12.0"
STRING_BASE = "https://stringdb-static.org/download"
REQUEST_TIMEOUT = 60
EXPRESSION_BATCH_SIZE = 20
API_MAX_ATTEMPTS = 5
COHORTS = {
    "breast": {"study_id": "brca_tcga_pan_can_atlas_2018", "disease": "Breast Cancer"},
    "ovary": {"study_id": "ov_tcga_pan_can_atlas_2018", "disease": "Ovarian Cancer"},
    "lung": {"study_id": "luad_tcga_pan_can_atlas_2018", "disease": "Lung Adenocarcinoma"},
    "colorectal": {"study_id": "coadread_tcga_pan_can_atlas_2018", "disease": "Colorectal Adenocarcinoma"},
    "prostate": {"study_id": "prad_tcga_pan_can_atlas_2018", "disease": "Prostate Adenocarcinoma"},
}
STRING_FILES = {
    "info": "9606.protein.info.v12.0.txt.gz",
    "links": "9606.protein.links.v12.0.txt.gz",
}
EXPRESSION_COLUMNS = ["gene_symbol", "entrez_id", "median_expression", "n_samples"]
DGIDB_RELEASE_URL = "https://github.com/dgidb/dgidb-data/releases/latest/download/interactions.tsv"


def fetch_dgidb_annotations(output_dir: Path, *, force_download: bool = False) -> tuple[Path, Path]:
    """Download the latest official DGIdb release and write a normalized TSV."""
    try:
        from .filter_dgidb import _parse_approved, _read_rows
    except ImportError:  # direct script invocation
        from filter_dgidb import _parse_approved, _read_rows

    raw_path = output_dir / "raw" / "dgidb" / "interactions.tsv"
    processed_path = output_dir / "processed" / "dgidb_annotations.tsv"
    if force_download or not raw_path.is_file() or raw_path.stat().st_size == 0:
        raw_path.parent.mkdir(parents=True, exist_ok=True)
        request = Request(DGIDB_RELEASE_URL, headers={"User-Agent": "GenX-data-fetcher/1.0"})
        fd, temporary_name = tempfile.mkstemp(prefix="interactions-", suffix=".tsv", dir=raw_path.parent)
        os.close(fd)
        temporary = Path(temporary_name)
        try:
            with urlopen(request, timeout=REQUEST_TIMEOUT) as response, temporary.open("wb") as target:
                shutil.copyfileobj(response, target)
            # Do not replace a valid cache with an HTML error page or malformed dump.
            next(_read_rows(temporary), None)
            if temporary.stat().st_size == 0:
                raise ValueError("DGIdb release download was empty")
            temporary.replace(raw_path)
        except Exception:
            temporary.unlink(missing_ok=True)
            raise
    else:
        # Revalidate cached data so a truncated or incompatible release fails clearly.
        next(_read_rows(raw_path), None)

    # De-duplicate duplicate source reports into unique gene/drug/type claims,
    # matching the existing filter_dgidb convention.
    from collections import defaultdict
    aggregates = defaultdict(lambda: {"records": set(), "drugs": set(), "approved": False, "sources": set()})
    for row in _read_rows(raw_path):
        gene = (row.get("gene_name") or "").strip().upper()
        if not gene:
            continue
        drug = (row.get("drug_name") or "").strip()
        drug_id = (row.get("drug_concept_id") or "").strip() or drug.upper()
        interaction_type = (row.get("interaction_types") or "").strip()
        aggregate = aggregates[gene]
        aggregate["records"].add((drug_id, interaction_type))
        if drug:
            aggregate["drugs"].add(drug)
        aggregate["approved"] |= _parse_approved(row.get("drug_is_approved") or "")
        source = (row.get("interaction_source_db_name") or "").strip()
        if source:
            aggregate["sources"].add(source)

    columns = ["gene_symbol", "n_interactions", "drug_names", "has_approved_drug", "n_sources", "sources"]
    processed_path.parent.mkdir(parents=True, exist_ok=True)
    temporary_output = processed_path.with_suffix(processed_path.suffix + ".tmp")
    with temporary_output.open("w", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(output, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        for gene in sorted(aggregates):
            value = aggregates[gene]
            writer.writerow({
                "gene_symbol": gene,
                "n_interactions": len(value["records"]),
                "drug_names": "|".join(sorted(value["drugs"])),
                "has_approved_drug": str(bool(value["approved"])).lower(),
                "n_sources": len(value["sources"]),
                "sources": "|".join(sorted(value["sources"])),
            })
    temporary_output.replace(processed_path)
    LOGGER.info("DGIdb: %d unique genes aggregated to %s", len(aggregates), processed_path)
    return raw_path, processed_path


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _download(url: str, destination: Path, *, force: bool = False) -> Path:
    """Download atomically; retain an existing non-empty cache unless forced."""
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.is_file() and destination.stat().st_size and not force:
        try:
            with gzip.open(destination, "rt", encoding="utf-8") as source:
                header = source.readline().strip()
            expected = {"protein1", "protein2", "combined_score"} if "links" in destination.name else {"#string_protein_id"}
            if expected.issubset(header.split()):
                return destination
        except (OSError, EOFError):
            LOGGER.warning("Ignoring corrupt cached STRING file: %s", destination)
    fd, temp_name = tempfile.mkstemp(prefix=f".{destination.name}.", dir=destination.parent)
    os.close(fd)
    temp_path = Path(temp_name)
    try:
        request = Request(url, headers={"User-Agent": "GenX-data-fetcher/1.0"})
        with urlopen(request, timeout=REQUEST_TIMEOUT) as response, temp_path.open("wb") as output:
            if response.status != 200:
                raise RuntimeError(f"Download returned HTTP {response.status}: {url}")
            shutil.copyfileobj(response, output)
        if temp_path.stat().st_size == 0:
            raise RuntimeError(f"Downloaded an empty file from {url}")
        # Test the gzip trailer and ensure the downloaded data is not an HTML error page.
        with gzip.open(temp_path, "rt", encoding="utf-8") as source:
            header = source.readline().strip()
        if destination.name.endswith("protein.info.v12.0.txt.gz") and "#string_protein_id" not in header:
            raise ValueError(f"Unexpected STRING protein-info header: {header[:160]}")
        if destination.name.endswith("protein.links.v12.0.txt.gz") and not {"protein1", "protein2", "combined_score"}.issubset(header.split()):
            raise ValueError(f"Unexpected STRING protein-links header: {header[:160]}")
        temp_path.replace(destination)
    except (HTTPError, URLError, TimeoutError, OSError, EOFError) as exc:
        raise RuntimeError(f"Could not download or validate {url}: {exc}") from exc
    finally:
        temp_path.unlink(missing_ok=True)
    return destination


def _request_json(path: str, *, body: Any | None = None, query: str = "") -> Any:
    url = f"{API_BASE}{path}{query}"
    payload = None if body is None else json.dumps(body).encode("utf-8")
    headers = {"Accept": "application/json", "User-Agent": "GenX-data-fetcher/1.0"}
    if payload is not None:
        headers["Content-Type"] = "application/json"
    request = Request(url, data=payload, headers=headers, method="POST" if payload is not None else "GET")
    for attempt in range(API_MAX_ATTEMPTS):
        try:
            with urlopen(request, timeout=REQUEST_TIMEOUT) as response:
                if response.status != 200:
                    raise RuntimeError(f"cBioPortal returned HTTP {response.status} for {path}")
                return json.load(response)
        except HTTPError as exc:
            # Client errors such as invalid profile/sample IDs will not improve on retry.
            if exc.code < 500 and exc.code != 429:
                raise RuntimeError(f"cBioPortal returned HTTP {exc.code} for {path}: {exc.reason}") from exc
            last_error: Exception = exc
        except (URLError, TimeoutError, socket.timeout, OSError, ValueError) as exc:
            last_error = exc
        if attempt < API_MAX_ATTEMPTS - 1:
            retry_after = None
            if isinstance(last_error, HTTPError):
                try:
                    retry_after = int(last_error.headers.get("Retry-After", ""))
                except (TypeError, ValueError):
                    pass
            delay = min(max(retry_after, 1) if retry_after is not None else 2 ** (attempt + 1), 30)
            LOGGER.warning("cBioPortal request failed (%s); retrying in %ss (%d/%d)",
                           last_error, delay, attempt + 2, API_MAX_ATTEMPTS)
            time.sleep(delay)
    raise RuntimeError(
        f"cBioPortal request failed after {API_MAX_ATTEMPTS} attempts for {path}: {last_error}. "
        "Completed expression batches remain cached; rerun this command when cBioPortal is available."
    ) from last_error


def load_seeds(path: Path) -> list[str]:
    """Read unique, non-empty symbols from a seed CSV or JSON file."""
    if not path.is_file():
        raise FileNotFoundError(f"Seed file not found: {path}")
    if path.suffix.lower() == ".json":
        data = json.loads(path.read_text(encoding="utf-8"))
        values = data.get("seed_genes", []) if isinstance(data, dict) else data
    else:
        with path.open(newline="", encoding="utf-8-sig") as source:
            reader = csv.DictReader(source)
            if not reader.fieldnames or "gene_symbol" not in reader.fieldnames:
                raise ValueError(f"Seed CSV must have a gene_symbol column: {path}")
            values = [row.get("gene_symbol", "") for row in reader]
    seeds = sorted({str(value).strip().upper() for value in values if str(value).strip()})
    if not seeds:
        raise ValueError(f"No seed genes found in {path}")
    if any(not symbol.replace("-", "").replace("_", "").isalnum() for symbol in seeds):
        raise ValueError(f"Seed file contains an invalid gene symbol: {path}")
    return seeds


def _seed_file_for(cancer: str, explicit: Path | None, data_dir: Path) -> Path:
    if explicit:
        return explicit
    if cancer == "breast":
        return data_dir / "seed_genes.json"
    raise FileNotFoundError(
        f"No seed list is configured for {cancer!r}. Supply --seed-file with a CSV "
        "containing a gene_symbol column (or a JSON seed_genes array); the fetcher does not "
        "invent cancer-driver seeds."
    )


def _graph_artifacts_match(nodes_path: Path, edges_path: Path, seeds: list[str]) -> bool:
    """Allow interrupted data fetches to reuse the completed graph-expansion step."""
    if not nodes_path.is_file() or not edges_path.is_file() or not nodes_path.stat().st_size or not edges_path.stat().st_size:
        return False
    try:
        with nodes_path.open(newline="", encoding="utf-8-sig") as source:
            reader = csv.DictReader(source)
            if not reader.fieldnames or not {"gene_symbol", "is_seed"}.issubset(reader.fieldnames):
                return False
            rows = list(reader)
        with edges_path.open(newline="", encoding="utf-8-sig") as source:
            if not {"gene1", "gene2", "confidence_score"}.issubset(csv.DictReader(source).fieldnames or []):
                return False
        recorded_seeds = {
            str(row.get("gene_symbol", "")).strip().upper()
            for row in rows
            if str(row.get("is_seed", "")).strip().casefold() in {"true", "1", "yes"}
        }
        return recorded_seeds == set(seeds)
    except (OSError, csv.Error):
        return False


def _write_csv_atomic(path: Path, columns: list[str], rows: list[dict[str, Any]]) -> None:
    temp_path = path.with_suffix(path.suffix + ".tmp")
    with temp_path.open("w", newline="", encoding="utf-8") as target:
        writer = csv.DictWriter(target, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)
    temp_path.replace(path)


def _exclude_unexpressed_partners(nodes_path: Path, edges_path: Path,
                                  missing_genes: set[str], seeds: set[str]) -> tuple[int, int]:
    """Remove non-seed STRING nodes without cohort expression, and incident edges."""
    missing_seeds = sorted(missing_genes & seeds)
    if missing_seeds:
        raise RuntimeError(
            "The cohort has no expression values for seed gene(s): " + ", ".join(missing_seeds)
            + ". Choose a cohort/profile with expression coverage for all requested seeds."
        )
    with nodes_path.open(newline="", encoding="utf-8-sig") as source:
        node_reader = csv.DictReader(source)
        node_columns = list(node_reader.fieldnames or [])
        node_rows = list(node_reader)
    retained = {str(row.get("gene_symbol", "")).strip() for row in node_rows
                if str(row.get("gene_symbol", "")).strip() not in missing_genes}
    removed = len({str(row.get("gene_symbol", "")).strip() for row in node_rows} - retained)
    if not removed:
        return 0, 0
    kept_nodes = [row for row in node_rows if str(row.get("gene_symbol", "")).strip() in retained]
    with edges_path.open(newline="", encoding="utf-8-sig") as source:
        edge_reader = csv.DictReader(source)
        edge_columns = list(edge_reader.fieldnames or [])
        edge_rows = list(edge_reader)
    kept_edges = [row for row in edge_rows
                  if str(row.get("gene1", "")).strip() in retained
                  and str(row.get("gene2", "")).strip() in retained]
    removed_edges = len(edge_rows) - len(kept_edges)
    _write_csv_atomic(nodes_path, node_columns, kept_nodes)
    _write_csv_atomic(edges_path, edge_columns, kept_edges)
    return removed, removed_edges


def fetch_expression(study_id: str, symbols: list[str], output_path: Path,
                     *, refresh_cache: bool = False,
                     required_symbols: set[str] | None = None) -> dict[str, Any]:
    """Fetch cohort-level median expression from the study's RNA-seq profile."""
    profiles = _request_json(f"/studies/{quote(study_id, safe='')}/molecular-profiles")
    eligible = []
    for profile in profiles if isinstance(profiles, list) else []:
        if not isinstance(profile, dict) or profile.get("molecularAlterationType") != "MRNA_EXPRESSION":
            continue
        profile_id = str(profile.get("molecularProfileId", ""))
        description = str(profile.get("name", "")) + " " + str(profile.get("description", ""))
        normalized = (profile_id + " " + description).lower().replace("-", "_")
        if "zscore" in normalized or "z_score" in normalized:
            continue
        if any(label in normalized for label in ("rna_seq", "rna seq", "mrna")):
            eligible.append(profile)
    if not eligible:
        raise RuntimeError(f"No non-z-score mRNA/RNA-seq profile found for cBioPortal study {study_id}")
    # Prefer an RNA-seq profile and stable ID ordering, avoiding accidental selection of z-scores.
    eligible.sort(key=lambda p: ("rna_seq" not in str(p.get("molecularProfileId", "")).lower(), str(p.get("molecularProfileId", ""))))
    profile_id = str(eligible[0]["molecularProfileId"])

    # Match the alias bridge already used by the breast expression pipeline.
    try:
        from .fetch_tcga_expression import GENE_SYMBOL_ALIASES
    except ImportError:  # direct script invocation
        from fetch_tcga_expression import GENE_SYMBOL_ALIASES
    requested = sorted({GENE_SYMBOL_ALIASES.get(symbol.upper(), symbol) for symbol in symbols})
    mappings = _request_json("/genes/fetch", body=requested, query="?geneIdType=HUGO_GENE_SYMBOL")
    fetched_ids = {
        str(item.get("hugoGeneSymbol", "")).upper(): item["entrezGeneId"]
        for item in mappings if isinstance(item, dict) and isinstance(item.get("entrezGeneId"), int)
    } if isinstance(mappings, list) else {}
    symbol_to_id = {
        symbol.upper(): fetched_ids[GENE_SYMBOL_ALIASES.get(symbol.upper(), symbol).upper()]
        for symbol in symbols
        if GENE_SYMBOL_ALIASES.get(symbol.upper(), symbol).upper() in fetched_ids
    }
    if not symbol_to_id:
        raise RuntimeError("cBioPortal did not resolve any seed/graph genes to Entrez IDs")

    sample_list_id = f"{study_id}_all"
    values: dict[int, tuple[float, int]] = {}
    import math
    gene_ids = sorted(set(symbol_to_id.values()))
    cache_dir = output_path.parent / ".expression_cache" / study_id / profile_id
    cache_dir.mkdir(parents=True, exist_ok=True)
    batches = [gene_ids[i:i + EXPRESSION_BATCH_SIZE]
               for i in range(0, len(gene_ids), EXPRESSION_BATCH_SIZE)]
    for batch_number, batch_ids in enumerate(batches, start=1):
        cache_key = hashlib.sha256(
            f"{study_id}|{profile_id}|{sample_list_id}|{','.join(map(str, batch_ids))}".encode("utf-8")
        ).hexdigest()
        batch_cache = cache_dir / f"{cache_key}.json"
        batch_values: dict[int, tuple[float, int]] = {}
        if batch_cache.is_file() and not refresh_cache:
            try:
                cached = json.loads(batch_cache.read_text(encoding="utf-8"))
                for entrez, summary in cached.items():
                    number = float(summary["median_expression"])
                    count = int(summary["n_samples"])
                    if math.isfinite(number) and count > 0:
                        batch_values[int(entrez)] = (number, count)
            except (OSError, ValueError, TypeError, KeyError):
                LOGGER.warning("Ignoring invalid expression cache batch %d/%d", batch_number, len(batches))
        if not batch_values:
            LOGGER.info("Fetching expression batch %d/%d (%d genes; cached batches are reused)",
                        batch_number, len(batches), len(batch_ids))
            data = _request_json(
                f"/molecular-profiles/{quote(profile_id, safe='')}/molecular-data/fetch",
                body={"sampleListId": sample_list_id, "entrezGeneIds": batch_ids},
            )
            if not isinstance(data, list):
                raise RuntimeError(f"Unexpected molecular-data response for {study_id}, batch {batch_number}")
            raw: dict[int, list[float]] = {}
            for item in data:
                if not isinstance(item, dict):
                    continue
                entrez, value = item.get("entrezGeneId"), item.get("value")
                if isinstance(entrez, int) and not isinstance(entrez, bool) and isinstance(value, (int, float)) and not isinstance(value, bool):
                    number = float(value)
                    if math.isfinite(number):
                        raw.setdefault(entrez, []).append(number)
            batch_values = {entrez: (median(samples), len(samples)) for entrez, samples in raw.items() if samples}
            # Cache one compact summary per gene so a rerun after interruption skips completed API batches.
            temp_cache = batch_cache.with_suffix(".tmp")
            temp_cache.write_text(json.dumps({str(entrez): {"median_expression": summary[0], "n_samples": summary[1]}
                                              for entrez, summary in batch_values.items()}), encoding="utf-8")
            temp_cache.replace(batch_cache)
        values.update(batch_values)
    rows = []
    for symbol in symbols:
        entrez = symbol_to_id.get(symbol.upper())
        summary = values.get(entrez) if entrez is not None else None
        if summary:
            rows.append({"gene_symbol": symbol, "entrez_id": entrez,
                         "median_expression": summary[0], "n_samples": summary[1]})
    if not rows:
        raise RuntimeError(f"No numeric expression values returned for {study_id}; output not written")
    missing = sorted(set(symbols) - {row["gene_symbol"] for row in rows})
    missing_required = sorted((required_symbols or set()) & set(missing))
    if missing_required:
        raise RuntimeError(
            "The cohort has no expression values for seed gene(s): " + ", ".join(missing_required)
            + ". Choose a cohort/profile with expression coverage for all requested seeds; no expression table was written."
        )
    output_path.parent.mkdir(parents=True, exist_ok=True)
    temp = output_path.with_suffix(output_path.suffix + ".tmp")
    with temp.open("w", newline="", encoding="utf-8") as target:
        writer = csv.DictWriter(target, fieldnames=EXPRESSION_COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    temp.replace(output_path)
    return {"study_id": study_id, "molecular_profile_id": profile_id,
            "sample_list_id": sample_list_id, "genes_with_expression": len(rows),
            "missing_genes": missing}


def run(cancer: str, min_confidence: int, output_dir: Path, seed_file: Path | None = None,
        *, force_download: bool = False, refresh_expression: bool = False,
        force_dgidb: bool = False) -> dict[str, Any]:
    if cancer not in COHORTS:
        raise ValueError(f"Unsupported cancer {cancer!r}; choose one of: {', '.join(COHORTS)}")
    if not 0 <= min_confidence <= 1000:
        raise ValueError("--min-confidence must be an integer from 0 through 1000")
    output_dir = output_dir.resolve()
    dgidb_raw, dgidb_processed = fetch_dgidb_annotations(output_dir, force_download=force_dgidb)
    raw_dir = output_dir / "raw" / "string" / f"v{STRING_VERSION}"
    cancer_dir = output_dir / "cancers" / cancer
    cancer_dir.mkdir(parents=True, exist_ok=True)
    seeds_path = _seed_file_for(cancer, seed_file, output_dir)
    seeds = load_seeds(seeds_path)

    info_path = _download(f"{STRING_BASE}/protein.info.v{STRING_VERSION}/{STRING_FILES['info']}",
                          raw_dir / STRING_FILES["info"], force=force_download)
    links_path = _download(f"{STRING_BASE}/protein.links.v{STRING_VERSION}/{STRING_FILES['links']}",
                           raw_dir / STRING_FILES["links"], force=force_download)

    seed_output = cancer_dir / "seed_genes.csv"
    with seed_output.open("w", newline="", encoding="utf-8") as target:
        writer = csv.DictWriter(target, fieldnames=["gene_symbol"])
        writer.writeheader()
        writer.writerows({"gene_symbol": gene} for gene in seeds)
    nodes = cancer_dir / f"expanded_nodes_t{min_confidence}.csv"
    edges = cancer_dir / f"expanded_graph_t{min_confidence}.csv"
    reused_graph = _graph_artifacts_match(nodes, edges, seeds)
    if reused_graph:
        LOGGER.info("Reusing existing graph artifacts for %s at confidence %d", cancer, min_confidence)
    else:
        expand_via_string(seed_output, info_path, links_path, min_confidence, nodes, edges)

    # Expression is fetched for all nodes in the generated network, not only seeds.
    with nodes.open(newline="", encoding="utf-8") as source:
        graph_symbols = [row["gene_symbol"] for row in csv.DictReader(source) if row.get("gene_symbol")]
    expression = cancer_dir / "tcga_expression_scores.csv"
    expression_meta = fetch_expression(COHORTS[cancer]["study_id"], graph_symbols, expression,
                                        refresh_cache=refresh_expression, required_symbols=set(seeds))
    previously_excluded: list[str] = []
    old_manifest_path = cancer_dir / "manifest.json"
    if reused_graph and old_manifest_path.is_file():
        try:
            old_manifest = json.loads(old_manifest_path.read_text(encoding="utf-8"))
            old_expression = old_manifest.get("expression", {})
            if old_manifest.get("min_confidence_score") == min_confidence:
                previously_excluded = list(old_expression.get("excluded_unexpressed_genes", []))
        except (OSError, ValueError, TypeError):
            pass
    missing_genes = set(expression_meta.pop("missing_genes", []))
    if missing_genes:
        removed_nodes, removed_edges = _exclude_unexpressed_partners(nodes, edges, missing_genes, set(seeds))
        graph_symbols = [gene for gene in graph_symbols if gene not in missing_genes]
        LOGGER.warning(
            "Excluded %d non-seed STRING node(s) without %s expression and removed %d incident edge(s): %s",
            removed_nodes, cancer, removed_edges, ", ".join(sorted(missing_genes)),
        )
        expression_meta["excluded_unexpressed_genes"] = sorted(set(previously_excluded) | missing_genes)
        expression_meta["removed_nodes"] = removed_nodes
        expression_meta["removed_incident_edges"] = removed_edges
    elif previously_excluded:
        expression_meta["excluded_unexpressed_genes"] = previously_excluded

    repo_root = Path(__file__).resolve().parents[2]
    def config_path(path: Path) -> str:
        try:
            return path.resolve().relative_to(repo_root).as_posix()
        except ValueError:
            # External output dirs remain usable to the CLI, though the backend
            # loader requires absolute paths to consume them.
            return str(path.resolve())

    config = {
        "cancer": cancer,
        "disease": COHORTS[cancer]["disease"],
        "seed_genes": seeds,
        "string_version": STRING_VERSION,
        "min_confidence_score": min_confidence,
        "nodes_csv": config_path(nodes),
        "edges_csv": config_path(edges),
        "threshold_edges_csv": config_path(edges),
        "expression_csv": config_path(expression),
        "dgidb_csv": config_path(dgidb_processed),
    }
    # graph_loader config paths are repository-root relative (backend/data/...).
    config_path = output_dir / "cancers" / f"{cancer}.json"
    config_path.parent.mkdir(parents=True, exist_ok=True)
    config_path.write_text(json.dumps(config, indent=2) + "\n", encoding="utf-8")
    manifest = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "cancer": cancer,
        "cohort": COHORTS[cancer],
        "seed_file": str(seeds_path),
        "seed_count": len(seeds),
        "string_version": STRING_VERSION,
        "min_confidence_score": min_confidence,
        "expression": expression_meta,
        "artifacts": {str(path.relative_to(output_dir)): {"bytes": path.stat().st_size, "sha256": sha256_file(path)}
                       for path in (info_path, links_path, seed_output, nodes, edges, expression,
                                    dgidb_raw, dgidb_processed, config_path)},
    }
    manifest_path = cancer_dir / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return {"config": config_path, "manifest": manifest_path, "nodes": nodes, "edges": edges,
            "expression": expression, "dgidb_annotations": dgidb_processed,
            "node_count": len(graph_symbols)}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cancer", choices=sorted(COHORTS), default="breast")
    parser.add_argument("--min-confidence", type=int, default=900,
                        help="STRING combined_score threshold, inclusive (0-1000; default 900)")
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).parents[1] / "data")
    parser.add_argument("--seed-file", type=Path,
                        help="Cancer-specific CSV (gene_symbol column) or JSON (seed_genes array). Required except for breast.")
    parser.add_argument("--force-download", action="store_true", help="Redownload cached STRING v12 files.")
    parser.add_argument("--refresh-expression", action="store_true",
                        help="Ignore completed cBioPortal expression batches and fetch them again.")
    parser.add_argument("--force-dgidb", action="store_true",
                        help="Download the latest DGIdb interaction release again.")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    try:
        result = run(args.cancer, args.min_confidence, args.output_dir, args.seed_file,
                     force_download=args.force_download, refresh_expression=args.refresh_expression,
                     force_dgidb=args.force_dgidb)
    except KeyboardInterrupt:
        LOGGER.warning("Interrupted. Completed expression batches are cached; rerun the same command to resume.")
        return 130
    except (FileNotFoundError, ValueError, RuntimeError, URLError, OSError) as exc:
        parser.error(str(exc))
    print("Fetch and preprocessing completed:")
    for label, value in result.items():
        print(f"  {label}: {value}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
