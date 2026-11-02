# Data Sources

This file documents how to re-download the large raw data files that are **excluded from git**
(see `/.gitignore`). All other data (cosmic, disgenet, processed outputs) are tracked normally.

---

## 1. `major_project_dataset/` (~611 MB) — root-level legacy copy

This is a legacy/root-level mirror of the STRING and DisGeNET source files kept for convenience.
It is **not** used directly by the pipeline (the pipeline reads from `data/raw/` below).

| Filename | Source |
|----------|--------|
| `9606.protein.info.v12.0.txt` | STRING DB v12.0 |
| `9606.protein.links.v12.0.txt` | STRING DB v12.0 |
| `curated_gene_disease_associations.txt` | DisGeNET |

**Download instructions:**

```bash
# STRING DB v12.0 — human protein info and links
# Navigate to: https://string-db.org/cgi/download?species_text=Homo+sapiens
# Download "protein.info" and "protein.links" for organism 9606 (Homo sapiens), version 12.0.
# Place the unzipped .txt files into:  major_project_dataset/<filename>/<filename>

# DisGeNET curated associations
# Navigate to: https://www.disgenet.org/downloads
# Download "Curated gene-disease associations" (curated_gene_disease_associations.tsv or .txt).
# Place into: major_project_dataset/curated_gene_disease_associations.txt/curated_gene_disease_associations.txt
```

---

## 2. `backend/data/raw/string/` (~95 MB) — pipeline input files

These are the compressed STRING DB files consumed directly by the data pipeline scripts
(`pipeline/filter_string.py`, `pipeline/map_identifiers.py`, etc.).

| Filename | Version | Note |
|----------|---------|------|
| `9606.protein.info.v12.0.txt.gz` | STRING v12.0 | Protein metadata |
| `9606.protein.links.v12.0.txt.gz` | STRING v12.0 | Protein interaction links |
| `9606.protein.actions.v11.0.txt.gz` | **STRING v11.0** | Action-type annotations — v12.0 does **not** publish this file; v11.0 is the latest available |

**Download instructions:**

```bash
# Go to: https://string-db.org/cgi/download?species_text=Homo+sapiens
# Select organism: Homo sapiens (taxon ID 9606)
#
# For v12.0 files (protein.info and protein.links):
#   Download the .txt.gz files directly — no extraction needed; the pipeline reads gzipped input.
#
# For protein.actions (v11.0 only):
#   Switch the version selector to v11.0 on the same download page, or use:
#   https://stringdb-static.org/download/protein.actions.v11.0/9606.protein.actions.v11.0.txt.gz
#
# Place all three .gz files into:  backend/data/raw/string/
```

---

## Additional public source inputs

The following public source files may be present locally for the analyses. They
are raw inputs and are excluded from source control; do not add them when
committing code or derived graph outputs:

| Path | Size | Source |
|------|------|--------|
| `data/raw/cosmic/cancer_gene_census.csv` | ~185 KB | [COSMIC](https://cancer.sanger.ac.uk/census) |
| `data/raw/disgenet/search_C0006142.*` | ~32 KB | [DisGeNET](https://www.disgenet.org) |
| `data/raw/disgenet/search_C0678222.*` | ~32 KB | [DisGeNET](https://www.disgenet.org) |

## Cleaned graph and expression provenance

The shipped breast graph contains 860 genes and 9,265 edges at STRING confidence ≥900. Its retained nodes have observed TCGA BRCA expression; no KNN expression imputation is used. Four records (CENPJ, H4-16, SLC9A3R1, OCLN) were resolved through Entrez IDs. OCLN has raw expression but no profile z-scores and is represented with a blank median z-score. The 21 expression-unavailable exclusions and their categories are listed in `docs/removed_genes.csv`; details are in `docs/METHODS_GRAPH_CLEANING.md`.

## Publication citations and interpretation

| Dataset | Citation | Use and version notes |
|---|---|---|
| STRING human protein associations v12.0 | Szklarczyk D, et al. *The STRING database in 2023: protein–protein association networks and functional enrichment analyses for any sequenced genome of interest.* Nucleic Acids Research. 2023;51(D1):D638–D646. [doi:10.1093/nar/gkac1000](https://doi.org/10.1093/nar/gkac1000). | Human network; processed graph threshold `c ≥ 900`. STRING scores represent functional/physical association evidence and do not imply direction or causality. |
| TCGA PanCancer Atlas | Hoadley KA, et al. *Cell-of-Origin Patterns Dominate the Molecular Classification of 10,000 Tumors from 33 Types of Cancer.* Cell. 2018;173(2):291–304.e6. [doi:10.1016/j.cell.2018.03.022](https://doi.org/10.1016/j.cell.2018.03.022). | Local expression context is TCGA BRCA. The checked-in `median_expression` values are normalized for edge weighting and must not be called raw TPM absent matching source metadata. This citation is contextual; it does not uniquely identify the exact local expression export. |
| DepMap Public 26Q1 / Project Achilles | Meyers RM, et al. *Computational correction of copy-number effect improves specificity of CRISPR-Cas9 essentiality screens in cancer cells.* Nature Genetics. 2017;49:1779–1784. [doi:10.1038/ng.3984](https://doi.org/10.1038/ng.3984). Chronos: Dempster JM, et al. *Chronos: a cell population dynamics model of CRISPR experiments that improves inference of gene fitness effects.* Genome Biology. 2021;22:343. [doi:10.1186/s13059-021-02540-7](https://doi.org/10.1186/s13059-021-02540-7). [26Q1 release notice](https://forum.depmap.org/t/announcing-the-26q1-release/4606). | Frozen retrospective breast cohort; the Chronos method citation is separate from the earlier Meyers CRISPR essentiality paper. |
| DGIdb drug–gene interactions | Freshour SL, et al. *Integration of the Drug–Gene Interaction Database (DGIdb 4.0) with open crowdsource efforts.* Nucleic Acids Research. 2021;49(D1):D1144–D1151. [doi:10.1093/nar/gkaa1084](https://doi.org/10.1093/nar/gkaa1084). | The raw local `data/interactions.tsv` records DGIdb v5.0.11 and data version Dec-2023; the citation identifies the foundational v4.0 paper. Local annotations are interaction claims, not clinical efficacy. |
| Reactome Pathways Gene Set | [Official Reactome current download](https://reactome.org/download/current/ReactomePathways.gmt.zip). | The local `data/pathways/ReactomePathways.gmt` was downloaded from Reactome's current release archive on 2026-11-01 and is used for local hypergeometric gene-set over-representation. |
| COSMIC Cancer Gene Census | Tate JG, et al. *COSMIC: the Catalogue Of Somatic Mutations In Cancer.* Nucleic Acids Research. 2019;47(D1):D941–D947. [doi:10.1093/nar/gky1015](https://doi.org/10.1093/nar/gky1015). | Local breast annotations support comparison against CGC Tier 1 driver classifications. The local CSV does not identify its COSMIC release, so it is not verified as v99 or later. |

The user-facing citation panel is in **Plan → Data Sources & Provenance**. For the multi-cancer implementation status and onboarding checklist, see [`docs/MULTI_CANCER_EXTENSIBILITY.md`](../../docs/MULTI_CANCER_EXTENSIBILITY.md).
