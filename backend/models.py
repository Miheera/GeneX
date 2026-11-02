from __future__ import annotations

from typing import Dict, List, Literal

from pydantic import BaseModel, Field, field_validator

SCOPE_FRAMING = (
    "GenX is an Interactive Exploratory Network Analysis & Computational Hypothesis "
    "Generation Workbench. Its outputs prioritize candidate target combinations for "
    "downstream wet-lab validation, rather than serving as clinical diagnostic predictors."
)


class SignupRequest(BaseModel):
    name: str = Field(..., min_length=1, max_length=120)
    email: str = Field(..., min_length=5, max_length=254)
    institution: str | None = Field(None, max_length=160)
    password: str = Field(..., min_length=12, max_length=256)


class LoginRequest(BaseModel):
    email: str = Field(..., min_length=5, max_length=254)
    password: str = Field(..., min_length=1, max_length=256)
    remember_me: bool = True


class EmailRequest(BaseModel):
    email: str = Field(..., min_length=3, max_length=254)


class VerifyEmailRequest(BaseModel):
    token: str = Field(..., min_length=20, max_length=256)


class ResetPasswordRequest(BaseModel):
    token: str = Field(..., min_length=20, max_length=256)
    newPassword: str = Field(..., min_length=12, max_length=256)


class NodeModel(BaseModel):
    id: str
    label: str
    degree: int
    disease_score: float | None = None


class EdgeModel(BaseModel):
    source: str
    target: str
    weight: float
    tissue_weight: float | None = None


class GraphResponse(BaseModel):
    nodes: List[NodeModel]
    edges: List[EdgeModel]
    expression_provenance: dict[str, object] = Field(default_factory=dict)
    scope_framing: str = SCOPE_FRAMING


class CandidateRowModel(BaseModel):
    gene_symbol: str
    simulated: bool = False
    impact_score: float | None = None
    delta_bc_rank: int | None = None
    delta_bc_total_abs: float | None = None
    rwr_total_abs_delta: float | None = None
    rwr_total_abs_delta_with_self: float | None = None
    rwr_self_abs_delta: float | None = None
    rwr_n_shifted: int | None = None
    rwr_n_shifted_1e4_max: int | None = None
    rwr_n_shifted_5pct_max: int | None = None
    rwr_n_shifted_10pct_max: int | None = None
    rwr_participation_ratio_mean: float | None = None
    rwr_participation_ratio_std: float | None = None
    rank_pct_mean: float | None = None
    rank_pct_std: float | None = None
    rwr_total_abs_delta_degree_resid_pct: float | None = None
    impact_score_degree_resid_pct: float | None = None
    rank_pct_mean_degree_resid_pct: float | None = None
    tsi_target: float | None = None
    tsi_band: Literal["high", "medium", "low"] | None = None
    median_tpm: float | None = None
    has_observed_expression: bool = True
    expression_source: str = "observed"
    n_interactions: int = 0
    drug_names: List[str] = Field(default_factory=list)
    has_approved_drug: bool = False
    top50_signed_response_genes: List[Dict[str, float | str]] | None = None
    degree: int = 0
    network_centrality: float = 0.0
    cheap_score: float | None = None
    sample_stratum: str = "other"
    is_seed: bool = False
    is_top_degree: bool = False


class CandidateTableResponse(BaseModel):
    cancer: str = "breast"
    count: int
    pool_count: int | None = None
    rows: List[CandidateRowModel]
    simulation_scope: str = Field(
        default="Simulation-only metrics, rank percentiles, degree-residualized percentiles, and TSI are calculated only for the configured simulation pool. Pool ranks/TSI are relative to that pool, not the full graph."
    )
    scope_framing: str = SCOPE_FRAMING


class CandidateDossierResponse(CandidateRowModel):
    cancer: str = "breast"
    simulation_scope: str = "Rank percentiles and TSI are pool-relative. One-off simulations outside the configured pool leave these statistics null."
    scope_framing: str = SCOPE_FRAMING


class PerturbRequest(BaseModel):
    cancer: str = "breast"
    gene_id: str = Field(..., description="Gene symbol to perturb")
    perturbation_type: Literal["knockout", "inhibition", "overexpression"]
    strength: float = Field(default=0.5, ge=0.0, le=1.0)
    include_stability: bool = True

    @field_validator("gene_id")
    @classmethod
    def gene_id_must_not_be_empty(cls, value: str) -> str:
        if not value.strip():
            raise ValueError("gene_id must not be empty")
        return value.strip()


class ImpactedGene(BaseModel):
    gene: str
    delta_bc: float
    direction: Literal["gain", "loss"]


class PerturbResponse(BaseModel):
    experiment_type: str = "virtual_topological_knockout"
    efficiency_baseline: float
    efficiency_perturbed: float
    efficiency_delta_pct: float
    impact_score: float
    perturbation_type: str
    gene_id: str
    top_impacted: List[ImpactedGene]
    network_fragmented: bool
    connected_components: int
    lcc_size: int
    lcc_fraction: float
    isolated_genes: List[str]
    bc_baseline: Dict[str, float]
    bc_perturbed: Dict[str, float]
    approximation_method: str
    scope_framing: str = SCOPE_FRAMING


class PropagatedGene(BaseModel):
    gene: str
    rank: int
    propagation_score: float
    absolute_score: float
    delta_r: float | None = None
    stability_index: float | None = None


class PropagationResponse(BaseModel):
    target_gene: str
    perturbation_type: Literal["inhibition", "overexpression"]
    perturbation_strength: float
    propagation_model: str
    alpha: float
    propagation_scores: Dict[str, float]
    delta_r: Dict[str, float] = Field(default_factory=dict)
    stability_indices: Dict[str, float] = Field(default_factory=dict)
    stability_parameter_grid: Dict[str, list[float | int]] = Field(default_factory=dict)
    top_impacted_genes: List[PropagatedGene]
    iterations: int
    converged: bool
    ranking_strength_invariant: bool
    interpretation: str
    scope_framing: str = SCOPE_FRAMING


class SynergyRequest(BaseModel):
    cancer: str = "breast"
    gene_a: str = Field(..., description="First gene symbol")
    gene_b: str = Field(..., description="Second gene symbol (must differ from gene_a)")
    top_n: int = Field(default=20, ge=1, le=100)

    @field_validator("gene_a", "gene_b")
    @classmethod
    def gene_must_not_be_empty(cls, value: str) -> str:
        value = value.strip()
        if not value:
            raise ValueError("Gene symbol must not be empty")
        return value


class PathwayEnrichmentRequest(BaseModel):
    genes: List[str] = Field(..., min_length=1, max_length=1000)
    cancer: str = "breast"
    analysis_type: Literal["knockout", "rwr", "synergy"] = "knockout"
    context: str | None = Field(None, max_length=240)

    @field_validator("genes")
    @classmethod
    def normalize_genes(cls, genes: list[str]) -> list[str]:
        normalized = list(dict.fromkeys(gene.strip().upper() for gene in genes if gene.strip()))
        if not normalized:
            raise ValueError("genes must contain at least one non-empty gene symbol")
        return normalized


class DossierPdfRequest(BaseModel):
    gene: str = Field(..., min_length=1, max_length=32)
    cancer: str = "breast"

    @field_validator("gene")
    @classmethod
    def normalize_gene(cls, gene: str) -> str:
        return gene.strip().upper()
