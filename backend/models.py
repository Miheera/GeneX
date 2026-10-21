from __future__ import annotations
from typing import List, Literal, Dict
from pydantic import BaseModel, Field, field_validator

SCOPE_FRAMING = (
    "GenX is an Interactive Exploratory Network Analysis & Computational Hypothesis "
    "Generation Workbench. Its outputs prioritize candidate target combinations for "
    "downstream wet-lab validation, rather than serving as clinical diagnostic predictors."
)

class NodeModel(BaseModel):
    id: str
    label: str
    degree: int
    disease_score: float | None = None
    expression_source: str | None = None

class AccountRequest(BaseModel):
    institution: str = Field(..., min_length=2, max_length=160)
    email: str = Field(..., min_length=5, max_length=254)
    password: str = Field(..., min_length=12, max_length=256)

class LoginRequest(BaseModel):
    email: str = Field(..., min_length=5, max_length=254)
    password: str = Field(..., min_length=1, max_length=256)

class AuthUser(BaseModel):
    id: int
    institution: str
    email: str

class AuthResponse(BaseModel):
    user: AuthUser
    email_verified: bool = False

class EdgeModel(BaseModel):
    source: str
    target: str
    weight: float
    tissue_weight: float | None = None

class GraphResponse(BaseModel):
    nodes: List[NodeModel]
    edges: List[EdgeModel]
    expression_coverage_mode: str | None = None
    expression_observed_count: int | None = None
    expression_imputed_count: int | None = None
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
    rwr_n_shifted: int | None = Field(None, description="Secondary breadth count: maximum across the nine cells of non-self genes shifted by at least 1% of the target's cell-specific non-self maximum.")
    rwr_n_shifted_1e4_max: int | None = None
    rwr_n_shifted_5pct_max: int | None = None
    rwr_n_shifted_10pct_max: int | None = None
    rwr_participation_ratio_mean: float | None = Field(None, title="Connectivity tracking",
        description="Supplemental effective participation ratio averaged across the nine RWR cells; tracks how broadly diffusion is distributed across connected nodes.")
    rwr_participation_ratio_std: float | None = None
    rank_pct_mean: float | None = Field(None, title="Pool-relative ensemble rank percentile", description="Computed only for simulated pool genes. Mean rank percentile across nine cells, ranked among the selected pool, not all graph nodes.")
    rank_pct_std: float | None = Field(None, description="Across-cell standard deviation of pool-relative rank percentiles.")
    rwr_total_abs_delta_degree_resid_pct: float | None = Field(None, title="Pool-relative degree-adjusted RWR percentile", description="Residual percentile calculated within the simulated pool only.")
    impact_score_degree_resid_pct: float | None = Field(None, title="Pool-relative degree-adjusted knockout percentile", description="Residual percentile calculated within the simulated pool only.")
    rank_pct_mean_degree_resid_pct: float | None = Field(None, title="Pool-relative degree-adjusted rank percentile", description="Residual percentile calculated within the simulated pool only.")
    tsi_target: float | None = Field(None, description="Pool-relative ensemble top-5% rank consistency: fraction of nine cells in which this target is among the top 5% of simulated pool genes.")
    tsi_band: Literal["high", "medium", "low"] | None = Field(None, description="Pool-relative rank-consistency band: high >=8/9, medium 5-7/9, low <5/9.")
    median_tpm: float | None = None
    expression_source: str
    n_interactions: int
    drug_names: List[str]
    has_approved_drug: bool
    top50_signed_response_genes: List[Dict[str, float | str]] | None = None
    degree: int = 0
    network_centrality: float = 0.0
    cheap_score: float | None = None
    sample_stratum: str = "other"
    is_seed: bool = False
    is_top_degree: bool = False


class CandidateTableResponse(BaseModel):
    coverage: Literal["observed", "imputed"]
    cancer: str = "breast"
    count: int
    rows: List[CandidateRowModel]
    simulation_scope: str = Field(
        default="Simulation-only metrics, rank percentiles, degree-residualized percentiles, and TSI are calculated only for the configured simulation pool. Pool ranks/TSI are relative to that pool, not the full graph.",
        description="Explains the selected simulation cohort used for pool-relative statistics.",
    )
    scope_framing: str = SCOPE_FRAMING


class CandidateDossierResponse(CandidateRowModel):
    coverage: Literal["observed", "imputed"]
    cancer: str = "breast"
    simulation_scope: str = "Rank percentiles and TSI are pool-relative. One-off simulations outside the configured pool leave these statistics null."
    scope_framing: str = SCOPE_FRAMING

class PerturbRequest(BaseModel):
    gene_id: str = Field(..., description="Gene symbol to perturb")
    perturbation_type: Literal["knockout", "inhibition", "overexpression"]
    strength: float = Field(default=0.5, ge=0.0, le=1.0)

    @field_validator("gene_id")
    @classmethod
    def gene_id_must_not_be_empty(cls, v: str) -> str:
        if not v.strip():
            raise ValueError("gene_id must not be empty")
        return v.strip()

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
    """Request body for POST /api/synergy.

    Computes Synergy(i) = Δr_(a+b)(i) − Δr_a(i) − Δr_b(i) using the
    confidence-weighted RWR model on the fixed breast-cancer graph.
    This is model-derived non-additivity, not synthetic lethality evidence.
    """
    gene_a: str = Field(..., description="First gene symbol")
    gene_b: str = Field(..., description="Second gene symbol (must differ from gene_a)")
    top_n:  int = Field(default=20, ge=1, le=100, description="Number of top-ranked genes to return")

    @field_validator("gene_a", "gene_b")
    @classmethod
    def gene_must_not_be_empty(cls, v: str) -> str:
        v = v.strip()
        if not v:
            raise ValueError("Gene symbol must not be empty")
        return v
