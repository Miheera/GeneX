# Perturbation methods

## Static network

The runtime graph keeps STRING v12 combined confidence in `string_weight =
confidence_score / 1000`. It is an association-confidence score, not a
calibrated transmission probability. Runtime NetworkX `weight` and
`tissue_weight` contain expression-weighted conductance; shortest paths use
`path_weight = 1 / tissue_weight`. The experimental `PATH_COST_MODEL` setting
applies to confidence-only graph construction and does not replace the runtime
tissue-weighted path cost.

## Virtual topological knockout

Knockout removes the selected node from a graph copy and recomputes structural
metrics: weighted global efficiency, weighted betweenness, efficiency change,
and connected-component/LCC size and fraction information. This is a **Virtual Topological
Knockout**. Its structural ΔE% is not a biological dose-response prediction.
The runtime structural metrics use inverse tissue conductance. Confidence-only
graph-builder paths also provide an experimental `log` cost option.

## Fixed-graph inhibition and overexpression

Partial inhibition and overexpression leave every node, edge, STRING
confidence, tissue conductance, and path cost unchanged. Overexpression is
modeled by seeding the perturbed RWR restart vector at the target gene; the
baseline restart vector is uniform across graph nodes. It does not dynamically
modify edge attributes. Differential RWR builds the symmetric
degree-normalized operator `W' = D^-1/2 A D^-1/2` from tissue conductance
(`tissue_weight`, falling back to `weight`). On the positive-degree subgraph,
this operator is symmetric and similar to `D^-1 A`, so the operators are
cospectral; isolates retain restart mass. Symmetric normalization reduces the
degree bias of row-normalized propagation and does not inflate sparse
peripheral nodes.

For seed vector `p0`, the solver evaluates `p* = (1-alpha)p0 + alpha W'p*`.
Power iteration uses L1 tolerance `<1e-10` and a 1,000-iteration maximum by
default. The `solver="direct"` option solves `(I-alpha W')p*=(1-alpha)p0` with
SciPy sparse linear algebra and is provided as a numerical cross-check.

The API baseline uses uniform seeding across all nodes; the perturbed vector
uses the target seed. The resulting `Δr = r_pert - r_base` is multiplied by
strength, with its sign inverted for inhibition and retained for
overexpression. This is a relative model signal shift, not measured response.
Knockout is separate: it removes the node from a graph copy and calculates
Latora-style weighted global-efficiency change and betweenness interference.

GenX is an **Interactive Exploratory Network Analysis & Computational Hypothesis Generation Workbench**. Its outputs prioritize candidate target combinations for downstream wet-lab validation, rather than serving as clinical diagnostic predictors.

The UI keeps structural knockout results separate from partial-perturbation
propagation results. COSMIC, Open Targets, expression, and attack-tolerance
analyses remain structural analyses; they are not validation of RWR scores.
# Scope

> GenX is an **Interactive Exploratory Network Analysis & Computational Hypothesis Generation Workbench**. Its outputs prioritize candidate target combinations for downstream wet-lab validation, rather than serving as clinical diagnostic predictors.

