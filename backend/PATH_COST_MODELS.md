# Runtime path costs and experimental transforms

## Tissue-weighted runtime graph

The default runtime graph requires the TCGA expression dataset. Its edge
attributes distinguish STRING confidence from tissue conductance:

- `string_weight = confidence_score / 1000` preserves baseline STRING confidence.
- `tissue_weight` and NetworkX `weight` store expression-weighted conductance.
- `path_weight = 1 / tissue_weight` is used as the shortest-path cost.

The inverse conductance is used as signaling resistance in the path-cost
calculation: higher tissue conductance yields a lower path cost. This is a
graph-cost convention, not a measured physical resistance or proof of
signaling direction. The runtime
loader sets `path_cost_model` to `inverse_tissue_weight`; `PATH_COST_MODEL`
does not override this cost. If the expression input is absent,
`graph_loader.load_graph()` raises `FileNotFoundError`.

## Experimental confidence-only transform

`backend/path_cost.py` also provides `inverse` and experimental `log` transforms
for confidence-only graph construction in `backend/pipeline/graph_builder.py`:

- `inverse`: `d = 1 / w`
- `log`: `d = -log(w)`

These transforms are not the runtime tissue-weighted graph's selected cost.
STRING combined scores are association-confidence scores, not automatically
calibrated probabilities. The log transformation therefore does not establish
biological information flow. A confidence of 1 produces zero cost under the
log transform, which is unsupported by the existing global-efficiency and
weighted-betweenness calculations.
