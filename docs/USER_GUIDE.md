# GenX Workbench User Guide

**Audience:** first-time users, computational biologists, and reviewers who need to understand exactly what the interface calculates.

GenX is an exploratory cancer gene-network workbench. It helps users inspect a fixed gene-association graph, compare virtual perturbation scenarios, and prioritize hypotheses for follow-up. Its scores are computational network quantities. They are not measured perturbation responses, clinical predictions, treatment recommendations, or proof that a drug will work.

> **Current data scope:** the repository currently ships and serves a breast-cancer-focused graph (860 genes and 9,265 STRING v12 associations at the configured confidence cutoff). The cancer selector includes future-scope options, but the other cancer datasets are not configured in this checkout. Selecting one may show a dataset-scope/API error. The matrix is currently **100% observed expression**; there is no imputed coverage in the shipped candidate table. The interface's fixed coverage label reflects this current dataset.

## Contents

1. [Module 0 — Start here](#module-0--start-here)
2. [Module 1 — Sign in and account](#module-1--sign-in-and-account)
3. [Module 2 — Discover: matrix and analysis](#module-2--discover-matrix-and-analysis)
4. [Module 3 — Simulate: virtual perturbations](#module-3--simulate-virtual-perturbations)
5. [Module 4 — Plan: shortlist and validation](#module-4--plan-shortlist-and-validation)
6. [Module 5 — Formula and method reference](#module-5--formula-and-method-reference)
7. [Module 6 — Data, interpretation, and reproducibility](#module-6--data-interpretation-and-reproducibility)
8. [Module 7 — Troubleshooting and glossary](#module-7--troubleshooting-and-glossary)

---

## Module 0 — Start here

### What GenX is for

Use GenX to explore how a target sits in the current graph, how the graph's structural metrics change when a node is removed, how target-centered random-walk scores differ from a uniform baseline, and whether a pair produces a non-additive score shift. The intended output is a prioritized **research hypothesis** that can be evaluated with experiments such as CRISPR perturbation or Perturb-seq.

### What GenX does not establish

- A STRING edge is an association and is not necessarily a physical, directed, activating, or causal interaction.
- Expression-weighted connectivity does not model gene regulation, protein abundance, biochemical kinetics, dose response, or tissue-specific causal signaling.
- Virtual knockout and differential RWR are graph calculations, not cell experiments.
- A high table rank, TSI, DGIdb entry, or synergy score does not mean a target is safe, effective, clinically suitable, or experimentally validated.
- The interface is a research workbench, not a diagnostic or treatment-selection tool.

### Quick workflow

1. Sign in and open **Discover**.
2. Search the Target Discovery Matrix for genes of interest; inspect expression, existing simulation metrics, stability, and drug annotations.
3. Use a matrix row action to send a target to **Simulate**; the interactive network canvas is in Simulate.
4. Run a virtual knockout, inhibition, or overexpression; review the score definitions in [Module 5](#module-5--formula-and-method-reference).
5. Optionally examine a gene pair and save targets/pairs to your shortlist.
6. Use **Plan** to review frozen DepMap validation results and treat them as retrospective cohort associations, not individual predictions.
7. Record the graph scope, target, perturbation, strength, and parameters with any result you share.

---

## Module 1 — Sign in and account

The application requires an account to access the workbench. The auth screen supports account creation, sign-in, email verification, forgot-password/reset flows, and a sign-out action. Accounts are private to each user; there are no team or organization-sharing features. The optional institution field is self-reported.

### Create an account and sign in

1. Choose **Create account** and enter your name, email, and a password that satisfies the displayed rules. Institution is optional.
2. Accept the terms checkbox and submit. A successful creation asks you to verify your email.
3. Sign in with your email and password. Unverified users can enter the application but see a verification reminder with a resend action.
4. Use the profile/avatar control in the header to open **Profile**. The profile area contains account/preferences and session controls available in the current build. Sign out from the header control.

Passwords are stored as password hashes, not plaintext. Sessions are server-side and use an HTTP-only cookie. In local development, email delivery may be logged by the backend rather than sent; a reset/verification link must be available from the configured mail delivery path for those flows to complete.

### Shortlist privacy

Shortlist data is browser-stored and scoped by the signed-in user identifier. It is not a shared project or server-side experiment record. Use the available export action before clearing browser data if you need a portable copy.

---

## Module 2 — Discover: matrix and analysis

**Discover** focuses on the Target Discovery Matrix and expandable analysis panels. The interactive gene-association network and gene search are in **Simulate**, alongside the perturbation controls.

### 2.1 Target Discovery Matrix

The matrix lists one row per gene in the active candidate table (860 rows in the bundled breast dataset). Use it as a screening and navigation surface, not as a standalone ranking of clinical targets.

| Column | How to read it |
|---|---|
| **Gene** | Gene symbol. A seed badge marks a configured primary breast-cancer seed. |
| **TCGA Expression** | Median expression value from the bundled expression table (TPM-scale input). The shipped table labels expression as observed. This is not a per-patient value. |
| **Knockout Impact (ΔE%)** | Approximate percentage change in weighted global efficiency after virtual node removal, shown as an impact magnitude for simulated rows. A dash means no stored simulation result. |
| **Diffusion Impact (Δr)** | The table's aggregate absolute differential-RWR flux summary for a simulated row; it is not the signed shift for one selected gene in the simulator. A dash means unsimulated. |
| **Target Stability (TSI)** | Pool-relative consistency of a gene's RWR rank across nine parameter scenarios. It is a stability summary, not a probability. |
| **Druggability** | Imported DGIdb interaction annotations. “Unannotated” means no joined record in this table, not evidence that the gene cannot be targeted. |
| **Actions** | Run an on-demand simulation for an unsimulated row, send a simulated target to the simulator, or add it to the shortlist. |

Available controls include gene-symbol search, druggable-only filtering, a TSI threshold filter, simulated-only filtering, sortable headers, and page-size/pagination controls. These controls act on the loaded candidate rows in the browser. The table can scroll horizontally when the viewport is narrow; use the page scrollbar to move vertically through the rows and the analysis panels below. Simulations are computed on demand for unsimulated rows and update the row when the request completes.

**Coverage:** the current interface reports `Coverage: 100% Observed (860 targets)`. This describes the shipped candidate data, not an imputation choice. Although older screenshots or notes may show an observed/imputed toggle, imputed coverage is not available in the current shipped matrix.

**Candidate pool versus all rows:** all graph genes can appear in the cheap candidate table. The expensive precomputed simulation pool is narrower: configured seeds + their full one-hop neighborhood + top K genes by a network-only score (K defaults to 100 in the pipeline). Simulated metrics, ranks, and TSI in precomputed rows are calculated for that pool. A row outside it may initially have dashes. Running its on-demand simulation computes that gene and assigns its pool-relative stability/rank if a complete pool distribution is present.

### 2.2 Analysis drawers

The collapsed drawers below the matrix provide Attack Tolerance, DGIdb Target Annotations, STRING Threshold Sensitivity, COSMIC Benchmark, and Structural Importance vs. TCGA Expression analyses. Expand a drawer to reveal its controls, chart, table, or methodology notes. The page continues vertically through the complete drawer content; scroll the page to reach later analyses. Some analyses load on demand or when their drawer opens, and each reports its own loading or error state.

### 2.3 Network canvas and selected gene

The D3 network canvas is in **Simulate**, not Discover. Its initial display uses the 13 primary seeds and, by default, each seed's four strongest one-hop partners. Search for a gene, choose the seed-subnetwork view, or expand a selected node to its full one-hop neighborhood. Use the STRING threshold slider to hide weaker displayed edges, **Fit view** to reframe, **Reset spread** to clear saved layout positions, and **Export SVG** for a vector image. Node positions can be saved in the browser for the signed-in user. The canvas's displayed node/edge counts can differ from the full graph counts; a display filter does not rebuild the candidate dataset.

Click a node in Simulate to inspect its symbol, graph degree, and available annotations. The disease-evidence score is not currently supplied and may appear as unavailable. DGIdb records are interaction claims; missing annotation is a coverage gap. DepMap validation is in Plan. Each analysis can fail independently if its local artifact is absent; read its displayed status/error rather than assuming a missing plot means a zero result.

---

## Module 3 — Simulate: virtual perturbations

Select a gene from Discover or search for it in the simulator, choose a perturbation type, set a signal strength where applicable, and select **Run**. The simulator sends the selected gene and perturbation parameters to the backend and colors the network with the returned signed differential-RWR scores for inhibition/overexpression.

### 3.1 Knockout

Knockout removes the selected node from a **copy** of the graph. The original tissue graph remains unchanged. The result panel reports baseline and perturbed weighted global efficiency, signed efficiency change, absolute impact score, component count, largest component size/fraction, and genes with the largest sampled betweenness changes. This is a structural graph stress test; it is not a gene-essentiality assay.

### 3.2 Inhibition and overexpression

These are alternative sign conventions for differential Random Walk with Restart on the same static, expression-weighted graph. The target is used as the restart/injection seed. Inhibition returns the negative of target-centered-minus-uniform-baseline RWR; overexpression returns the positive difference. The strength slider scales the reported shift from 0 to 1. It does not change the graph edge weights or model a physical concentration.

The diverging node-color legend is clamped to the range −0.05 to +0.05 for display. Values beyond that interval use the endpoint color; the clamp is a visualization scale, not a truncation of the API result. Reset colours restores the default graph coloring.

### 3.3 Pair analysis

For inhibition/overexpression, enter a second gene and run the synergy calculation. The backend calculates the two-gene RWR shift and compares it with the sum of the single-gene shifts. The score is non-additivity under this particular network model. The evidence badge is `validated_combination` only when an explicit pair-level affirmative record is present in the local combination evidence table; otherwise it is `computational_candidate_only`. Two individual DGIdb drug annotations alone do not validate a combination.

Use the shortlist controls to save a gene or pair for later review. This is a user-scoped browser shortlist, not an experiment record.

---

## Module 4 — Plan: shortlist and validation

**Plan** stacks pathway enrichment, the Target Plan shortlist, the DepMap benchmark, and Data Sources & Provenance in that order. Use the page scrollbar to move between sections and reach the provenance cards and closing methodology note. The sections follow normal page flow and do not cover one another. Plan organizes hypotheses and validation summaries; it does not turn a candidate into a clinical recommendation.

The page sections are:

1. **Pathway enrichment:** Reactome over-representation for genes affected by the latest virtual perturbation or pair simulation. It remains empty until results are available.
2. **Target Plan:** saved genes and pairs, with an export action for the shortlist.
3. **Benchmark:** the benchmark design and interpretation notes sit beside the frozen DepMap validation results on wide screens and stack above them on narrow screens.
4. **Data Sources & Provenance:** source cards and citations, followed by a note on the default tissue-weighted edge formula.

### DepMap validation panel

The panel serves a frozen retrospective comparison between GenX target-level scores and DepMap dependency. It includes a primary correlation, confidence interval, degree baseline, target count, sensitivity analyses, and a scatterplot. The bundled cohort is breast-focused and is not a prospective patient cohort. A statistically nonzero association is not evidence of causality or individual predictive performance; a nonsignificant association means that this metric did not show detectable ranking association under that analysis and sample.

Current repository summaries report 846 eligible gene targets, with 50 breast cancer models represented in the gene-effect matrix (83 were metadata-eligible). The primary tissue-weighted RWR flux association is positive in this frozen cohort; the structural efficiency association is not statistically significant after the documented correction. Read the panel's provenance and the linked validation summary for exact metric names and intervals. Results can change only when the frozen artifacts or analysis are deliberately regenerated.

### Shortlist workflow

1. Add genes or pairs from the matrix/simulator.
2. Review the saved symbols and remove items that are no longer relevant.
3. Export a copy if you need to share or archive it.
4. Record independent evidence and planned validation outside GenX; the shortlist does not store a lab protocol or claim evidence strength.

---

## Module 5 — Formula and method reference

This section is for users who want to reproduce or interpret the calculations. Unless noted, the primary graph uses STRING combined confidence (c\ge900), arithmetic expression weighting, and RWR restart parameter \(\alpha=0.85\).

### 5.1 Graph and edge conductance

For an input STRING combined confidence score \(c_{ij}\in[0,1000]\), the normalized association weight is

\[
w_{\mathrm{STRING},ij}=\frac{c_{ij}}{1000}.
\]

The selected expression profile is min–max mapped to the bounded node factor

\[
\mathrm{Expr}_i=0.01+0.99\,\frac{x_i-x_{\min}}{x_{\max}-x_{\min}},
\]

where \(x_i\) is the input expression value (the constant-profile case maps every node to 1). Thus expression factors are in \([0.01,1.00]\). For the default arithmetic mode, the tissue-contextualized edge conductance is

\[
w_{\mathrm{tissue},ij}=w_{\mathrm{STRING},ij}\,\frac{\mathrm{Expr}_i+\mathrm{Expr}_j}{2}.
\]

The raw normalized STRING confidence is retained as `string_weight`; the contextualized conductance is stored as `tissue_weight`/`weight`. The configured minimum confidence filters edges before construction. Retained graph nodes need expression values: the graph loader raises an error for missing values rather than silently imputing them. A missing expression file raises `FileNotFoundError`.

Shortest-path algorithms use resistance/cost, not conductance:

\[
\mathrm{path\_weight}_{ij}=c(i,j)=\frac{1}{w_{\mathrm{tissue},ij}}.
\]

### 5.2 Random Walk with Restart (RWR)

Let \(A\) be the symmetric weighted adjacency matrix, \(D\) its weighted-degree diagonal, and \(p\) the restart probability vector. GenX uses the column-stochastic transition operator

\[
M=A D^{-1},\qquad \sum_i M_{ij}=1
\]

for non-dangling columns. A dangling node receives a self-loop so its column also sums to one. The converged score vector solves

\[
r=(1-\alpha)p+\alpha Mr.
\]

The default \(\alpha=0.85\); the power iteration stops when the L₁ change between successive vectors is below the configured tolerance (default \(10^{-10}\)), up to the configured iteration cap. The direct sparse solver is checked against a residual tolerance no larger than \(10^{-9}\). The restart vector is uniform over the selected seed genes; for the baseline it is uniform over all graph nodes.

### 5.3 Differential RWR and signal strength

Let \(r_t\) be RWR seeded at the target (or target set), and \(r_0\) be the uniform-all-node baseline. For node \(i\), perturbation strength \(s\in[0,1]\), and sign \(q\),

\[
\Delta r_i=q\,s\,(r_{t,i}-r_{0,i}),\qquad
q=\begin{cases}+1&\text{overexpression},\\-1&\text{inhibition.}\end{cases}
\]

This represents a probability-flux redistribution under the restart model. It does not mean expression abundance changed by \(s\), and it is not a time-dependent response. The simulator's displayed color uses a visual clamp at \(\pm0.05\).

### 5.4 Virtual knockout: weighted global efficiency

For a graph with \(n\) nodes and shortest-path resistance \(d(i,j)\), global efficiency is

\[
E(G)=\frac{1}{|S|(n-1)}\sum_{i\in S}\sum_{j\ne i}\frac{1}{d(i,j)},
\]

where \(S\) is a reproducible set of source nodes (up to 100; seed 42). Unreachable pairs contribute zero because only reachable path lengths are returned. The same source set is used before/after removal. For target \(g\),

\[
\Delta E\%=100\,\frac{E(G\setminus g)-E(G)}{E(G)},\qquad
\mathrm{impact\_score}=|\Delta E\%|.
\]

The impact score is rounded to two decimal places in the knockout routine. The signed change indicates whether the measured efficiency fell or rose; the displayed impact magnitude discards that direction. Weighted betweenness also uses inverse tissue weight and deterministic approximation (up to 100 samples, seed 42); its changes are structural centrality changes.

### 5.5 Candidate table and candidate-pool score

The inexpensive table contains graph-wide degree, approximate weighted betweenness, expression, annotations, and flags. A per-gene network-only score for selecting additional simulation targets is

\[
\mathrm{cheap\_score}(g)=\frac{P_{\mathrm{degree}}(g)+P_{\mathrm{betweenness}}(g)}{2},
\]

where each \(P\) is the empirical percentile rank across graph genes. The precomputed simulation pool is

\[
\mathcal{P}=\text{primary seeds}\;\cup\;\text{all their one-hop neighbors}\;\cup\;\text{top }K\text{ genes by cheap score},
\]

with default \(K=100\). The pool is a union, so overlaps do not create duplicate genes. `sample_stratum` is assigned by priority: `seed`, then `top_degree` (top 20 by unweighted degree), then `one_hop`, then `random_fill`. `is_top_degree` is a separate boolean flag. A cheap full-graph row may exist while knockout/RWR fields remain null until that gene is simulated.

### 5.6 Matrix diffusion summary and TSI

Each simulated gene has nine RWR scenarios: STRING cutoffs \(c\in\{800,900,950\}\) crossed with \(\alpha\in\{0.70,0.85,0.90\}\). For a scenario, the non-self absolute shift summary is

\[
F_g(c,\alpha)=\frac{1}{|V|}\sum_{i\ne g}|\Delta r_i(c,\alpha)|.
\]

The matrix field `rwr_total_abs_delta` is the mean of this value over the nine scenarios (the code's per-scenario summary excludes the target itself, then divides by the graph node count). It is therefore an aggregate **magnitude**, not a signed \(\Delta r\) for one node.

For each scenario, simulated genes are ranked by non-self total absolute shift. The best 5% are counted, with \(m=\max(1,\lceil0.05|\mathcal{P}|\rceil)\). The current pipeline's target stability is

\[
\mathrm{TSI}(g)=\frac{1}{9}\sum_{k=1}^{9}\mathbf{1}\{g\text{ ranks in the top }m\text{ in scenario }k\}.
\]

Thus TSI takes values in increments of \(1/9\). Bands are `high` for at least 8/9 top-five-percent hits, `medium` for 5–7/9, otherwise `low`. This is a rank-persistence measure relative to the simulated cohort/pool, not a standard deviation-based confidence or probability. Exact ranks and TSI are pool-relative; a one-off simulation is compared with the stored pool distribution when it is available.

### 5.7 Synergy / non-additivity

For genes \(a\), \(b\), and node \(i\), the pair score is

\[
S_{ab}(i)=\Delta r_{\{a,b\}}(i)-\Delta r_{\{a\}}(i)-\Delta r_{\{b\}}(i).
\]

The combination uses the two genes as the restart seed set. A nonzero score indicates non-additivity under this RWR setup; it does not establish synergy in a biological or pharmacological sense. Evidence status is determined separately from a pair-level evidence table.

### 5.8 Statistical comparison and multiple testing

The frozen DepMap analysis compares target scores with a dependency outcome derived from negative median Chronos gene-effect values across represented breast cell models. Spearman's rank correlation is

\[
\rho_s=\mathrm{corr}(\mathrm{rank}(x),\mathrm{rank}(y)).
\]

The 95% bootstrap interval resamples eligible genes with replacement (the checked-in analysis uses 1,000 replicates and a fixed seed). The reported asymptotic p-value tests a zero rank association under its statistical assumptions. Benjamini–Hochberg q-values correct the documented family of tested associations. These statistics describe association in the frozen cohort; they do not provide a causal effect or patient-level forecast.

---

## Module 6 — Data, interpretation, and reproducibility

### Data provenance in brief

- **Network:** processed human STRING v12 gene associations; the shipped cleaned graph has 860 nodes and 9,265 edges at confidence ≥900.
- **Expression:** TCGA BRCA PanCancer Atlas RNA-seq-derived expression profile used for edge contextualization and median TPM display. Runtime graph loading requires the expression dataset and fails if it is absent; retained genes with missing expression are rejected rather than silently filled.
- **Seed genes:** the bundled primary breast-cancer seed configuration contains 13 genes. Their one-hop neighborhood is included in the simulation pool without truncating to a fixed number of partners; the canvas's initial visualization separately shows up to four strongest partners per seed.
- **Drug annotations:** local DGIdb-derived interaction records. An annotation is evidence of a reported interaction, not a clinical drug recommendation.
- **Validation:** frozen DepMap Public 26Q1 cohort artifacts, analyzed retrospectively. The UI serves local results; it does not run a new external validation for each user action.

### Reproducible interpretation checklist

When reporting an observation, capture:

1. Gene or gene pair and cancer configuration (currently breast only).
2. Perturbation type and strength; knockout is node removal, while inhibition/overexpression are differential RWR signs.
3. Graph version/configuration, STRING threshold, expression weighting, and RWR \(\alpha\) if changed.
4. Whether a metric is a full-graph result, pool-relative statistic, or canvas-only visualization.
5. Simulation status and candidate-pool membership.
6. Data source, cohort, sample size, and uncertainty for validation statistics.
7. The distinction between computational evidence and explicit pair-level experimental evidence.

For methodology details and frozen result artifacts, see [`DOCUMENTATION.md`](../DOCUMENTATION.md), [`docs/GENX_V2_METHODOLOGY_SPEC.md`](GENX_V2_METHODOLOGY_SPEC.md), [`docs/METHODS_GRAPH_CLEANING.md`](METHODS_GRAPH_CLEANING.md), and the validation summary under `validation/results/`. The Plan view's **Data Sources & Provenance** section links to the source papers and databases. For the current multi-cancer implementation boundaries and onboarding steps, see [`docs/MULTI_CANCER_EXTENSIBILITY.md`](MULTI_CANCER_EXTENSIBILITY.md).

---

## Module 7 — Troubleshooting and glossary

### Common problems

| What you see | What to check |
|---|---|
| Sign-in page repeats or the app returns to `/auth` | The browser session may be missing/expired. Confirm the backend is running, then sign in again. |
| Candidate matrix does not load | Check that the API is reachable and the candidate CSV is present for the selected configuration. Reload after the backend starts. |
| “Data for this cancer type is not configured yet” | Only the breast dataset is bundled in the current checkout; choose Breast Cancer. |
| A gene has dashes in knockout/diffusion/TSI | It may be present in the all-node cheap table but outside the precomputed simulation pool. Use **Run Simulation** and wait for completion. |
| A simulation is still running | The request performs network computations. Keep the app open; if it fails, read the inline error and check the backend console for the corresponding request. |
| Druggability says Unannotated | No joined DGIdb record was found. This does not establish that the gene is undruggable. |
| Network appears to have fewer nodes than the table | The canvas initially displays a seed-centered subnetwork, not all graph nodes. Expand a node or change the canvas view. |
| Reset/verification email does not arrive | Local development may log email contents instead of sending email. Check the configured SMTP setup/backend output, and avoid sharing reset links. |
| Validation panel is unavailable | The frozen validation artifacts may be missing or unreadable in the local checkout. This is an artifact availability issue, not a zero correlation. |

### Glossary

- **Association edge:** a STRING-supported relationship between gene products; direction and causality are not implied.
- **Conductance:** edge weight favoring propagation or short paths; here it is normalized STRING confidence adjusted by the pair's expression factor.
- **Resistance/path cost:** inverse edge conductance used by shortest-path calculations.
- **RWR:** Random Walk with Restart, a steady-state graph diffusion calculation that repeatedly returns probability mass to seed nodes.
- **Restart vector:** distribution of probability injected at each iteration; target-seeded for the perturbation and uniform over all nodes for the reference baseline.
- **Flux shift / Δr:** signed difference between target-seeded and baseline RWR scores after applying perturbation sign and strength.
- **Global efficiency:** average inverse shortest-path cost over ordered source-target pairs; unreachable pairs contribute zero.
- **Betweenness:** fraction of shortest paths passing through a node, approximated here with reproducible sampling and weighted path costs.
- **TSI:** proportion of parameter scenarios in which a gene remains in the top 5% of simulated non-self RWR shift magnitudes.
- **Candidate pool:** genes selected for expensive precomputed simulations; not the same as all genes listed in the matrix.
- **DGIdb interaction:** an imported drug-gene interaction claim; it does not establish approval, efficacy, or clinical appropriateness.
- **Computational candidate only:** no qualifying pair-level validation entry was found in the configured combination evidence table.
- **Validated combination:** a qualifying affirmative pair-level evidence record exists in that local table; users should inspect the source and study context.

---

## For maintainers

This is a user-facing guide, but its formulas intentionally mirror the current source implementation. If the graph weighting, RWR semantics, candidate-pool composition, TSI, cohort, or screen labels change, update this file alongside the relevant methodology specification. The precise runtime defaults are configured in `backend/graph_loader.py`, `backend/propagation.py`, and `backend/pipeline/build_candidate_table.py`.
