# Graph cleaning methods

The breast-cancer network now uses one expression-supported node universe. The checked-in 13-gene seed set is unchanged; seed neighborhoods are recalculated on the retained graph. Genes were excluded solely because no TCGA BRCA raw expression record was available, before recomputing any network validation statistic.

The 21 excluded symbols and their Entrez identifiers (when mapped) and categories are listed in `removed_genes.csv`. They comprise two endogenous retroviral genes, two histone-cluster genes, eight immunoglobulin variable/like genes, six mitochondrial genes, one readthrough/fusion gene, and two unmapped LOC/readthrough transcripts. No seed was removed.

Four genes were recovered by joining cBioPortal measurements on Entrez ID using explicit graph-symbol aliases: CENPJ (55835; current approved symbol CPAP), H4-16 (121504; H4C16), SLC9A3R1 (9368; NHERF1), and OCLN (100506658; OCLN). Each has 1,082 raw records. The first three have 1,082 z-score records; OCLN has no z-score profile records, so it is retained with a null median z-score and excluded from z-score-only analyses. Those analyses report their reduced sample size (n=859).

The retained STRING confidence >=900 graph has 860 nodes and 9,265 edges. It is connected (one component; no isolates). All checked-in seeds remain present. The edge weights are rebuilt from STRING confidence and normalized TCGA expression; path costs remain inverse tissue weights.

The excluded-gene ledger records expression availability only. Categories describe the gene class and do not indicate biological irrelevance.

The graph and candidate payloads expose one boolean, `has_observed_expression`, to record that each retained gene has a direct TCGA raw-expression measurement. It is true for every current graph node. OCLN demonstrates why raw-expression provenance is distinct from z-score availability: it has raw values but no z-score profile. The field does not encode an imputed/observed mode, and no KNN values are created.
