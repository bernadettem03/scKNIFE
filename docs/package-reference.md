# scKNIFE package reference

## Core workflow

- `run_full_pipeline(adata, G, ...)` — fit graph-regularized NMF.
- `compute_activity_scores(adata)` — reconstruct graph-node activities.
- `run_tuning(adata, G, ...)` — tune dataset-specific parameters.

## Graphs

Use `construct_unified_graph()` with Version 1, Version 2, individual supplied GraphML files, or custom NetworkX graphs. Keep the graph fixed between tuning and final fitting.

## Downstream APIs

- `run_h_graph_clustering(adata, ...)` — select H-space Leiden clustering by silhouette and compute UMAP.
- `run_h_graph_clustering_fixed(adata, ...)` — run one specified H → PCA → neighbors → Leiden → UMAP configuration without grid search.
- `run_scanpy_KNIFE_DE(...)` — differential analysis of activity features.
- `run_activity_lr(...)` — compute activity-based ligand-receptor tables with input-fingerprinted, resumable permutation checkpoints. Optional descriptive contrasts take their levels from the arguments, for example `condition_levels=("Pre", "On")` and `response_level="E"`; requested levels are checked before permutations start.

These signaling scores are activity proxies, not CellChat communication probabilities. Use {doc}`tutorials/36721-signaling` for the descriptive 36,721-cell scoring example; see {doc}`api/signaling` for the signaling API and permutation settings.
