# Requirements - sc-cell-cell-communication-liana

Tested 2026-11, Python 3.10 (container `r450.python310.ubuntu.22.04.v3.sif`). No R needed.

| package | tested | note |
|---|---|---|
| liana | **1.10.0** | last liana-py release supporting Python 3.10 (newer need >= 3.11) |
| cell2cell | 0.9.0 | Tensor-cell2cell |
| tensorly | 0.9.0 | installed with cell2cell |
| kneed | 0.9.0 | elbow detection (installed with cell2cell) |
| scanpy / anndata | 1.11.5 / 0.11.4 | |
| numpy / pandas / scipy | 2.2.6 / 2.3.3 / 1.15.3 | |
| statsmodels | 0.15.0 | OLS factor tests, BH |
| plotnine | 0.15.9 | liana plots (`li.pl.dotplot`, `li.pl.tileplot` return plotnine objects) |
| matplotlib / seaborn | 3.10.9 / 0.13.2 | heatmaps |

```bash
pip freeze | grep -v -E '^(-e|.*@ file)' > /tmp/constraints.txt     # protect the existing stack
pip install -c /tmp/constraints.txt 'liana==1.10.0' cell2cell
```
Resources (LR databases) ship with liana - no internet needed at run time.

Compute: `rank_aggregate` with 1,000 permutations on 50k cells and ~40 cell types: minutes per condition (8 jobs).
`by_sample` (no permutations): ~10 min for 80 samples. Tensor: ~25-40 s per rank and run for (80, ~2000 LR, 38, 38);
plan 16-32 CPUs, 64-128 GB RAM for full data.
