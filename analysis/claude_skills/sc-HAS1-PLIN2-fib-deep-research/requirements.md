# Requirements - sc-HAS1-PLIN2-fib-deep-research

Tested 2026-11 in the project 632 container `r450.python310.ubuntu.22.04.v3.sif` (Slurm preflight job 65134453).

| package | tested | use |
|---|---|---|
| python | 3.10.12 | |
| scanpy / anndata | 1.11.5 / 0.11.4 | subclustering, I/O |
| numpy / pandas / scipy | 2.2.6 / 2.3.3 / 1.15.3 | scores, nulls |
| statsmodels | 0.15.0 | BH, OLS |
| celltypist | 1.7.1 | compartment-only reference transfer, LODO |
| scvi-tools | 1.3.3 | scANVI / scArches cross-check (CPU about 20 min; cache the predictions) |
| decoupler | 2.1.4 | AUCell, PROGENy, CollecTRI ULM |
| liana | 1.10.0 | CCC (module sc-cell-cell-communication-liana) |
| plotnine / itables | 0.15.9 / 2.9.1 | figures, report tables |
| fast_matrix_market | 1.7.6 | reading the GEO mtx (1.08 GB gz) |
| R | 4.5.0 | |
| edgeR / limma | 4.8.2 / 3.66.0 | reference and project pseudobulk DE |
| lme4 | 2.0.1 | abundance GLMM, correlate LMM |
| fgsea | 1.34.2 | gene-set enrichment |
| BiocParallel / Matrix / data.table | 1.42.2 / 1.7.3 / 1.18.4 | |

Optional: glmGamPoi (book 03 method), cell2cell 0.9.0 (Tensor-cell2cell).

Compute (geosketch, 6,443 target nuclei): reference chapter 1-3 min (first read of the mtx 2.5 min), audit < 1 min, subclustering 2-3 min,
scores + transfer 3-25 min (25 min only without the scANVI cache), characterisation 2 min, LIANA by-sample the longest step. 32 CPUs / 256 GB on Slurm.
Internet: GEO FTP once for the reference; LIANA / decoupler resources cached (`net_*.csv`).
