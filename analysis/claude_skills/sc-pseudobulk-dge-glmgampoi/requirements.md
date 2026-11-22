# Requirements - sc-pseudobulk-dge-glmgampoi

Tested 2026-11 in the Crick container `r450.python310.ubuntu.22.04.v3.sif` (R 4.5.0, Bioconductor 3.22, Python 3.10).

## Python (venv)
| package | tested | role |
|---|---|---|
| anndata | 0.11.4 | input object |
| scanpy | 1.11.5 | optional (plots) |
| numpy / pandas / scipy | 2.2.6 / 2.3.3 / 1.15.3 | pseudobulk sums, ORA (`scipy.stats.hypergeom`, `false_discovery_control`) |
| fast-matrix-market | 1.7.6 | fast Matrix Market export (falls back to `scipy.io.mmwrite`) |
| matplotlib | 3.10.9 | volcano / MA plots |
| rpy2 | 3.6.9 | only when R runs inside a Jupyter notebook (`%%R` cells) |

Install without touching existing packages:
```bash
pip freeze | grep -v -E '^(-e|.*@ file)' > /tmp/constraints.txt
pip install -c /tmp/constraints.txt anndata fast-matrix-market matplotlib
```

## R
| package | tested | source |
|---|---|---|
| glmGamPoi | 1.22.0 (also tested: 1.14.3) | Bioconductor |
| BiocParallel | 1.44.0 | Bioconductor |
| Matrix | 1.7-3 | CRAN |
| fgsea | 1.36.2 | Bioconductor |
| data.table | 1.18.2.1 | CRAN |
| msigdbr | 26.1.0 | CRAN (only to export GMT files) |

```r
install.packages("BiocManager"); BiocManager::install(c("glmGamPoi", "BiocParallel", "fgsea"), update = FALSE)
install.packages(c("Matrix", "data.table", "msigdbr"))
# renv projects: renv::install(c("bioc::glmGamPoi", "bioc::BiocParallel", "bioc::fgsea", "Matrix", "data.table", "msigdbr")); renv::snapshot()
```

## Compute
Pseudobulking: RAM ~ size of the counts layer (full 280k-cell object: ~64 GB is plenty). glmGamPoi: minutes per contrast;
`workers` parallel contrasts. Batch jobs: export `OMP_NUM_THREADS` etc. to the CPU count; in a container pin `R_LIBS` to the
library (e.g. `.../R/library/linux-ubuntu-jammy/R-4.5/x86_64-pc-linux-gnu`) because batch shells do not run renv activation.

Functional test of both modes (pseudobulk / pseudoreplicate) on simulated Poisson data with no between-sample
variability: `glmgampoi_contrasts.R` (plain `Rscript`, glmGamPoi 1.14.3) ran end to end and recovered the 20 simulated
DE genes per contrast (2026-11-21). This checks the code path only - it does not validate error control; pseudoreplicate
mode remains anti-conservative on real data (non-independent replicates).
