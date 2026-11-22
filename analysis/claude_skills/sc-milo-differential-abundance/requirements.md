# Requirements - sc-milo-differential-abundance

Tested 2026-11: R 4.5.0 / Bioconductor 3.22, Python 3.10.

## R
| package | tested | source |
|---|---|---|
| miloR | 2.9.1 | Bioconductor (`BiocManager::install("miloR")`) |
| SingleCellExperiment | 1.32.0 | Bioconductor |
| BiocParallel | 1.44.0 | Bioconductor |
| edgeR | 4.8.2 | Bioconductor (miloR dependency, QL GLM) |
| data.table | 1.18.2.1 | CRAN |
| Matrix | 1.7-3 | CRAN |
| igraph | 2.2.2 | CRAN |

In renv projects install into the project library (`renv::install("bioc::miloR")`; packages only present in a user
library are invisible once renv is active).

## Python
anndata 0.11.4, numpy 2.2.6, pandas 2.3.3, matplotlib 3.10.9 (plots); rpy2 3.6.9 if R runs in a notebook.

Compute: 50k cells ~2-5 min; full 280k cells: graph + neighbourhoods 30-90 min, 128 GB RAM, 16-32 CPUs.
