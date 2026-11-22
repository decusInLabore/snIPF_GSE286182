# Requirements - sc-cell-proportion-analysis

Tested 2026-11: R 4.5.0 / Bioconductor 3.22, Python 3.10 (container `r450.python310.ubuntu.22.04.v3.sif`).

## R
| package | tested | source |
|---|---|---|
| sccomp | 2.2.0 | Bioconductor |
| cmdstanr | 0.9.0.9000 | Stan r-universe (`https://stan-dev.r-universe.dev`), not CRAN |
| instantiate | 0.2.3 | CRAN (sccomp dependency; needs the patch in `scripts/proportions.R`) |
| speckle | 1.10.0 | Bioconductor (propeller) |
| limma | 3.66.0 | Bioconductor |
| CmdStan | 2.38.0 | `cmdstanr::install_cmdstan(dir = <shared dir>)` once; path in env var `CMDSTAN` |

```r
options(repos = c(CRAN = "https://cloud.r-project.org", stan = "https://stan-dev.r-universe.dev"))
install.packages("cmdstanr"); install.packages("instantiate")
BiocManager::install(c("sccomp", "speckle", "limma"), update = FALSE)
cmdstanr::install_cmdstan(dir = "/shared/package_caches/cmdstan", cores = 8)   # once per site; set CMDSTAN to the created folder
```
Environment variables (export into containers too, e.g. `SINGULARITYENV_CMDSTAN`): `CMDSTAN` (CmdStan folder),
`SCCOMP_CACHE` (compiled-model cache directory; first compilation ~2 min).

## Python
| package | tested | note |
|---|---|---|
| pertpy[coda] | 0.10.0 | scCODA; the `coda` extra (arviz 0.23.4, toytree 3.0.11, ete3 3.1.3) is required, otherwise `pt.tl.Sccoda` is a placeholder |
| jax / jaxlib / numpyro | 0.6.2 / 0.6.2 / 0.19.0 | NUTS sampler (CPU) |
| statsmodels | 0.15.0 | needs the import shim `patch_pertpy_statsmodels()` |
| anndata / pandas / numpy | 0.11.4 / 2.3.3 / 2.2.6 | |
| matplotlib / seaborn | 3.10.9 / 0.13.2 | figures |

```bash
pip freeze | grep -v -E '^(-e|.*@ file)' > /tmp/constraints.txt
pip install -c /tmp/constraints.txt 'pertpy[coda]==0.10.0'
```
Compute: obs only (no expression matrix) - 16 GB RAM. Measured (79 samples, 38 cell types, 32 CPUs): sccomp + propeller +
scCODA (20k + 5k draws) together 73 min.
