# Requirements - sc-mofacell-multicellular-factors

Tested 2026-11: Python 3.10 + R 4.5.0 / Bioconductor 3.22 (container `r450.python310.ubuntu.22.04.v3.sif`).

## Python
| package | tested | note |
|---|---|---|
| muon | 0.1.7 | `mu.tl.mofa` wrapper |
| mofapy2 | 0.7.2 | MOFA model |
| mudata | 0.3.10 | |
| liana | 1.10.0 | `li.multi.adata_to_views`, `filter_view_markers` (1.10 = last for Python 3.10) |
| decoupler | 2.1.4 | `dc.pp.pseudobulk`, `dc.mt.ulm`, networks `dc.op.progeny/collectri/hallmark` (**internet at run time**, OmniPath) |
| statsmodels | 0.15.0 | lowess, BH |
| scanpy / anndata / numpy / pandas / scipy | 1.11.5 / 0.11.4 / 2.2.6 / 2.3.3 / 1.15.3 | |
| h5py | 3.16.0 | R2 from the model file |
| matplotlib / seaborn | 3.10.9 / 0.13.2 | |
```bash
pip freeze | grep -v -E '^(-e|.*@ file)' > /tmp/constraints.txt
pip install -c /tmp/constraints.txt 'muon==0.1.7' 'mofapy2==0.7.2' 'liana==1.10.0'
```
## R
edgeR 4.8.2 (markers), ComplexHeatmap 2.26.1, circlize 0.4.17, RColorBrewer 1.1.3 (covariate heatmap).
`BiocManager::install(c("edgeR", "ComplexHeatmap")); install.packages(c("circlize", "RColorBrewer"))`

Compute: 50k cells: ~5 min (+ seeds); full data: pseudobulking needs RAM ~ counts layer; MOFA slow convergence with 5 seeds
~30-60 min on 16 CPUs.
