# CellTypist model IPF578_geosketch_clusterName

Reference classifier for project 632 (snRNA-seq IPF, GSE286182), self-contained in this repo (nothing is looked up in project 578 at run time).
Built by `notebook_sources/00_celltypist_model/00_celltypist_model_IPF578.py` (notebook `00_celltypist_model/00_celltypist_model_IPF578.ipynb`).

| item | value |
|---|---|
| model | `IPF578_geosketch_clusterName.pkl` (1.6 MB) |
| colour table | `IPF578_clusterName_colors.csv` (clusterName -> clusterColor, 38 types, copied from the 578 object) |
| genes in model (after feature selection) | 4846 (`IPF578_geosketch_clusterName_features.csv`) |
| source object | `/nemo/stp/babs/working/boeings/projects/yunemvam/brintha.selvarajah/578_scRNAseq_IPF_integration_GSE136831_GSE136831_GSE128033/data/anndata/IPF578_geosketch.h5ad` |
| source md5 | `a4619cafb071ab8af389bd1f05c13bdd` (from `IPF578_geosketch.h5ad.md5`) |
| source cells x genes | 50,000 x 20,181; labels `clusterName` (38 types) |
| date | 2026-11-22 |
| celltypist / scanpy / scikit-learn | 1.7.1 / 1.11.5 / 1.7.2 |
| normalisation | `layers["counts"]` -> normalize_total(1e4) -> log1p, all genes |
| training | `celltypist.train(feature_selection=True, balance_cell_type=True, check_expression=True, n_jobs=16)`, other arguments default |
| validation | stratified 80/20 split by clusterName, seed 0; train 40,000 / test 10,000 cells |

## Held-out performance (sc to sc, 20 % cells)

| prediction | accuracy | balanced acc. | macro F1 | median F1 | min F1 |
|---|---|---|---|---|---|
| per_cell | 0.880 | 0.787 | 0.803 | 0.865 | 0.000 |
| majority_voting | 0.800 | 0.646 | 0.659 | 0.781 | 0.000 |

Lowest F1 (majority voting): DC_Mature (0.00, n=48), ILC_A (0.00, n=23), DC_Langerhans (0.00, n=6), PNEC (0.00, n=2), pDC (0.00, n=27), cDC1 (0.00, n=52), T_Regulatory (0.44, n=49), Aberrant_Basaloid (0.47, n=70).

The validation is within the single-cell domain and is an upper bound for single nuclei (domain shift sc to sn).
Tables in `validation/`: `heldout_summary.csv`, `heldout_per_type_metrics.csv`, `heldout_predictions.csv`, `confusion_matrix_*` (csv + png), `train_test_split.csv`.

## Use

```python
import celltypist
pred = celltypist.annotate(adata_lognorm_cp10k, model="analysis/models/IPF578_geosketch_clusterName.pkl", majority_voting=True)
```
Input must be log1p(CP10k) with gene symbols as var_names. Colours for `cta_celltypist_IPF578_color` come from `IPF578_clusterName_colors.csv`.
