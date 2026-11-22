# title: CellTypist reference model from the IPF 578 geosketch
# %% [markdown]
# # CellTypist reference model trained on the project 578 geosketch
#
# This chapter builds the reference classifier used later to label the GSE286182 nuclei (`cta_celltypist_IPF578`).
#
# * **Reference**: the geosketch of the project 578 single-**cell** IPF integration (`IPF578_geosketch.h5ad`, 50,000 cells,
#   38 harmonised cell types in `clusterName`, GSE136831 + GSE128033 integration). Provenance (path, md5, date, versions)
#   is recorded in `analysis/models/README.md`.
# * **Query (later)**: the project 632 single-**nucleus** data (GSE286182). The model is **not** applied here.
# * **Model**: multinomial logistic regression (CellTypist) on log1p(CP10k) expression of all genes, two-pass feature
#   selection (`feature_selection=True`), cell types balanced during training (`balance_cell_type=True`).
# * **Validation**: stratified 80/20 split by `clusterName`; model trained on 80 %, predictions on the held-out 20 % with and
#   without majority voting; per-type precision / recall / F1 and a confusion matrix. The **final** model is then trained on all
#   50,000 cells and stored in the repo (`analysis/models/IPF578_geosketch_clusterName.pkl`), together with the colour table
#   (`IPF578_clusterName_colors.csv`) so that project 632 never needs project 578 at run time.
#
# **sc to sn domain shift.** The reference is single-cell (whole-cell cytoplasm + nucleus) RNA-seq, the query is single-nucleus
# RNA-seq. Nuclei carry more intronic / pre-mRNA reads, lower counts per gene, little mitochondrial and ribosomal-protein RNA
# and different 10x chemistry/gene models. The held-out validation below is **within-domain (sc to sc)** and therefore an
# **upper bound** of the accuracy on nuclei; the labels transferred to 632 must be judged against marker genes and the author
# annotation, not by these F1 values alone.

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - CellTypist expects log1p-normalised expression (counts scaled to 10,000 per cell); `check_expression=True` verifies this.
# - Always validate a transfer model on held-out cells of the reference before using it on a new dataset.
# - Majority voting smooths predictions over over-clusters of the query and usually raises accuracy; report both.
#
# Further reading: [Annotation](https://www.sc-best-practices.org/cellular_structure/annotation.html){target="_blank"} · [CellTypist](https://www.celltypist.org/){target="_blank"}
# :::

# %%
USE_GEOSKETCH = False   # not applicable: the reference object is the 578 geosketch (read-only input)
design, samples = setup_chapter("00_celltypist_model_IPF578.ipynb")
import scanpy as sc, anndata as ad, scipy.sparse as sp, matplotlib.pyplot as plt, seaborn as sns, celltypist, sklearn, hashlib, datetime, shutil
from celltypist import models
from sklearn.model_selection import train_test_split
from sklearn.metrics import precision_recall_fscore_support, confusion_matrix, accuracy_score, balanced_accuracy_score, cohen_kappa_score

# parameters (recorded in analysis/models/README.md)
SRC_H5AD = Path("/nemo/stp/babs/working/boeings/projects/yunemvam/brintha.selvarajah/578_scRNAseq_IPF_integration_GSE136831_GSE136831_GSE128033/data/anndata/IPF578_geosketch.h5ad")
LABEL, COLOR = "clusterName", "clusterColor"
SEED, TEST_SIZE = 0, 0.2
N_JOBS = int(os.environ.get("SLURM_CPUS_PER_TASK", 4))
TRAIN_KW = dict(feature_selection=True, balance_cell_type=True, check_expression=True, n_jobs=N_JOBS)
MODELS = REPO / "analysis" / "models"; MODELS.mkdir(parents=True, exist_ok=True)
DATA_MODELS = ROOT / "data" / "models"; DATA_MODELS.mkdir(parents=True, exist_ok=True)
VAL_DIR = MODELS / "validation"; VAL_DIR.mkdir(exist_ok=True)
SRC_MD5 = Path(str(SRC_H5AD) + ".md5").read_text().split()[0]
print("celltypist", celltypist.__version__, "| scanpy", sc.__version__, "| sklearn", sklearn.__version__, "| n_jobs", N_JOBS)
print("source md5 (from .md5 file):", SRC_MD5)

# %% [markdown]
# ## Reference object and normalisation
# Raw integer counts (`layers["counts"]`) are scaled to 10,000 counts per cell and log1p transformed, on **all genes**
# (no variable-gene subset), as CellTypist requires.

# %%
ref = ad.read_h5ad(SRC_H5AD)
print(ref)
print("layers:", list(ref.layers), "| obs cols:", [c for c in ref.obs.columns if c.startswith(("cluster", "sample", "meta"))][:12])
X = ref.layers["counts"]
print("counts: integer-valued =", bool(np.allclose((X.data if sp.issparse(X) else X)[:10000] % 1, 0)), "| min", X.min(), "| max", X.max())
adata = ad.AnnData(X=X.copy().astype(np.float32), obs=ref.obs[[LABEL, COLOR]].copy(), var=ref.var[[]].copy())
adata.obs_names, adata.var_names = ref.obs_names, ref.var_names
adata.obs[LABEL] = adata.obs[LABEL].astype(str)
sc.pp.normalize_total(adata, target_sum=1e4); sc.pp.log1p(adata)
print("row sums of expm1(X) (should be 1e4):", np.asarray(np.expm1(adata.X[:5]).sum(1)).ravel().round(1))
print("cells x genes:", adata.shape, "| n types:", adata.obs[LABEL].nunique())
colors = ref.obs[[LABEL, COLOR]].drop_duplicates().set_index(LABEL)[COLOR]
assert colors.index.is_unique and colors.str.match(r"^#[0-9A-Fa-f]{6}$").all(), "one hex colour per type expected"
del ref

# %%
# colour table for project 632 (so that 632 never needs 578 at run time)
col_df = colors.rename("clusterColor").rename_axis("clusterName").reset_index().sort_values("clusterName")
col_df.to_csv(MODELS / "IPF578_clusterName_colors.csv", index=False)
n_per = adata.obs[LABEL].value_counts().rename_axis("clusterName").reset_index(name="n_cells")
n_per = n_per.merge(col_df, on="clusterName")
table_show(n_per, "reference_cell_numbers", "Reference cells per cell type (clusterName) in the 578 geosketch and the colour carried over to project 632.", init=True)

# %% [markdown]
# ## Stratified 80/20 split and validation model

# %%
idx = np.arange(adata.n_obs)
tr, te = train_test_split(idx, test_size=TEST_SIZE, stratify=adata.obs[LABEL].values, random_state=SEED)
A_tr, A_te = adata[tr].copy(), adata[te].copy()
split = pd.DataFrame({"cell_id": adata.obs_names, "split": "train"}); split.loc[te, "split"] = "test"
split.to_csv(VAL_DIR / "train_test_split.csv", index=False)
print("train", A_tr.shape, "test", A_te.shape)
t0 = datetime.datetime.now()
model_val = celltypist.train(A_tr, labels=LABEL, **TRAIN_KW)
print("validation model trained in", datetime.datetime.now() - t0, "| genes in model:", len(model_val.features), "| types:", len(model_val.cell_types))

# %% [markdown]
# ## Held-out predictions: per-type precision, recall, F1

# %%
t0 = datetime.datetime.now()
pred = celltypist.annotate(A_te, model=model_val, majority_voting=True)
print("predicted in", datetime.datetime.now() - t0)
pl = pred.predicted_labels
truth = A_te.obs[LABEL].values
res = {"per_cell": pl["predicted_labels"].values, "majority_voting": pl["majority_voting"].values}
types = sorted(set(truth) | set(res["per_cell"]) | set(res["majority_voting"]))
pd.DataFrame({"cell_id": A_te.obs_names, "true": truth, "pred_per_cell": res["per_cell"], "pred_majority_voting": res["majority_voting"],
              "max_prob": pred.probability_matrix.max(axis=1).values}).to_csv(VAL_DIR / "heldout_predictions.csv", index=False)
metrics, summary = {}, []
for k, p in res.items():
    pr, rc, f1, sup = precision_recall_fscore_support(truth, p, labels=types, zero_division=0)
    metrics[k] = pd.DataFrame(dict(clusterName=types, precision=pr, recall=rc, f1=f1, support=sup))
    summary.append(dict(prediction=k, accuracy=accuracy_score(truth, p), balanced_accuracy=balanced_accuracy_score(truth, p),
                        macro_F1=f1[sup > 0].mean(), median_F1=np.median(f1[sup > 0]), weighted_F1=np.average(f1, weights=sup),
                        min_F1=f1[sup > 0].min(), kappa=cohen_kappa_score(truth, p), n_test_cells=len(truth)))
summary = pd.DataFrame(summary).round(4); summary.to_csv(VAL_DIR / "heldout_summary.csv", index=False)
both = metrics["per_cell"].merge(metrics["majority_voting"], on=["clusterName", "support"], suffixes=("_per_cell", "_majority_voting"))
both = both.sort_values("f1_majority_voting").round(4)
both.to_csv(VAL_DIR / "heldout_per_type_metrics.csv", index=False)
table_show(summary, "heldout_summary", "Held-out (20 %, stratified) performance of the validation model, per cell and with majority voting.")
table_show(both, "heldout_per_type", "Per-type precision, recall and F1 on the held-out cells, ordered by majority-voting F1 (support = held-out cells of that type).")

# %%
srt = both.set_index("clusterName")
fig, ax = plt.subplots(figsize=(8, 8))
y = np.arange(len(srt))
ax.barh(y - 0.2, srt.f1_per_cell, height=0.4, color="#7DD2FF", label="per cell")
ax.barh(y + 0.2, srt.f1_majority_voting, height=0.4, color="#3264B9", label="majority voting")
ax.set_yticks(y); ax.set_yticklabels([f"{t} (n={n})" for t, n in zip(srt.index, srt.support)], fontsize=7)
ax.set_xlabel("F1 (held-out 20 %)"); ax.set_xlim(0, 1.02); ax.legend(loc="lower right")
ax.set_title("Per-type F1 on held-out cells", loc="left")
fig_show(fig, "heldout_f1_per_type", "Per-type F1 of the validation model on the held-out 20 % of the 578 geosketch (single-cell to single-cell), per cell (light blue) and with majority voting (dark blue).")

# %% [markdown]
# ## Confusion matrix (per-cell prediction)
# Rows are the true labels, columns the predicted labels; values are the fraction of the true type (row-normalised).
# The raw count matrix is stored as `validation/confusion_matrix_counts*.csv`.

# %%
from matplotlib.colors import LinearSegmentedColormap
cmap = LinearSegmentedColormap.from_list("crick_seq", ["#FFFFFF", "#3264B9"])
def cm_plot(p, name, title):
    cm = pd.DataFrame(confusion_matrix(truth, p, labels=types), index=types, columns=types)
    cm.to_csv(VAL_DIR / f"confusion_matrix_counts_{name}.csv")
    rn = cm.div(cm.sum(1).replace(0, np.nan), axis=0).fillna(0); rn.to_csv(VAL_DIR / f"confusion_matrix_rownorm_{name}.csv")
    fig, ax = plt.subplots(figsize=(13, 11))
    sns.heatmap(rn, cmap=cmap, vmin=0, vmax=1, square=True, linewidths=0.2, linecolor="#EBEBEB", ax=ax, cbar_kws=dict(shrink=0.5, label="fraction of true type"))
    ax.set_xlabel("predicted"); ax.set_ylabel("true"); ax.set_title(title, loc="left")
    plt.setp(ax.get_xticklabels(), rotation=90, fontsize=7); plt.setp(ax.get_yticklabels(), fontsize=7)
    for lab in ax.get_xticklabels() + ax.get_yticklabels():
        lab.set_color("#333333")
    fig.savefig(VAL_DIR / f"confusion_matrix_{name}.png", dpi=200, bbox_inches="tight")
    return fig
fig = cm_plot(res["per_cell"], "per_cell", "Confusion matrix, held-out cells (per-cell prediction)")
fig_show(fig, "confusion_per_cell", "Row-normalised confusion matrix of the held-out 20 % (per-cell predictions); the diagonal is the recall of each type.")
fig = cm_plot(res["majority_voting"], "majority_voting", "Confusion matrix, held-out cells (majority voting)")
fig_show(fig, "confusion_majority_voting", "Row-normalised confusion matrix of the held-out 20 % after majority voting.")
off = pd.DataFrame(confusion_matrix(truth, res["per_cell"], labels=types), index=types, columns=types).stack().rename("n").reset_index()
off.columns = ["true", "predicted", "n"]; off = off[(off.true != off.predicted) & (off.n > 0)].sort_values("n", ascending=False).head(15)
table_show(off, "top_confusions", "The 15 most frequent confusions (true type to wrongly predicted type) among the held-out cells (per-cell prediction).")

# %% [markdown]
# ## Final model on all 50,000 cells
# Same parameters, trained on every cell of the geosketch; this is the model used for project 632.

# %%
t0 = datetime.datetime.now()
model = celltypist.train(adata, labels=LABEL, **TRAIN_KW)
print("final model trained in", datetime.datetime.now() - t0, "| genes in model:", len(model.features), "| types:", len(model.cell_types))
model.description = dict(date=str(datetime.date.today()), source=f"IPF578_geosketch.h5ad (md5 {SRC_MD5})", label=LABEL,
                         details="CellTypist model trained on all 50,000 cells of the project 578 geosketch, 38 harmonised types; log1p CP10k, all genes, feature_selection, balance_cell_type",
                         celltypist_version=celltypist.__version__, n_cells=int(adata.n_obs))
PKL = MODELS / "IPF578_geosketch_clusterName.pkl"
model.write(str(PKL)); shutil.copy2(PKL, DATA_MODELS / PKL.name)
size_mb = PKL.stat().st_size / 1e6
print(f"model written: {PKL} | {size_mb:.1f} MB | git limit 50 MB ok = {size_mb < 50}")
m2 = models.Model.load(str(PKL)); print("reload ok:", len(m2.cell_types), "types,", len(m2.features), "genes")
assert set(m2.cell_types) == set(colors.index)

# %%
# resubstitution sanity check only (model has seen these cells; NOT a performance estimate)
chk = celltypist.annotate(adata[te].copy(), model=m2, majority_voting=False).predicted_labels["predicted_labels"].values
print("final model vs labels on the 20 % cells it was trained on:", round(accuracy_score(truth, chk), 4))
feat = pd.DataFrame({"gene": m2.features}); feat.to_csv(MODELS / "IPF578_geosketch_clusterName_features.csv", index=False)
print("model genes:", len(feat))

# %% [markdown]
# ## Provenance record (`analysis/models/README.md`)

# %%
w = summary.set_index("prediction"); worst = both.head(8)
readme = f"""# CellTypist model IPF578_geosketch_clusterName

Reference classifier for project 632 (snRNA-seq IPF, GSE286182), self-contained in this repo (nothing is looked up in project 578 at run time).
Built by `notebook_sources/00_celltypist_model/00_celltypist_model_IPF578.py` (notebook `00_celltypist_model/00_celltypist_model_IPF578.ipynb`).

| item | value |
|---|---|
| model | `IPF578_geosketch_clusterName.pkl` ({size_mb:.1f} MB) |
| colour table | `IPF578_clusterName_colors.csv` (clusterName -> clusterColor, {len(col_df)} types, copied from the 578 object) |
| genes in model (after feature selection) | {len(m2.features)} (`IPF578_geosketch_clusterName_features.csv`) |
| source object | `{SRC_H5AD}` |
| source md5 | `{SRC_MD5}` (from `IPF578_geosketch.h5ad.md5`) |
| source cells x genes | {adata.n_obs:,} x {adata.n_vars:,}; labels `clusterName` ({adata.obs[LABEL].nunique()} types) |
| date | {datetime.date.today()} |
| celltypist / scanpy / scikit-learn | {celltypist.__version__} / {sc.__version__} / {sklearn.__version__} |
| normalisation | `layers["counts"]` -> normalize_total(1e4) -> log1p, all genes |
| training | `celltypist.train(feature_selection=True, balance_cell_type=True, check_expression=True, n_jobs={N_JOBS})`, other arguments default |
| validation | stratified {int((1-TEST_SIZE)*100)}/{int(TEST_SIZE*100)} split by clusterName, seed {SEED}; train {len(tr):,} / test {len(te):,} cells |

## Held-out performance (sc to sc, 20 % cells)

| prediction | accuracy | balanced acc. | macro F1 | median F1 | min F1 |
|---|---|---|---|---|---|
""" + "\n".join(f"| {k} | {r.accuracy:.3f} | {r.balanced_accuracy:.3f} | {r.macro_F1:.3f} | {r.median_F1:.3f} | {r.min_F1:.3f} |" for k, r in w.iterrows()) + f"""

Lowest F1 (majority voting): {", ".join(f"{r.clusterName} ({r.f1_majority_voting:.2f}, n={int(r.support)})" for r in worst.itertuples())}.

The validation is within the single-cell domain and is an upper bound for single nuclei (domain shift sc to sn).
Tables in `validation/`: `heldout_summary.csv`, `heldout_per_type_metrics.csv`, `heldout_predictions.csv`, `confusion_matrix_*` (csv + png), `train_test_split.csv`.

## Use

```python
import celltypist
pred = celltypist.annotate(adata_lognorm_cp10k, model="analysis/models/IPF578_geosketch_clusterName.pkl", majority_voting=True)
```
Input must be log1p(CP10k) with gene symbols as var_names. Colours for `cta_celltypist_IPF578_color` come from `IPF578_clusterName_colors.csv`.
"""
(MODELS / "README.md").write_text(readme)
show("README written: `analysis/models/README.md`\n\n" + summary.to_markdown(index=False))
print(readme[-900:])
