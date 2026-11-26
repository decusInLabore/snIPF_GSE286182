# title: MOFAcell: sample covariates
# %% [markdown]
# # MOFAcell 1: sample covariates
#
# This chapter prepares and inspects the sample covariates before the multicellular factor analysis (MOFAcell;
# Ramirez Flores et al. 2023, *eLife* 12:e93161). The recipe follows the template analysis of project 690, module 12.
#
# 1. **Sample table.** One row per `sampleName` (the MOFA unit; 79 samples). It holds the design (diagnosis, dataset,
#    sex) and clinical and tissue fields from GEO (`SNIPF632.samples.csv`, `meta_*`). It also holds technical summaries:
#    cells after QC in the full object, cells in the geosketch, and median UMIs, genes, % mitochondrial reads and
#    DecontX contamination. A flag marks the three samples whose GEO sex disagrees with the sex inferred from
#    expression.
# 2. **Covariate heatmap** (ComplexHeatmap): samples as columns, split by diagnosis and ordered by dataset.
# 3. **Covariate associations:** how strongly covariates are confounded with each other, in particular with
#    diagnosis and dataset.
#
# Identifiers (GSM, BioSample, SRX), library names and file paths are not shown as covariates.

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Inspect sample-level covariates **before** modelling: factors or DE results can only be read against known design, clinical and technical variables.
# - Look for confounding (e.g. study with sequencing platform or tissue source): these effects cannot be separated statistically.
#
# Further reading: [MOFAcell](https://github.com/saezlab/MOFAcell){target="_blank"} · [Multicellular programmes with LIANA+](https://liana-py.readthedocs.io/en/latest/notebooks/mofacellular.html){target="_blank"}
# :::

# %%
USE_GEOSKETCH = None    # central switch: design objects.use_geosketch / env SNIPF632_USE_GEOSKETCH
design, samples = setup_chapter("11_mofa_covariates.ipynb")
import anndata as ad, matplotlib.pyplot as plt, seaborn as sns
from scipy import stats
use_gs = geosketch_mode(design, USE_GEOSKETCH)
P = design["mofa"]                     # parameters: SNIPF632.design.yaml, section mofa
SK = P["sample"]
MOFA_DIR = V2WORK / "mofa" / ("geosketch" if use_gs else "full"); MOFA_DIR.mkdir(parents=True, exist_ok=True)
full_p, sk_p = object_paths(design, ROOT)
_f = ad.read_h5ad(full_p, backed="r"); fo = _f.obs.copy(); _f.file.close(); del _f
_s = ad.read_h5ad(sk_p, backed="r"); so = _s.obs[[SK]].copy(); _s.file.close(); del _s
NOTE = "geosketch mode" if use_gs else "full-data mode"
print(f"full object {len(fo):,} cells | geosketch {len(so):,} cells | {NOTE}")

# %%
show(rn_tables_init())
s = samples.copy().set_index(SK)
cov = pd.DataFrame(index=s.index)
for c in ["meta_Diagnosis", "meta_Dataset", "meta_Sex_combined", "meta_Sex", "meta_Sex_inferred", "meta_Age", "meta_Tissue",
          "meta_TissueSource", "meta_GEO_Disease", "meta_AuthorDiagnosis", "meta_Site", "meta_Instrument", "meta_Patient", "sampleColor"]:
    if c in s: cov[c] = s[c]
if "sampleColor" not in cov:
    cov["sampleColor"] = fo.groupby(SK, observed=True).sampleColor.first().reindex(cov.index).astype(str)
cov["meta_Age"] = pd.to_numeric(cov.get("meta_Age"), errors="coerce")
cov["sex_mismatch"] = np.where(cov.meta_Sex.notna() & (cov.meta_Sex.astype(str) != cov.meta_Sex_inferred.astype(str)), "yes", "no")
pat_n = cov.meta_Patient.value_counts(); cov["patient_multi_sample"] = np.where(cov.meta_Patient.map(pat_n) > 1, "yes", "no")
fo[SK] = fo[SK].astype(str); g = fo.groupby(SK, observed=True)
cov["cells_postQC"] = g.size(); cov["cells_geosketch"] = so[SK].astype(str).value_counts().reindex(cov.index).fillna(0).astype(int)
cov["median_total_counts"] = g.total_counts.median(); cov["median_genes"] = g.n_genes_by_counts.median()
cov["median_pct_mt"] = g.pct_counts_mt.median(); cov["median_decontX_contamination"] = g.decontX_contamination.median()
cov = cov.reset_index().rename(columns={"index": SK})
cov = cov.sort_values(["meta_Diagnosis", "meta_Dataset", "meta_Sex_combined", SK]).reset_index(drop=True)
cov.to_csv(MOFA_DIR / "sample_covariates.csv", index=False)
show(pd.crosstab(cov.meta_Dataset, [cov.meta_Diagnosis, cov.meta_Sex_combined]).to_markdown())
table_show(cov.drop(columns=["sampleColor"]), "mofa_sample_covariates",
           "Covariates per sample (the MOFA unit): GEO metadata, inferred sex and mismatch flag, and QC summaries from the full object (cells after QC) and the geosketch.")

# %% [markdown]
# ## Covariate heatmap (ComplexHeatmap)

# %%
COV_CSV, FIG_STEM = str(MOFA_DIR / "sample_covariates.csv"), report_fig_path("mofa_covariate_heatmap", "")[:-1]

# %%
%%R -i COV_CSV -i FIG_STEM
suppressPackageStartupMessages({library(ComplexHeatmap); library(circlize); library(RColorBrewer)})
d <- read.csv(COV_CSV, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA", "nan"))
n <- nrow(d); crick <- c(blue = "#4066AA", red = "#E3001A", mauve = "#BB90BD", green = "#7AB51D", grey = "#707173", black = "#000000")
named <- function(v, cols) setNames(cols[seq_along(v)], v); lv <- function(x) sort(unique(x[!is.na(x)]))
ramp <- function(x, col) { r <- range(x, na.rm = TRUE); if (diff(r) == 0) r <- r + c(-1, 1); colorRamp2(r, c("#FFFFFF", col)) }
cat_cols <- list(
  meta_Diagnosis = c(Control = "#3264B9", IPF = "#C669FF"),
  meta_Dataset = named(lv(d$meta_Dataset), unname(crick[c("green", "mauve", "grey")])),
  meta_Sex_combined = c(M = "#2B5C8F", F = "#F28E2B"),
  sex_mismatch = c(yes = crick[["red"]], no = "#D9D9D9"),
  patient_multi_sample = c(yes = crick[["black"]], no = "#D9D9D9"),
  meta_Tissue = named(lv(d$meta_Tissue), brewer.pal(8, "Set2")),
  meta_TissueSource = named(lv(d$meta_TissueSource), brewer.pal(8, "Dark2")),
  meta_GEO_Disease = named(lv(d$meta_GEO_Disease), brewer.pal(8, "Set3")),
  meta_Site = named(lv(d$meta_Site), brewer.pal(8, "Pastel1")),
  meta_Instrument = named(lv(d$meta_Instrument), brewer.pal(8, "Accent")))
num_cols <- list(meta_Age = ramp(d$meta_Age, crick[["blue"]]), cells_postQC = ramp(d$cells_postQC, crick[["green"]]),
                 cells_geosketch = ramp(d$cells_geosketch, crick[["green"]]), median_total_counts = ramp(d$median_total_counts, crick[["mauve"]]),
                 median_genes = ramp(d$median_genes, crick[["mauve"]]), median_pct_mt = ramp(d$median_pct_mt, crick[["grey"]]),
                 median_decontX_contamination = ramp(d$median_decontX_contamination, crick[["grey"]]))
groups <- list(design = c("meta_Diagnosis", "meta_Dataset", "meta_Sex_combined", "sex_mismatch", "patient_multi_sample"),
               clinical = c("meta_Age", "meta_GEO_Disease", "meta_Tissue", "meta_TissueSource", "meta_Site"),
               technical = c("meta_Instrument", "cells_postQC", "cells_geosketch", "median_total_counts", "median_genes",
                             "median_pct_mt", "median_decontX_contamination"))
vars <- unlist(groups); allc <- c(cat_cols, num_cols)
gaps <- rep(0.6, length(vars)); gaps[cumsum(lengths(groups))[-length(groups)]] <- 3
args <- lapply(vars, function(v) d[[v]]); names(args) <- vars
ha <- do.call(HeatmapAnnotation, c(args, list(col = allc[vars], na_col = "#FFFFFF", border = TRUE, gap = unit(gaps, "mm"),
      annotation_name_side = "left", annotation_name_gp = gpar(fontsize = 9), simple_anno_size = unit(4, "mm"),
      annotation_legend_param = list(title_gp = gpar(fontsize = 9, fontface = "bold"), labels_gp = gpar(fontsize = 8)))))
m <- matrix(nrow = 0, ncol = n, dimnames = list(NULL, d$sampleName))
hm <- Heatmap(m, top_annotation = ha, column_split = factor(d$meta_Diagnosis, levels = c("Control", "IPF")), cluster_columns = FALSE,
              show_column_names = TRUE, column_names_gp = gpar(fontsize = 6, col = d$sampleColor), column_gap = unit(3, "mm"),
              column_title_gp = gpar(fontsize = 11, fontface = "bold", col = c("#3264B9", "#C669FF")))
w <- 10 + 0.11 * n; h <- 9
for (dev in c("pdf", "png")) {
  if (dev == "pdf") pdf(paste0(FIG_STEM, ".pdf"), width = w, height = h) else png(paste0(FIG_STEM, ".png"), width = w, height = h, units = "in", res = 150)
  draw(hm, merge_legends = TRUE, legend_grouping = "original", padding = unit(c(2, 30, 2, 25), "mm")); invisible(dev.off())
}
cat("covariate heatmap:", n, "samples,", length(vars), "covariates\n")

# %%
show(rn_figure("mofa_covariate_heatmap", "Covariates of all samples, split by diagnosis and ordered by dataset and sex: design, clinical/tissue (GEO) and technical blocks. White = missing value (age and GEO sex are missing for one dataset). Sample names in their sample colour."))

# %% [markdown]
# ## Associations between covariates
#
# Pairwise association strength on a common 0-1 scale: Cramér's V (categorical-categorical), the correlation ratio
# η (categorical-numeric) and |Spearman ρ| (numeric-numeric). Values near 1 between a technical covariate and
# diagnosis or dataset show confounding that no model can separate.

# %%
CATS = [c for c in ["meta_Diagnosis", "meta_Dataset", "meta_Sex_combined", "sex_mismatch", "meta_Tissue", "meta_TissueSource", "meta_Site", "meta_Instrument"] if c in cov]
NUMS = [c for c in ["meta_Age", "cells_postQC", "median_total_counts", "median_genes", "median_pct_mt", "median_decontX_contamination"] if c in cov]
def cramers_v(a, b):
    t = pd.crosstab(a, b)
    if min(t.shape) < 2: return np.nan
    chi2 = stats.chi2_contingency(t, correction=False)[0]; n = t.values.sum()
    return np.sqrt(chi2 / (n * (min(t.shape) - 1)))
def eta(cat, num):
    d = pd.DataFrame({"c": cat, "x": num}).dropna()
    if d.c.nunique() < 2: return np.nan
    m = d.x.mean(); ssb = sum(len(g) * (g.x.mean() - m) ** 2 for _, g in d.groupby("c")); sst = ((d.x - m) ** 2).sum()
    return np.sqrt(ssb / sst) if sst > 0 else np.nan
V = CATS + NUMS; A = pd.DataFrame(np.nan, index=V, columns=V)
for i in V:
    for j in V:
        a, b = cov[i], cov[j]; ok = a.notna() & b.notna()
        if ok.sum() < 5: continue
        if i in CATS and j in CATS: A.loc[i, j] = cramers_v(a[ok].astype(str), b[ok].astype(str))
        elif i in CATS: A.loc[i, j] = eta(a[ok].astype(str), b[ok].astype(float))
        elif j in CATS: A.loc[i, j] = eta(b[ok].astype(str), a[ok].astype(float))
        else: A.loc[i, j] = abs(stats.spearmanr(a[ok], b[ok])[0])
fig, ax = plt.subplots(figsize=(9, 7.5))
sns.heatmap(A.astype(float), vmin=0, vmax=1, cmap="magma_r", annot=True, fmt=".2f", annot_kws=dict(size=6), square=True,
            cbar_kws=dict(label="association (0-1)", shrink=0.6), ax=ax)
ax.set_title("Association between sample covariates", loc="left")
fig_show(fig, "mofa_covariate_association", "Pairwise association of sample covariates: Cramér's V (categorical pairs), correlation ratio η (categorical vs numeric) and |Spearman ρ| (numeric pairs); grey = not computable (missing values).", dpi=120)
A.round(3).reset_index(names="covariate").to_csv(MOFA_DIR / "covariate_association.csv", index=False)
