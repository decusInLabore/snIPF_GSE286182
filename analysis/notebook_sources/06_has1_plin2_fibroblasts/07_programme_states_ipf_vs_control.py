# title: Programme states: IPF vs Control and state vs other fibroblasts
# %% [markdown]
# # HAS1prog-high and PLIN2prog-high programme states: IPF vs Control, state vs other fibroblasts, pathways and links
#
# The two levels of `cta_celltypes_including_HAS1_and_PLIN2_Fibs` are **programme states** (top decile within fibroblasts of reference-programme null-z scores), not the
# published HAS1-high / PLIN2+ cell types. Here they are characterised by **patient-level pseudobulk DGE** (raw UMI counts, layer `counts`, as in book 03), summed per
# `Subject.ID` x state; pseudobulks need >= 10 nuclei.
#
# | contrast | pseudobulks | design | test |
# |---|---|---|---|
# | `HAS1prog_IPF_vs_Control` / `PLIN2prog_IPF_vs_Control` | state, one per subject | `~ group` | IPF - Control |
# | `otherFib_IPF_vs_Control` | remaining fibroblasts (reference for the state-specific effects) | `~ group` | IPF - Control |
# | `HAS1prog_vs_otherFib` / `PLIN2prog_vs_otherFib` | state and the subject's other fibroblasts | `~ Subject + state` (paired) | state - other |
# | `HAS1prog_vs_PLIN2prog` | the two states | `~ Subject + state` (paired) | HAS1prog - PLIN2prog |
#
# **Method: edgeR quasi-likelihood** (TMM, `filterByExpr(min.count = 5, min.total.count = 10)`, `glmQLFit(robust = TRUE)`, `glmQLFTest`). glmGamPoi (used in book 03 on Slurm) is not installed in the
# sandbox R; edgeR QL is the equivalent NB-GLM quasi-likelihood F test. `DGE_Status`: padj < 0.05 and |log2FC| > 0.5. **Sensitivity**: the same contrasts on decontX (ambient-corrected) counts summed per pseudobulk. Every contrast is shown as volcano and MA plot.
# Pathways: ORA (hypergeometric, Hallmark / C2:CP / GO-BP, as book 03) and fgsea (genes ranked by sign(logFC) x sqrt(F)); decoupler ULM with PROGENy (top 500) and
# CollecTRI on the same statistic. Links: book 03 fibroblast contrasts, book 02 grade-trending genes, book 05 MetaFlux stromal lipid fluxes.
#
# ::: {.callout-important title="Key framing (geosketch pilot)"}
# Discrete **HAS1-high / PLIN2+ fibroblasts** (Habermann et al. 2020) are **not resolvable** in these single-nucleus data: HAS1 is detected in 0.05 % of
# fibroblast nuclei, PLIN2 is partly ambient, no nucleus passes all three evidence lines (0 consensus nuclei) and the reference HAS1-high population comes from
# one donor. The annotation `cta_celltypes_including_HAS1_and_PLIN2_Fibs` carries the top-decile reference-**programme** states `HAS1prog_high_Fibroblast` and
# `PLIN2prog_high_Fibroblast` (analyst decision 2026-11-25), not the published cell types.
# :::

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Use pseudobulks per patient for condition contrasts; for a within-patient comparison (state vs other fibroblasts) block on the patient (paired design).
# - Infer pathway and TF activities from the DE statistic with footprint gene sets (PROGENy, CollecTRI) rather than from the expression of the pathway members.
#
# Further reading: [Differential gene expression](https://www.sc-best-practices.org/conditions/differential_gene_expression.html){target="_blank"} · [Gene-set enrichment and pathway activity](https://www.sc-best-practices.org/conditions/gsea_pathway.html){target="_blank"}
# :::
# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("07_programme_states_ipf_vs_control.ipynb")
import time, warnings, scipy.io, scipy.sparse as sp
import anndata as ad, matplotlib.pyplot as plt, seaborn as sns, decoupler as dc
from scipy import stats
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests
from plotnine import (ggplot, aes, geom_point, geom_boxplot, geom_violin, geom_hline, geom_vline, geom_abline, facet_wrap, facet_grid, scale_fill_manual,
                      scale_color_manual, labs, theme, element_text, position_jitter, position_dodge, geom_text, coord_flip)
warnings.filterwarnings("ignore")
T0 = time.time()
use_gs = geosketch_mode(design, USE_GEOSKETCH)
MOD = WORK / "06_has1_plin2_fibroblasts"; BASE = MOD / ("geosketch" if use_gs else "full"); OUT = BASE / "characterisation"; IDN = BASE / "identification"
PB = OUT / "pb"; PB.mkdir(parents=True, exist_ok=True)
COL = "cta_celltypes_including_HAS1_and_PLIN2_Fibs"
FIB = ["Fibroblast_Alveolar", "Fibroblast_Adventitial", "Fibroblast_Airway", "Fibroblast_Fibrotic"]
LEV = {"HAS1prog": "HAS1prog_high_Fibroblast", "PLIN2prog": "PLIN2prog_high_Fibroblast"}
MINC, LFC, PADJ = 10, 0.5, 0.05
OBJ = object_paths(design, ROOT)[1 if use_gs else 0]
A = ad.read_h5ad(OBJ, backed="r"); NOTE = object_note(A, use_gs)
isf = A.obs.clusterName.isin(FIB).values
F = A[isf].to_memory(); A.file.close(); del A
F.obs["Subject.ID"] = F.obs["Subject.ID"].astype(str)
F.obs["state"] = np.select([F.obs[COL] == LEV["HAS1prog"], F.obs[COL] == LEV["PLIN2prog"]], ["HAS1prog", "PLIN2prog"], "otherFib")
STATE_COL = {"HAS1prog": F.obs.loc[F.obs.state == "HAS1prog", f"{COL}_color"].iloc[0], "PLIN2prog": F.obs.loc[F.obs.state == "PLIN2prog", f"{COL}_color"].iloc[0], "otherFib": NS_GREY}
GROUP_COL = F.obs.drop_duplicates("sample_group").set_index("sample_group").groupColor.astype(str).to_dict()
print(NOTE, "| fibroblast nuclei:", F.n_obs, F.obs.state.value_counts().to_dict(), "| colours:", STATE_COL, GROUP_COL)

# %% [markdown]
# ## Pseudobulks (Subject.ID x state)

# %%
key = F.obs["Subject.ID"] + "|" + F.obs.state
M = pd.get_dummies(key).astype(float); Xc = F.layers["counts"].tocsr()
PBX = sp.csr_matrix(M.values.T) @ Xc                                        # pseudobulks x genes
cd = pd.DataFrame({"pb_id": M.columns}); cd[["Subject_ID", "state"]] = cd.pb_id.str.split("|", expand=True)
cd["n_cells"] = M.sum(0).values.astype(int)
sg = F.obs.drop_duplicates("Subject.ID").set_index("Subject.ID").sample_group.astype(str)
cd["group"] = cd.Subject_ID.map(sg).values
cd["disease_axis_mean"] = F.obs.groupby(key, observed=True).disease_axis.mean().reindex(cd.pb_id).values
scipy.io.mmwrite(str(PB / "counts.mtx"), sp.csc_matrix(PBX.T.astype(np.int64)))      # genes x pseudobulks
PBD = sp.csr_matrix(M.values.T) @ F.layers["decontX_counts"].tocsr()                 # sensitivity: ambient-corrected counts (rounded after summing)
scipy.io.mmwrite(str(PB / "counts_decontX.mtx"), sp.csc_matrix(np.rint(PBD.toarray()).T.astype(np.int64)))
(PB / "genes.txt").write_text("\n".join(F.var_names) + "\n"); cd.to_csv(PB / "coldata.csv", index=False)
tab = cd.pivot_table(index=["group", "Subject_ID"], columns="state", values="n_cells", fill_value=0)
print(tab.to_string()); print("pseudobulks with >=", MINC, "nuclei:", cd[cd.n_cells >= MINC].groupby(["state", "group"]).size().to_dict())
show(rn_tables_init())
table_show(tab.reset_index(), "pb_nuclei_per_subject_state", f"Fibroblast nuclei per subject and programme state ({NOTE}); pseudobulks with < {MINC} nuclei are excluded from the DGE.")

# %%
CONTRASTS = pd.DataFrame([
    dict(contrast="HAS1prog_IPF_vs_Control", states="HAS1prog", type="group", num="IPF", den="Control", up="Up in IPF", down="Up in Control"),
    dict(contrast="PLIN2prog_IPF_vs_Control", states="PLIN2prog", type="group", num="IPF", den="Control", up="Up in IPF", down="Up in Control"),
    dict(contrast="otherFib_IPF_vs_Control", states="otherFib", type="group", num="IPF", den="Control", up="Up in IPF", down="Up in Control"),
    dict(contrast="HAS1prog_vs_otherFib", states="HAS1prog,otherFib", type="paired", num="HAS1prog", den="otherFib", up="Up in HAS1prog", down="Up in other fibroblasts"),
    dict(contrast="PLIN2prog_vs_otherFib", states="PLIN2prog,otherFib", type="paired", num="PLIN2prog", den="otherFib", up="Up in PLIN2prog", down="Up in other fibroblasts"),
    dict(contrast="HAS1prog_vs_PLIN2prog", states="HAS1prog,PLIN2prog", type="paired", num="HAS1prog", den="PLIN2prog", up="Up in HAS1prog", down="Up in PLIN2prog")])
CONTRASTS.to_csv(OUT / "dge_contrasts.csv", index=False); PB_str = str(PB); OUT_str = str(OUT)

# %%
%%R -i PB_str -i OUT_str -i MINC
invisible(dyn.load(file.path(R.home("lib"), "libR.so"), local = FALSE))   # embedded R (rpy2): make libR symbols global for compiled dependencies
suppressMessages({library(edgeR); library(Matrix)})
cd <- read.csv(file.path(PB_str, "coldata.csv"), stringsAsFactors = FALSE)
ctr <- read.csv(file.path(OUT_str, "dge_contrasts.csv"), stringsAsFactors = FALSE)
for (layer in c("counts", "decontX")) {
cnt <- as(readMM(file.path(PB_str, ifelse(layer == "counts", "counts.mtx", "counts_decontX.mtx"))), "CsparseMatrix"); rownames(cnt) <- readLines(file.path(PB_str, "genes.txt")); colnames(cnt) <- cd$pb_id
sfx <- ifelse(layer == "counts", "", "_decontX")
info <- list(); res <- list()
for (i in seq_len(nrow(ctr))) {
  r <- ctr[i, ]; st <- strsplit(r$states, ",")[[1]]
  m <- cd[cd$state %in% st & cd$n_cells >= MINC, ]
  if (r$type == "paired") { both <- names(which(table(m$Subject_ID) == 2)); m <- m[m$Subject_ID %in% both, ]
    m$f <- factor(m$state, levels = c(r$den, r$num)); m$S <- factor(m$Subject_ID); X <- model.matrix(~ S + f, data = m); coef <- paste0("f", r$num)
    na <- sum(m$state == r$num); nb <- sum(m$state == r$den); grp <- m$f
  } else { m$f <- factor(m$group, levels = c(r$den, r$num)); X <- model.matrix(~ f, data = m); coef <- paste0("f", r$num)
    na <- sum(m$group == r$num); nb <- sum(m$group == r$den); grp <- m$f }
  inf <- data.frame(contrast = r$contrast, design = ifelse(r$type == "paired", "~ Subject + state", "~ group"), n_pb_num = na, n_pb_den = nb,
                    nuclei_num = sum(m$n_cells[grp == r$num]), nuclei_den = sum(m$n_cells[grp == r$den]), status = "ok", n_genes_tested = NA, df_prior = NA)
  if (na < 3 || nb < 3) { inf$status <- "skipped: < 3 pseudobulks per side"; info[[i]] <- inf; next }
  y <- DGEList(as.matrix(cnt[, m$pb_id, drop = FALSE])); keep <- filterByExpr(y, group = grp, min.count = 5, min.total.count = 10); y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y); y <- estimateDisp(y, X); fit <- glmQLFit(y, X, robust = TRUE); qt <- glmQLFTest(fit, coef = coef)
  tt <- topTags(qt, n = Inf, sort.by = "none")$table
  eff <- y$samples$lib.size * y$samples$norm.factors; nf <- t(t(y$counts) / eff) * mean(eff)
  res[[i]] <- data.frame(gene = rownames(tt), logFC = tt$logFC, logCPM = tt$logCPM, baseMean = rowMeans(nf), F = tt$F, pval = tt$PValue, padj = tt$FDR, contrast = r$contrast)
  inf$n_genes_tested <- nrow(tt); inf$df_prior <- median(fit$df.prior); info[[i]] <- inf
}
INFO <- do.call(rbind, info); RES <- do.call(rbind, res)
write.csv(INFO, file.path(OUT_str, paste0("dge_contrast_info", sfx, ".csv")), row.names = FALSE); write.csv(RES, file.path(OUT_str, paste0("dge_results_long_raw", sfx, ".csv")), row.names = FALSE)
if (layer == "counts") {
# log-CPM of all fibroblast pseudobulks (>= MINC nuclei) for heatmaps and sample-level activities
m <- cd[cd$n_cells >= MINC, ]; y <- DGEList(as.matrix(cnt[, m$pb_id])); keep <- filterByExpr(y, group = m$state, min.count = 5, min.total.count = 10); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
write.csv(cpm(y, log = TRUE, prior.count = 2), file.path(OUT_str, "pb_logcpm.csv"))
} }
cat("edgeR", as.character(packageVersion("edgeR")), "limma", as.character(packageVersion("limma")), "\n"); print(INFO)

# %%
INFO = pd.read_csv(OUT / "dge_contrast_info.csv"); R = pd.read_csv(OUT / "dge_results_long_raw.csv")
R["DGE_Status"] = np.where((R.padj < PADJ) & (R.logFC > LFC), "Up", np.where((R.padj < PADJ) & (R.logFC < -LFC), "Down", "n.s."))
R["stat"] = np.sign(R.logFC) * np.sqrt(R.F)
R = R.merge(CONTRASTS[["contrast", "num", "den"]], on="contrast")
R[["gene", "logFC", "logCPM", "baseMean", "F", "stat", "pval", "padj", "DGE_Status", "contrast", "num", "den"]].to_csv(OUT / "dge_results_long.csv", index=False, float_format="%.6g")
ov = R.groupby("contrast").DGE_Status.value_counts().unstack(fill_value=0).reindex(columns=["Up", "Down"], fill_value=0)
ov["padj05_any"] = R[R.padj < PADJ].groupby("contrast").size().reindex(ov.index).fillna(0).astype(int)
INFO = INFO.merge(ov.reset_index(), on="contrast", how="left"); INFO.to_csv(OUT / "dge_contrast_overview.csv", index=False)
print(INFO.to_string(index=False))
table_show(INFO, "dge_overview", f"Pseudobulk DGE contrasts ({NOTE}; edgeR QL, patient-level pseudobulks >= {MINC} nuclei): pseudobulks and nuclei per side, genes tested, prior df, and genes with padj < {PADJ} and |log2FC| > {LFC} (Up / Down) or padj < {PADJ} only.")
RD = pd.read_csv(OUT / "dge_results_long_raw_decontX.csv")
RD["DGE_Status"] = np.where((RD.padj < PADJ) & (RD.logFC > LFC), "Up", np.where((RD.padj < PADJ) & (RD.logFC < -LFC), "Down", "n.s."))
RD.to_csv(OUT / "dge_results_long_decontX.csv", index=False, float_format="%.6g")
sens = []
for c_ in CONTRASTS.contrast:
    a_, b_ = R[R.contrast == c_].set_index("gene"), RD[RD.contrast == c_].set_index("gene")
    if a_.empty or b_.empty: continue
    sh = a_.index.intersection(b_.index); sa = set(a_.index[a_.DGE_Status != "n.s."]); sb = set(b_.index[b_.DGE_Status != "n.s."])
    lost = sorted(sa - sb, key=lambda g: a_.loc[g, "pval"])
    sens.append(dict(contrast=c_, genes_counts=len(a_), genes_decontX=len(b_), spearman_logFC=stats.spearmanr(a_.loc[sh, "logFC"], b_.loc[sh, "logFC"])[0],
                     DE_counts=len(sa), DE_decontX=len(sb), DE_both=len(sa & sb), DE_counts_only=",".join(lost[:25])))
SENS = pd.DataFrame(sens); SENS.to_csv(OUT / "dge_sensitivity_decontX.csv", index=False, float_format="%.4g")
print(SENS.drop(columns="DE_counts_only").round(3).to_string(index=False)); print(SENS[["contrast", "DE_counts_only"]].to_string(index=False))
table_show(SENS.round(4), "dge_sensitivity_decontX", f"Sensitivity of the pseudobulk DGE to ambient RNA: the same edgeR QL contrasts on decontX-corrected counts. Spearman of log2FC over shared genes, DE genes (padj < {PADJ}, |log2FC| > {LFC}) per count layer and in both; `DE_counts_only` lists DE genes (raw counts) that are not DE after decontX (candidate ambient signals). {NOTE}.")
for c_, d_ in R.groupby("contrast"):
    t_ = d_[d_.DGE_Status != "n.s."].sort_values("pval")
    print(f"{c_}: up {list(t_[t_.logFC > 0].gene[:15])} | down {list(t_[t_.logFC < 0].gene[:15])}")

# %% [markdown]
# ## Volcano and MA plots (every contrast)

# %%
items = []
for _, c in CONTRASTS.iterrows():
    d_ = R[R.contrast == c.contrast]
    if d_.empty: continue
    inf = INFO.set_index("contrast").loc[c.contrast]
    sub = f"edgeR QL, {inf.n_pb_num} vs {inf.n_pb_den} pseudobulks; padj < {PADJ} and |log2FC| > {LFC}; {NOTE}"
    v, m = volcano_ma(d_, gene="gene", lfc="logFC", padj="padj", basemean="baseMean", lfc_cut=LFC, p_cut=PADJ, up_label=c.up, down_label=c.down, n_labels=12,
                      title=c.contrast, subtitle=sub, xlab=f"log2 fold change ({c.num} / {c.den})")
    for kind, p_ in [("volcano", v), ("MA", m)]:
        base = f"dge_{c.contrast}_{kind}"; gg_save(p_ + theme(figure_size=(7.5, 6)), base, width=7.5, height=6, dpi=200)
        items.append(dict(label=f"{c.contrast} - {kind}", base=base, text=f"{kind} plot, {c.contrast} ({c.up.lower()} = red, {c.down.lower()} = blue; grey = n.s.). {sub}. Up {int(inf.Up)}, down {int(inf.Down)} genes."))
show(rn_dropdown_figures("dge_volcano_ma", items, prompt="Select contrast and plot:"))

# %% [markdown]
# ## Heatmap of the top state markers across pseudobulks

# %%
LC = pd.read_csv(OUT / "pb_logcpm.csv", index_col=0)
topg = []
for c_ in ["HAS1prog_vs_otherFib", "PLIN2prog_vs_otherFib"]:
    d_ = R[(R.contrast == c_) & (R.DGE_Status == "Up")].sort_values("pval"); topg += list(d_.gene[:25])
topg = [g for g in dict.fromkeys(topg) if g in LC.index]
cdm = cd.set_index("pb_id").loc[LC.columns]
order = cdm.sort_values(["state", "group", "Subject_ID"]).index
col_colors = pd.DataFrame({"state": cdm.loc[order, "state"].map(STATE_COL), "group": cdm.loc[order, "group"].map(GROUP_COL)}, index=order)
if len(topg) >= 4:
    g_ = clustermap_samples(LC.loc[topg, order], col_colors=col_colors, col_cluster=False, row_cluster=True, figsize=(14, 0.22 * len(topg) + 3), xticklabels=False, yticklabels=True)
    g_.ax_heatmap.set_xlabel("pseudobulks (Subject.ID x state), ordered by state, group"); g_.ax_heatmap.tick_params(axis="y", labelsize=7)
    g_.fig.suptitle(f"Top programme-state marker genes (paired pseudobulk DGE), row z of log-CPM\n{NOTE}", x=0.02, ha="left", fontsize=11)
    fig_show(g_.fig, "heatmap_state_markers_pb", f"Row z-scores of log-CPM (edgeR TMM) for the top {len(topg)} genes up in HAS1prog or PLIN2prog vs the subject's other fibroblasts (padj < {PADJ}, |log2FC| > {LFC}, top 25 by p each), across all fibroblast pseudobulks (>= {MINC} nuclei). Column bars: state (HAS1prog {STATE_COL['HAS1prog']}, PLIN2prog {STATE_COL['PLIN2prog']}, other fibroblasts grey) and group. {NOTE}.", dpi=200)

# %% [markdown]
# ## Over-representation (ORA) and fgsea
# Collections as in book 03 (`workdir/analysis/genesets`): Hallmark (H), C2:CP subset, GO-BP. ORA: hypergeometric against the genes tested in the contrast, gene sets with
# 10-500 genes in the universe, BH per contrast x direction x collection. fgsea (multilevel, 15-500 genes) on sign(logFC) x sqrt(F).

# %%
COLS = pd.read_csv(V2WORK / "genesets" / "collections.csv")
COLS = COLS[COLS.label.isin(["Hallmark Signatures", "Pathways", "GO-BP"])]
def read_gmt(p): return {l.split("\t")[0]: set(l.rstrip("\n").split("\t")[2:]) for l in open(p)}
GMT = {r.label: read_gmt(r.file) for r in COLS.itertuples()}
print({k: len(v) for k, v in GMT.items()})
out = []
for c_, d_ in R.groupby("contrast"):
    uni = set(d_.gene)
    for direction in ("Up", "Down"):
        hits = set(d_.gene[d_.DGE_Status == direction])
        if len(hits) < 5: continue
        for coll, sets in GMT.items():
            rows = []
            for n_, gs in sets.items():
                g = gs & uni
                if not (10 <= len(g) <= 500): continue
                k = len(g & hits)
                if k == 0: continue
                rows.append(dict(contrast=c_, direction=direction, collection=coll, gene_set=n_, set_size=len(g), overlap=k, n_de=len(hits),
                                 fold_enrichment=(k / len(hits)) / (len(g) / len(uni)), pval=hypergeom.sf(k - 1, len(uni), len(g), len(hits)), genes=",".join(sorted(g & hits))))
            if rows:
                r_ = pd.DataFrame(rows); r_["padj"] = multipletests(r_.pval, method="fdr_bh")[1]; out.append(r_)
ORA = pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=["contrast", "direction", "collection", "gene_set", "padj"])
ORA.to_csv(OUT / "ora_results.csv", index=False, float_format="%.5g")
ORAs = ORA[ORA.padj < 0.05].sort_values(["contrast", "direction", "padj"])
print(f"ORA: {len(ORAs)} significant sets"); print(ORAs.groupby(["contrast", "direction"]).head(5)[["contrast", "direction", "gene_set", "overlap", "padj"]].to_string(index=False))
table_show(ORAs.round(5), "ora_significant", f"Over-represented gene sets (padj < 0.05) per contrast and direction (hypergeometric, BH per contrast x direction x collection; DE genes padj < {PADJ}, |log2FC| > {LFC}; {NOTE}).")
RANK_CSV = str(OUT / "dge_results_long.csv"); GMT_FILES = ",".join(COLS.file); GMT_LABELS = ",".join(COLS.label)

# %%
%%R -i RANK_CSV -i OUT_str -i GMT_FILES -i GMT_LABELS
invisible(dyn.load(file.path(R.home("lib"), "libR.so"), local = FALSE))   # embedded R (rpy2): make libR symbols global for compiled dependencies
suppressMessages({library(fgsea); library(BiocParallel)})
d <- read.csv(RANK_CSV, stringsAsFactors = FALSE); files <- strsplit(GMT_FILES, ",")[[1]]; labs <- strsplit(GMT_LABELS, ",")[[1]]
set.seed(632); out <- list()
for (k in seq_along(files)) { pw <- gmtPathways(files[k])
  for (c in unique(d$contrast)) { x <- d[d$contrast == c, ]; r <- setNames(x$stat, x$gene); r <- sort(r[is.finite(r)])
    f <- fgsea(pathways = pw, stats = r, minSize = 15, maxSize = 500, BPPARAM = SerialParam()); f$contrast <- c; f$collection <- labs[k]
    f$leadingEdge <- vapply(f$leadingEdge, function(z) paste(head(z, 30), collapse = ","), ""); out[[length(out) + 1]] <- as.data.frame(f) } }
FG <- do.call(rbind, out); write.csv(FG, file.path(OUT_str, "fgsea_results.csv"), row.names = FALSE)
cat("fgsea", as.character(packageVersion("fgsea")), "| rows", nrow(FG), "| padj < 0.05:", sum(FG$padj < 0.05, na.rm = TRUE), "\n")

# %%
FG = pd.read_csv(OUT / "fgsea_results.csv")
hm = FG[FG.collection == "Hallmark Signatures"].copy(); hm["pathway"] = hm.pathway.str.replace("HALLMARK_", "")
H = hm.pivot_table(index="pathway", columns="contrast", values="NES").reindex(columns=CONTRASTS.contrast)
Qh = hm.pivot_table(index="pathway", columns="contrast", values="padj").reindex(columns=CONTRASTS.contrast)
keep_ = Qh.index[(Qh < 0.05).any(axis=1)]
Hs, Qs = H.loc[keep_], Qh.loc[keep_]
from matplotlib.colors import LinearSegmentedColormap
cm = LinearSegmentedColormap.from_list("crick_div", HEATMAP_DIVERGING)
if len(Hs):
    g_ = sns.clustermap(Hs.fillna(0), cmap=cm, center=0, vmin=-3, vmax=3, col_cluster=False, row_cluster=len(Hs) > 2, figsize=(10, 0.3 * len(Hs) + 3),
                        annot=Qs.map(lambda q: "**" if q < 0.01 else "*" if q < 0.05 else ""), fmt="", cbar_kws=dict(label="NES"), linewidths=0)
    g_.ax_heatmap.set_xlabel(""); g_.ax_heatmap.set_ylabel(""); plt.setp(g_.ax_heatmap.get_xticklabels(), rotation=40, ha="right", fontsize=8)
    g_.fig.suptitle(f"fgsea, MSigDB Hallmark: NES per contrast (* padj < 0.05, ** < 0.01)\n{NOTE}", x=0.02, ha="left", fontsize=11)
    fig_show(g_.fig, "fgsea_hallmark_heatmap", f"fgsea normalised enrichment scores of the Hallmark gene sets with padj < 0.05 in at least one contrast (genes ranked by sign(logFC) x sqrt(QL F); positive = enriched in the numerator: IPF, or the state). {NOTE}.", dpi=200)
FGs = FG[FG.padj < 0.05].sort_values(["contrast", "padj"])
table_show(FGs.round(5), "fgsea_significant", f"fgsea results with padj < 0.05 (Hallmark, C2:CP subset, GO-BP; 15-500 genes; {NOTE}).")

# %% [markdown]
# ## Pathway (PROGENy) and transcription-factor (CollecTRI) activities
# decoupler ULM on the per-contrast statistic (sign(logFC) x sqrt(F)); networks cached in `identification/net_*.csv`. Activities per pseudobulk (ULM on gene-centred
# log-CPM) are shown for the pathways and TFs named in the literature expectations.

# %%
NETP = pd.read_csv(IDN / "net_progeny_human_top500.csv"); NETC = pd.read_csv(IDN / "net_collectri_human.csv")[["source", "target", "weight"]]
NETP = NETP[["source", "target", "weight"]]
CTR_ORDER = [c for c in CONTRASTS.contrast if c in set(R.contrast)]
STL = {c: R[R.contrast == c].set_index("gene")[["stat"]].T.rename(index={"stat": c}) for c in CTR_ORDER}   # one row per contrast, its own tested genes
def ulm(df, net):
    r_ = dc.mt.ulm(data=df, net=net, tmin=5)
    es, pv = (r_[0], r_[1]) if isinstance(r_, tuple) else (r_.obsm["score_ulm"], r_.obsm["padj_ulm"])
    return es, pv
ACT = []
for nm, net in [("PROGENy", NETP), ("CollecTRI", NETC)]:
    es, pv = [pd.concat(x) for x in zip(*[ulm(STL[c], net) for c in CTR_ORDER])]
    t_ = es.stack().rename("score").to_frame().join(pv.stack().rename("p")).reset_index(); t_.columns = ["contrast", "source", "score", "p"]; t_["network"] = nm
    t_["padj"] = t_.groupby("contrast").p.transform(lambda p: multipletests(p, method="fdr_bh")[1]); ACT.append(t_)
ACT = pd.concat(ACT, ignore_index=True); ACT.to_csv(OUT / "decoupler_contrast_activities.csv", index=False, float_format="%.5g")
PATHS = ["TGFb", "NFkB", "TNFa", "JAK-STAT", "Hypoxia"]
TFS = ["TWIST1", "PPARG", "NFKB1", "RELA", "JUN", "FOS", "JUNB", "FOSL2", "SMAD3", "STAT6", "STAT3", "CEBPB", "SREBF1", "SREBF2", "NR1H3"]
TFS = [t for t in TFS if t in set(NETC.source)]
sel = ACT[((ACT.network == "PROGENy")) | ((ACT.network == "CollecTRI") & ACT.source.isin(TFS))].copy()
sel["padj_panel"] = sel.groupby(["contrast", "network"]).p.transform(lambda p: multipletests(p, method="fdr_bh")[1])   # BH over the pre-specified panel (14 pathways / selected TFs)
ACT = ACT.merge(sel[["contrast", "network", "source", "padj_panel"]], on=["contrast", "network", "source"], how="left"); ACT.to_csv(OUT / "decoupler_contrast_activities.csv", index=False, float_format="%.5g")
print(sel[sel.source.isin(PATHS + TFS)].pivot_table(index="source", columns="contrast", values="score").round(2).to_string())
fig, axs = plt.subplots(1, 2, figsize=(15, 7.5), gridspec_kw=dict(width_ratios=[1, 1.1]))
for ax, (nm, rows_) in zip(axs, [("PROGENy", sorted(set(NETP.source))), ("CollecTRI", TFS)]):
    s_ = sel[sel.network == nm]; Hm = s_.pivot_table(index="source", columns="contrast", values="score").reindex(index=rows_, columns=CTR_ORDER)
    Qm = s_.pivot_table(index="source", columns="contrast", values="padj_panel").reindex(index=rows_, columns=CTR_ORDER)
    lim = np.nanmax(np.abs(Hm.values)); sns.heatmap(Hm, cmap=cm, center=0, vmin=-lim, vmax=lim, annot=Qm.map(lambda q: "**" if q < 0.01 else "*" if q < 0.05 else ""), fmt="", ax=ax, cbar_kws=dict(label="ULM score", shrink=0.6))
    ax.set_title(f"{nm} activity per contrast (* panel padj < 0.05, ** < 0.01)", loc="left", fontsize=11); ax.set_xlabel(""); ax.set_ylabel(""); plt.setp(ax.get_xticklabels(), rotation=40, ha="right", fontsize=8)
fig.tight_layout()
fig_show(fig, "decoupler_progeny_collectri_contrasts", f"decoupler ULM activities from the per-contrast DE statistic: all 14 PROGENy pathways (left) and the TFs named in the literature expectations (right; STAT6 as IL-4/IL-13 read-out, SREBF1/2 and NR1H3 for lipid metabolism). Positive = higher activity in the numerator (IPF, or the state). Marks: BH over the pre-specified panel per contrast (all 14 PROGENy pathways; the shown TFs); the genome-wide CollecTRI BH (all TFs) is in the table. {NOTE}.", dpi=200)
table_show(sel.round(5), "decoupler_contrast_activities", f"PROGENy (all pathways) and CollecTRI (selected TFs) ULM activities per contrast, with p, genome-wide BH padj per contrast and network, and padj_panel (BH over the pre-specified panel) ({NOTE}). The full CollecTRI table is in the workdir.")

# %%
LCc = LC.sub(LC.mean(1), axis=0).T                                     # pseudobulks x genes, gene-centred
SA = []
for nm, net, keep_s in [("PROGENy", NETP, PATHS), ("CollecTRI", NETC, ["TWIST1", "PPARG", "NFKB1", "RELA", "JUN", "FOS", "SMAD3", "STAT6"])]:
    es, _ = ulm(LCc, net); es = es[[c for c in keep_s if c in es.columns]]
    t_ = es.stack().rename("score").reset_index(); t_.columns = ["pb_id", "source", "score"]; SA.append(t_)
SA = pd.concat(SA).merge(cd, on="pb_id"); SA.to_csv(OUT / "decoupler_pseudobulk_activities.csv", index=False, float_format="%.5g")
SA["state"] = pd.Categorical(SA.state, ["otherFib", "HAS1prog", "PLIN2prog"]); SA["source"] = pd.Categorical(SA.source, [s for s in PATHS + ["TWIST1", "PPARG", "NFKB1", "RELA", "JUN", "FOS", "SMAD3", "STAT6"] if s in set(SA.source)])
p = (ggplot(SA, aes("state", "score", fill="group")) + geom_boxplot(outlier_shape="", alpha=0.35, position=position_dodge(0.8), width=0.7)
     + geom_point(aes(color="group"), position=position_dodge(0.8), size=1.4) + facet_wrap("~source", scales="free_y", ncol=7)
     + scale_fill_manual(values=GROUP_COL) + scale_color_manual(values=GROUP_COL)
     + labs(title="Pathway and TF activity per pseudobulk (Subject.ID x state)", subtitle=f"decoupler ULM on gene-centred log-CPM; {NOTE}", x="", y="ULM score", fill="", color="")
     + theme_crick(9) + theme(axis_text_x=element_text(rotation=30, ha="right"), figure_size=(16, 5.5)))
gg_show(p, "decoupler_pseudobulk_activities", f"PROGENy pathway (TGFb, NFkB, TNFa, JAK-STAT, Hypoxia) and CollecTRI TF activities (TWIST1, PPARG, NFKB1, RELA, JUN, FOS, SMAD3, STAT6) per fibroblast pseudobulk (subject x state, >= {MINC} nuclei), by state and group. Points = subjects. Statistics per contrast are in the previous table. {NOTE}.", width=16, height=5.5)

# %% [markdown]
# ## Position on the disease axis
# `disease_axis` (book 02) is a within-cell-type rank of each nucleus between the control-like (0) and the fibrosis-like (1) end. Per subject, the mean axis of the
# state nuclei is compared with that of the subject's other fibroblasts (Wilcoxon signed-rank over subjects with >= 5 nuclei in both), separately for Control and IPF;
# IPF vs Control within each state by Mann-Whitney over subjects.

# %%
DA = F.obs[["Subject.ID", "sample_group", "state", "disease_axis", "clusterName"]].dropna(subset=["disease_axis"])
SD = DA.groupby(["Subject.ID", "sample_group", "state"], observed=True).agg(mean_axis=("disease_axis", "mean"), n=("disease_axis", "size")).reset_index()
rows = []
for s in LEV:
    for grp in ["Control", "IPF", "all"]:
        w = SD[(SD.n >= 5) & ((SD.sample_group == grp) if grp != "all" else True)].pivot_table(index="Subject.ID", columns="state", values="mean_axis")
        w = w[[s, "otherFib"]].dropna() if s in w else pd.DataFrame()
        if len(w) >= 3:
            rows.append(dict(state=s, subjects=grp, comparison=f"{s} vs other fibroblasts (paired)", n_subjects=len(w), mean_state=w[s].mean(), mean_other=w.otherFib.mean(),
                             mean_diff=(w[s] - w.otherFib).mean(), p=stats.wilcoxon(w[s], w.otherFib).pvalue))
    a_, b_ = SD[(SD.state == s) & (SD.n >= 5) & (SD.sample_group == "IPF")].mean_axis, SD[(SD.state == s) & (SD.n >= 5) & (SD.sample_group == "Control")].mean_axis
    rows.append(dict(state=s, subjects="IPF vs Control", comparison=f"{s}: IPF vs Control (subjects)", n_subjects=len(a_) + len(b_), mean_state=a_.mean(), mean_other=b_.mean(),
                     mean_diff=a_.mean() - b_.mean(), p=stats.mannwhitneyu(a_, b_).pvalue))
DAX = pd.DataFrame(rows); DAX["padj"] = multipletests(DAX.p, method="fdr_bh")[1]; DAX.to_csv(OUT / "disease_axis_position.csv", index=False, float_format="%.5g")
nuc = DA.groupby(["state", "sample_group"], observed=True).disease_axis.describe()[["count", "mean", "50%"]]
print(DAX.round(4).to_string(index=False)); print(nuc.round(3).to_string())
DA["state"] = pd.Categorical(DA.state, ["otherFib", "HAS1prog", "PLIN2prog"]); SD["state"] = pd.Categorical(SD.state, ["otherFib", "HAS1prog", "PLIN2prog"])
p = (ggplot(DA, aes("state", "disease_axis", fill="state")) + geom_violin(alpha=0.5, color="#666666", scale="width")
     + geom_point(SD[SD.n >= 5], aes("state", "mean_axis"), fill="white", color="#333333", size=2, position=position_jitter(width=0.12, height=0, random_state=1))
     + facet_wrap("~sample_group") + scale_fill_manual(values=STATE_COL)
     + labs(title="Position of the programme states on the disease axis", subtitle=f"violins = nuclei; points = subject means (>= 5 nuclei); {NOTE}", x="", y="disease axis (within-cell-type rank)")
     + theme_crick() + theme(legend_position="none", figure_size=(10, 4.8)))
cap = "; ".join(f"{r.comparison} [{r.subjects}]: diff {r.mean_diff:+.3f}, p = {r.p:.2g}" for r in DAX.itertuples())
gg_show(p, "disease_axis_position", f"Disease-axis position of the fibroblast nuclei by programme state and group (violins: nuclei; points: subject means). {cap}. {NOTE}.", width=10, height=4.8)
table_show(DAX.round(5), "disease_axis_position", f"Mean disease-axis position of the programme states vs the subject's other fibroblasts (Wilcoxon signed-rank over subjects) and IPF vs Control within each state (Mann-Whitney over subjects); BH over the table ({NOTE}).")

# %% [markdown]
# ## Link to book 03 (patient-level DGE per cell type) and book 02 (grade-trending genes)

# %%
D03 = pd.read_csv(WORK / "03_dge_analysis" / ("geosketch" if use_gs else "full") / "dge_results_long.csv")
REF03 = {c: f"DGE_{c}_IPF_vs_{c}_Control" for c in ["Fibroblast_Alveolar", "Fibroblast_Adventitial"]}
T02 = pd.read_csv(V2WORK / "trend" / ("geosketch" if use_gs else "full") / "trend_results_annotated.csv", usecols=["gene", "padj", "log2FoldChange", "analysis", "celltype", "trend", "trend_FDR_only"])
T02 = T02[(T02.analysis == "core_SD") & T02.celltype.isin(["Fibroblast_Alveolar", "Fibroblast_Adventitial"])]
link = []
for c_ in CONTRASTS.contrast:
    a_ = R[R.contrast == c_].set_index("gene")
    if a_.empty: continue
    upA, dnA = set(a_.index[a_.DGE_Status == "Up"]), set(a_.index[a_.DGE_Status == "Down"])
    for lab_, b_, lcol, sigcol in [(f"03 {k} IPF vs Control", D03[D03.contrast == v].set_index("gene"), "logFC", None) for k, v in REF03.items()] + \
                                  [(f"02 {k} trend with fibrosis (core_SD)", T02[T02.celltype == k].set_index("gene"), "log2FoldChange", "trend_FDR_only") for k in ["Fibroblast_Alveolar", "Fibroblast_Adventitial"]]:
        b_ = b_[~b_.index.duplicated()]; uni = a_.index.intersection(b_.index)
        if len(uni) < 50: continue
        rho, prho = stats.spearmanr(a_.loc[uni, "logFC"], b_.loc[uni, lcol])
        bup = set(uni[(b_.loc[uni, "padj"] < 0.05) & (b_.loc[uni, lcol] > 0)]); bdn = set(uni[(b_.loc[uni, "padj"] < 0.05) & (b_.loc[uni, lcol] < 0)])
        r_ = dict(contrast=c_, reference=lab_, genes_shared=len(uni), spearman_logFC=rho, p_spearman=prho, ref_up=len(bup), ref_down=len(bdn),
                  state_up=len(upA & set(uni)), state_down=len(dnA & set(uni)))
        for nmA, sA in [("up", upA & set(uni)), ("down", dnA & set(uni))]:
            for nmB, sB in [("up", bup), ("down", bdn)]:
                k = len(sA & sB); r_[f"overlap_state{nmA}_ref{nmB}"] = k
                r_[f"p_state{nmA}_ref{nmB}"] = hypergeom.sf(k - 1, len(uni), len(sB), len(sA)) if len(sA) and len(sB) else np.nan
        r_["genes_stateUp_refUp"] = ",".join(sorted(upA & bup)[:40]); link.append(r_)
LINK = pd.DataFrame(link); LINK.to_csv(OUT / "link_book03_book02.csv", index=False, float_format="%.5g")
print(LINK[["contrast", "reference", "genes_shared", "spearman_logFC", "p_spearman", "state_up", "ref_up", "overlap_stateup_refup", "p_stateup_refup", "overlap_statedown_refdown"]].round(4).to_string(index=False))
table_show(LINK.round(5), "link_book03_book02", f"Agreement of the programme-state contrasts with book 03 (patient-level pseudobulk IPF vs Control in Fibroblast_Alveolar / _Adventitial, glmGamPoi) and book 02 (genes trending with fibrosis, core_SD, positive = up with fibrosis): Spearman of log2FC over shared genes and overlap of significant genes (hypergeometric; padj < 0.05 in the reference). {NOTE}.")

# %%
pl = []
for c_, ref in [("HAS1prog_IPF_vs_Control", "Fibroblast_Alveolar"), ("PLIN2prog_IPF_vs_Control", "Fibroblast_Alveolar"), ("HAS1prog_vs_otherFib", "Fibroblast_Alveolar"), ("PLIN2prog_vs_otherFib", "Fibroblast_Alveolar")]:
    a_ = R[R.contrast == c_].set_index("gene"); b_ = T02[T02.celltype == ref].set_index("gene") if "vs_otherFib" in c_ else D03[D03.contrast == REF03[ref]].set_index("gene")
    b_ = b_[~b_.index.duplicated()]; uni = a_.index.intersection(b_.index); lcol = "log2FoldChange" if "vs_otherFib" in c_ else "logFC"
    t_ = pd.DataFrame({"x": b_.loc[uni, lcol].values, "y": a_.loc[uni, "logFC"].values, "gene": uni,
                       "sig": np.where((a_.loc[uni, "padj"] < 0.05) & (b_.loc[uni, "padj"] < 0.05), "padj < 0.05 in both", "other")})
    rr = LINK[(LINK.contrast == c_) & LINK.reference.str.contains(ref) & LINK.reference.str.startswith("02" if "vs_otherFib" in c_ else "03")].iloc[0]
    t_["panel"] = f"{c_}\nvs {rr.reference} (rho {rr.spearman_logFC:.2f})"; pl.append(t_)
PL = pd.concat(pl)
p = (ggplot(PL, aes("x", "y", color="sig")) + geom_hline(yintercept=0, color="#999999") + geom_vline(xintercept=0, color="#999999")
     + geom_point(PL[PL.sig == "other"], size=0.6, alpha=0.5) + geom_point(PL[PL.sig != "other"], size=1.4)
     + facet_wrap("~panel", scales="free", ncol=4) + scale_color_manual(values={"other": NS_GREY, "padj < 0.05 in both": "#B2182B"})
     + labs(title="Programme-state DGE vs book 03 / book 02 fibroblast results", subtitle=f"x = reference log2FC (03: IPF vs Control; 02: per SD of fibrosis); y = programme-state log2FC; {NOTE}", x="reference log2FC", y="programme-state log2FC", color="")
     + theme_crick(9) + theme(figure_size=(16, 4.4), strip_text=element_text(size=7.5)))
gg_show(p, "link_scatter_book03_book02", f"Gene-wise log2FC of the programme-state contrasts against Fibroblast_Alveolar IPF vs Control (book 03, patient-level glmGamPoi) for the IPF vs Control contrasts, and against the Fibroblast_Alveolar fibrosis trend (book 02, core_SD) for the state-vs-other contrasts. Red = padj < 0.05 in both. {NOTE}.", width=16, height=4.4)

# %% [markdown]
# ## Link to book 05: MetaFlux lipid-related fluxes of the stromal compartment
# MetaFlux was run per core and compartment (Epithelial / Endothelial / Myeloid / Lymphoid / **Stromal**); the programme states cannot be resolved there, so the stromal
# compartment (fibroblasts, pericytes, smooth muscle) is the closest read-out. Lipid-related pathway fluxes (IPF vs Control, subject level, and the fibrosis-grade trend)
# are re-used from book 05, not recomputed.

# %%
MF = WORK / "05_metaflux_analysis" / ("geosketch" if use_gs else "full")
LIPID = r"fatty acid|lipid|cholesterol|sterol|triacylglycerol|glycerophospholipid|sphingolipid|carnitine|beta oxidation|eicosanoid|steroid|acyl-coa|ketone|bile|prostaglandin|leukotriene"
CPT = pd.read_csv(MF / "compartment_pathway_tests.csv"); CPT = CPT[(CPT.compartment == "Stromal") & CPT.feature.str.contains(LIPID, case=False)]
TRD = pd.read_csv(MF / "fibrosis_trend_tests.csv"); TRD = TRD[(TRD.compartment == "Stromal") & TRD.feature.str.contains(LIPID, case=False)] if "compartment" in TRD else TRD.iloc[0:0]
MFL = CPT.sort_values("p")[["feature", "mean_Control", "mean_IPF", "effect", "p", "padj", "direction", "effect_core", "p_core", "padj_core", "direction_core"]]
MFL.to_csv(OUT / "metaflux_stromal_lipid_fluxes.csv", index=False, float_format="%.5g")
if len(TRD): TRD.sort_values("p").to_csv(OUT / "metaflux_stromal_lipid_fibrosis_trend.csv", index=False, float_format="%.5g")
print(f"MetaFlux stromal lipid pathways: {len(MFL)}; subject-level padj < 0.05: {(MFL.padj < 0.05).sum()}; core-level padj < 0.05: {(MFL.padj_core < 0.05).sum()}")
print(MFL.head(10).round(5).to_string(index=False))
if len(TRD): print("trend models:", TRD.model.unique(), "| padj < 0.05:", (TRD.padj < 0.05).sum()); print(TRD.sort_values("p").head(8)[["feature", "model", "slope", "p", "padj"]].to_string(index=False))
table_show(MFL.round(6), "metaflux_stromal_lipid", f"Book 05 MetaFlux (geosketch) lipid-related pathway fluxes of the stromal compartment, IPF vs Control: subject level (primary, padj) and core level (sensitivity, padj_core). The programme states are not resolved by MetaFlux; this is a compartment-level context only.")

# %% [markdown]
# ## Literature expectations: what is and is not supported
# Expectations for HAS1-high / PLIN2+ fibroblasts (Habermann 2020 and follow-ups, see `literature_summary.md`): NF-kB / AP-1 (inflammatory, stress), TNF, IL-4 / IL-13
# response, lipid metabolism (PLIN2+), TGF-b / ECM. Rule: **supported** = activity / enrichment positive with padj < 0.05 in the state-vs-other or the IPF-vs-Control
# contrast of the state (decoupler: BH over the pre-specified panel; fgsea: BH per collection); **opposite** = significant in the other direction; otherwise **not supported** (n.s.).

# %%
def act(src, net, c_):
    r_ = ACT[(ACT.network == net) & (ACT.source == src) & (ACT.contrast == c_)]
    return (np.nan, np.nan) if r_.empty else (float(r_.score.iloc[0]), float(r_.padj_panel.iloc[0]) if pd.notna(r_.padj_panel.iloc[0]) else float(r_.padj.iloc[0]))
def gs(name, c_, coll="Hallmark Signatures"):
    r_ = FG[(FG.collection == coll) & (FG.pathway == name) & (FG.contrast == c_)]
    return (np.nan, np.nan) if r_.empty else (float(r_.NES.iloc[0]), float(r_.padj.iloc[0]))
gobp = FG[FG.collection == "GO-BP"].pathway.unique()
IL = [p_ for p_ in gobp if ("INTERLEUKIN_4" in p_ or "INTERLEUKIN_13" in p_) and "PRODUCTION" not in p_]
EXP = [("NF-kB", "PROGENy", "NFkB"), ("NF-kB", "CollecTRI", "NFKB1"), ("NF-kB", "CollecTRI", "RELA"), ("NF-kB / TNF", "Hallmark", "HALLMARK_TNFA_SIGNALING_VIA_NFKB"),
       ("TNF", "PROGENy", "TNFa"), ("AP-1", "CollecTRI", "JUN"), ("AP-1", "CollecTRI", "FOS"), ("IL-4 / IL-13", "CollecTRI", "STAT6"),
       *[("IL-4 / IL-13", "GO-BP", p_) for p_ in IL], ("JAK-STAT", "PROGENy", "JAK-STAT"), ("lipid metabolism", "CollecTRI", "PPARG"),
       ("lipid metabolism", "Hallmark", "HALLMARK_FATTY_ACID_METABOLISM"), ("lipid metabolism", "Hallmark", "HALLMARK_ADIPOGENESIS"), ("lipid metabolism", "Hallmark", "HALLMARK_CHOLESTEROL_HOMEOSTASIS"),
       ("lipid metabolism", "CollecTRI", "SREBF1"), ("TGF-b / ECM", "PROGENy", "TGFb"), ("TGF-b / ECM", "CollecTRI", "SMAD3"), ("TGF-b / ECM", "Hallmark", "HALLMARK_TGF_BETA_SIGNALING"),
       ("TGF-b / ECM", "Hallmark", "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"), ("TGF-b / ECM", "CollecTRI", "TWIST1"), ("hypoxia", "PROGENy", "Hypoxia"), ("hypoxia", "Hallmark", "HALLMARK_HYPOXIA")]
lit = []
for s in LEV:
    for theme_, src, name in EXP:
        for c_ in [f"{s}_vs_otherFib", f"{s}_IPF_vs_Control"]:
            if src in ("PROGENy", "CollecTRI"): v, q = act(name, src, c_); metric = "ULM score"
            else: v, q = gs(name, c_, "Hallmark Signatures" if src == "Hallmark" else "GO-BP"); metric = "fgsea NES"
            verdict = "not testable" if np.isnan(v) else ("supported" if (q < 0.05 and v > 0) else "opposite" if (q < 0.05 and v < 0) else "not supported (n.s.)")
            lit.append(dict(state=s, expectation=theme_, source=src, feature=name, contrast=c_, metric=metric, value=v, padj=q, verdict=verdict))
LIT = pd.DataFrame(lit); LIT.to_csv(OUT / "literature_expectation_check.csv", index=False, float_format="%.4g")
summ_ = LIT.groupby(["state", "expectation", "contrast"]).verdict.agg(lambda v: ", ".join(f"{k}: {n}" for k, n in v.value_counts().items())).unstack()
print(summ_.to_string())
gene_chk = R[R.gene.isin(["HAS1", "PLIN2", "IL4R", "IL13RA1", "IL13RA2", "NFKBIA", "RELB", "JUNB", "FOS", "SOD2", "MT2A", "GFPT2", "CTHRC1", "COL1A1", "POSTN", "PPARG", "CD36", "LPL"])]
gene_chk.pivot_table(index="gene", columns="contrast", values="logFC").round(2).to_csv(OUT / "literature_genes_logFC.csv")
print(gene_chk.pivot_table(index="gene", columns="contrast", values="logFC").round(2).to_string())
table_show(LIT.round(4), "literature_expectation_check", f"Literature expectations for HAS1-high / PLIN2+ fibroblasts tested on the programme states: PROGENy / CollecTRI ULM scores and fgsea NES (Hallmark, GO-BP IL-4 / IL-13 response sets) in the state-vs-other-fibroblast and IPF-vs-Control contrasts; verdict = supported (positive, padj < 0.05), opposite (negative, padj < 0.05) or not supported. Programme states, not the published cell types. {NOTE}.")
print(f"chapter run time {(time.time() - T0) / 60:.1f} min")
