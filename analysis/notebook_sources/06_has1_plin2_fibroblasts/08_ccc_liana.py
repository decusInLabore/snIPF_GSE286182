# title: Cell-cell communication with the HAS1prog / PLIN2prog programme states (LIANA+, Tensor-cell2cell)
# %% [markdown]
# # Cell-cell communication with the HAS1prog / PLIN2prog programme states
#
# Ligand-receptor (LR) inference with **LIANA+ 1.10** (module `sc-cell-cell-communication-liana`, script `ccc_liana.py`) on the annotation
# `cta_celltypes_including_HAS1_and_PLIN2_Fibs`. The two fibroblast levels `HAS1prog_high_Fibroblast` and `PLIN2prog_high_Fibroblast` are **reference-derived
# programme states** (top decile of the nucleus-aware HAS1hi / PLIN2fib programme null z within fibroblasts, chapter 05), **not** the published HAS1-high / PLIN2+
# cell types (Habermann 2020), which are not resolvable in these nuclei. HAS1prog = ECM-activation axis on Fibrotic/Airway-like fibroblasts; PLIN2prog =
# adventitial-like axis (GFPT2/MT2A/SOD2/CCDC80).
#
# | step | method | unit |
# |---|---|---|
# | 1. consensus per condition | `li.mt.rank_aggregate` (CellPhoneDB, Connectome, log2FC, NATMI, SingleCellSignalR, CellChat-like; RRA), Control and IPF separately, 1,000 permutations | nuclei (descriptive) |
# | 2. DE-based differential CCC | `li.multi.df_to_lr`, stat = sign(logFC) x sqrt(F) of a **patient-level pseudobulk** DE | patients |
# | 3. Tensor-cell2cell | `rank_aggregate.by_sample` per core, non-negative CP, rank by elbow (1-10) | cores (54) |
#
# Expression layer `lognorm` (log1p of the **decontX** counts scaled to a constant total, verified in this chapter); `expr_prop` 0.1, `min_cells` 5; resource
# `consensus` plus four flagged custom pairs **HAS1/HAS3 -> CD44/HMMR** (hyaluronan-synthase proxy, same logic as the resource's HAS2 -> CD44/HMMR; HAS1 is not
# in the consensus resource).
#
# **DE table.** Non-fibroblast cell types: the existing patient-level glmGamPoi results of book `03_dge_analysis` (`clusterName` = this column for every
# non-fibroblast nucleus). Fibroblast levels of the new column: a patient-level pseudobulk run here with **edgeR quasi-likelihood F test** (glmGamPoi is not
# installed in the sandbox R library; same thresholds as book 03: >= 10 nuclei per patient pseudobulk, >= 3 patients per group, raw `counts`, `~ sample_group`).
# A calibration against the book-03 glmGamPoi result for the original `Fibroblast_Alveolar` is shown.
#
# ::: {.callout-important title="Key framing (geosketch pilot)"}
# Discrete **HAS1-high / PLIN2+ fibroblasts** (Habermann et al. 2020) are **not resolvable** in these single-nucleus data: HAS1 is detected in 0.05 % of
# fibroblast nuclei, PLIN2 is partly ambient, no nucleus passes all three evidence lines (0 consensus nuclei) and the reference HAS1-high population comes from
# one donor. The annotation `cta_celltypes_including_HAS1_and_PLIN2_Fibs` carries the top-decile reference-**programme** states `HAS1prog_high_Fibroblast` and
# `PLIN2prog_high_Fibroblast` (analyst decision 2026-11-25), not the published cell types.
# :::

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Inferred LR interactions are expression-based hypotheses; ligands must be detectable in the sender. In nuclei, secreted-protein mRNAs are often under-detected.
# - Compare conditions with replicate-aware statistics (pseudobulk DE per patient), not with pooled per-condition rankings alone.
# - Tensor decomposition summarises communication patterns that co-vary across samples; test factor loadings at the level of the biological replicate.
#
# Further reading: [Cell-cell communication](https://www.sc-best-practices.org/mechanisms/cell_cell_communication.html){target="_blank"} · [Differential gene expression](https://www.sc-best-practices.org/conditions/differential_gene_expression.html){target="_blank"}
# :::
# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("08_ccc_liana.ipynb")
import time, warnings, yaml, hashlib, json
import scipy.sparse as sp, anndata as ad, matplotlib.pyplot as plt, seaborn as sns
from scipy import stats
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings("ignore")
T0 = time.time(); TIMES = {}
use_gs = geosketch_mode(design, USE_GEOSKETCH)
MOD = WORK / "06_has1_plin2_fibroblasts"; BASE = MOD / ("geosketch" if use_gs else "full"); OUT = BASE / "ccc"; OUT.mkdir(parents=True, exist_ok=True)
SKILL = Path.cwd().parent / "claude_skills" / "sc-cell-cell-communication-liana"
sys.path.insert(0, str(SKILL / "scripts")); import ccc_liana as cc
import liana as li, cell2cell as c2c, decoupler as dc
COL = "cta_celltypes_including_HAS1_and_PLIN2_Fibs"
HP, PP = "HAS1prog_high_Fibroblast", "PLIN2prog_high_Fibroblast"; PROG = [HP, PP]
FIBL = ["Fibroblast_Alveolar", "Fibroblast_Adventitial", "Fibroblast_Airway", "Fibroblast_Fibrotic", HP, PP]
P = cc.load_params(SKILL / "params.yaml", "ccc")
P.update(groupby=COL, condition="sample_group", conditions=["Control", "IPF"], layer="lognorm", n_jobs=16,
         tensor_by_sample_cache=str(OUT / "liana_by_sample.csv.gz"), focus_celltypes=PROG)
OBJ = object_paths(design, ROOT)[1 if use_gs else 0]
def md5sum(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 24), b""): h.update(chunk)
    return h.hexdigest()
MD5_0 = md5sum(OBJ)
A = ad.read_h5ad(OBJ)                                      # read only; nothing is written back
NOTE = object_note(A, use_gs)
A.obs[COL] = A.obs[COL].astype(str).astype("category")
PAL = A.obs.drop_duplicates(COL).set_index(COL)[f"{COL}_color"].astype(str).to_dict()
print(f"{NOTE} | liana {li.__version__} | cell2cell {c2c.__version__} | decoupler {dc.__version__} | object md5 {MD5_0}")
print("params:", {k: P[k] for k in ["groupby", "condition", "conditions", "layer", "resource", "expr_prop", "min_cells", "n_perms", "tensor_upper_rank", "tensor_runs", "tensor_covariate"]})
print("meta_Dataset levels:", A.obs.meta_Dataset.astype(str).unique().tolist())

# %% [markdown]
# ## Expression layer check
# `lognorm` should be log1p of the decontX counts scaled to a constant per-nucleus total. Checked on 500 random nuclei: the ratio expm1(lognorm) / decontX counts is
# constant within each nucleus.

# %%
rng = np.random.default_rng(0); ii = np.sort(rng.choice(A.n_obs, 500, replace=False))
E = np.expm1(A.layers["lognorm"][ii].toarray()); Xd = A.layers["decontX_counts"][ii].toarray(); Xr = A.layers["counts"][ii].toarray()
def cv_ratio(E, X):
    out = []
    for k in range(len(E)):
        m = X[k] > 0; r = E[k][m] / X[k][m]; out.append(r.std() / r.mean())
    return np.median(out)
print(f"median within-nucleus CV of expm1(lognorm)/decontX_counts = {cv_ratio(E, Xd):.2e}; /counts = {cv_ratio(E, Xr):.3f}; per-nucleus total {np.median(E.sum(1)):.1f}")
del E, Xd, Xr

# %% [markdown]
# ## Resource: consensus + flagged hyaluronan-synthase pairs

# %%
RES = li.rs.select_resource("consensus").copy()
CUSTOM = pd.DataFrame({"ligand": ["HAS1", "HAS1", "HAS3", "HAS3"], "receptor": ["CD44", "HMMR", "CD44", "HMMR"]})
RES = pd.concat([RES, CUSTOM]).drop_duplicates().reset_index(drop=True)
print(f"consensus resource {len(RES) - len(CUSTOM):,} pairs + {len(CUSTOM)} custom HAS1/HAS3 pairs (HA-synthase proxies; flagged 'custom')")
CUSTOM_KEYS = set(CUSTOM.ligand + "^" + CUSTOM.receptor)
def flag_custom(d):
    d["custom_pair"] = (d.ligand_complex + "^" + d.receptor_complex).isin(CUSTOM_KEYS); return d

# %% [markdown]
# ## Detectability of candidate ligands and receptors in nuclei
# Fraction of nuclei with >= 1 decontX count per gene, per cell type and condition (all candidate-axis genes from the literature summary). In LIANA a gene must be
# expressed in >= 10 % of the nuclei of a group (`expr_prop`) to enter an interaction.

# %%
AXES = {
 "HA -> CD44/HMMR": (["HAS1", "HAS2", "HAS3"], ["CD44", "HMMR"]),
 "collagen -> integrin/SDC1/CD44/DDR": (["COL1A1", "COL1A2", "COL3A1", "COL4A1", "COL4A2", "COL5A1", "COL6A3", "COL14A1", "COL15A1"], ["ITGA1", "ITGA2", "ITGA11", "ITGB1", "SDC1", "CD44", "DDR1", "DDR2"]),
 "TGFB -> TGFBR / ITGB6": (["TGFB1", "TGFB2", "TGFB3"], ["TGFBR1", "TGFBR2", "TGFBR3", "ITGAV", "ITGB6", "ITGB8"]),
 "PDGF -> PDGFR": (["PDGFA", "PDGFB", "PDGFC", "PDGFD"], ["PDGFRA", "PDGFRB"]),
 "WNT / RSPO": (["WNT2", "WNT2B", "WNT5A", "WNT7B", "RSPO1", "RSPO2", "RSPO3"], ["FZD1", "FZD2", "FZD4", "FZD7", "LRP5", "LRP6", "LGR4", "LGR5", "LGR6"]),
 "IL13/IL4 -> IL4R/IL13RA1": (["IL13", "IL4"], ["IL4R", "IL13RA1", "IL13RA2", "IL2RG"]),
 "CXCL12/CXCL14 -> CXCR4/ACKR3": (["CXCL12", "CXCL14"], ["CXCR4", "ACKR3"]),
 "IGF1 -> IGF1R": (["IGF1"], ["IGF1R"]),
 "FGF7/FGF10 -> FGFR2": (["FGF7", "FGF10"], ["FGFR2", "FGFR1"]),
 "lipid (APOE -> LRP1/LDLR, ANGPTL4, LPL)": (["APOE", "ANGPTL4", "LPL", "PLIN2"], ["LRP1", "LDLR", "VLDLR", "SDC2", "TREM2"]),
}
GENES = sorted({g for l, r in AXES.values() for g in l + r if g in A.var_names})
miss = sorted({g for l, r in AXES.values() for g in l + r} - set(GENES)); print("not in var_names:", miss)
gi = [A.var_names.get_loc(g) for g in GENES]
Xd = (A.layers["decontX_counts"][:, gi] > 0).astype(np.float32).tocsc()
key = A.obs[COL].astype(str) + "|" + A.obs.sample_group.astype(str)
rows = []
for k, idx in key.groupby(key.values).indices.items():
    ct, dx = k.split("|"); fr = np.asarray(Xd[idx].mean(0)).ravel()
    rows += [dict(celltype=ct, condition=dx, gene=g, frac_detected=f, n_nuclei=len(idx)) for g, f in zip(GENES, fr)]
DET = pd.DataFrame(rows)
role = {g: ("ligand" if any(g in l for l, r in AXES.values()) else "receptor") for g in GENES}
axis_of = {g: next(a for a, (l, r) in AXES.items() if g in l + r) for g in GENES}
DET["role"] = DET.gene.map(role); DET["axis"] = DET.gene.map(axis_of)
DET.to_csv(OUT / "candidate_axis_gene_detection.csv", index=False)
SHOW = ["Fibroblast_Alveolar", "Fibroblast_Adventitial", "Fibroblast_Airway", "Fibroblast_Fibrotic", HP, PP, "AberrantBasaloid", "ATII", "ATI", "Basal",
        "MacProfibrotic", "Mac", "MacAlveolar", "T", "VE_CapGen", "Pericyte_Alveolar", "SMC_Vascular"]
M = DET[DET.celltype.isin(SHOW)].assign(col=lambda d: d.celltype + " | " + d.condition).pivot_table(index="gene", columns="col", values="frac_detected")
colord = [f"{c} | {d}" for c in SHOW for d in ["Control", "IPF"] if f"{c} | {d}" in M.columns]
geneord = [g for a, (l, r) in AXES.items() for g in l + r if g in M.index]; geneord = list(dict.fromkeys(geneord))
M = M.loc[geneord, colord] * 100
fig, ax = plt.subplots(figsize=(15, 15))
sns.heatmap(M, cmap="Blues", vmin=0, vmax=40, ax=ax, cbar_kws={"label": "% nuclei detected (decontX counts > 0)", "shrink": 0.5}, linewidths=0.2, linecolor="#EEEEEE", xticklabels=True, yticklabels=True)
for j, c in enumerate(colord):
    ax.add_patch(plt.Rectangle((j, -1.2), 1, 0.9, color=PAL.get(c.split(" | ")[0], "#BEBEBE"), clip_on=False))
ax.set_yticklabels([f"{g} ({role[g][0].upper()})" for g in M.index], fontsize=8); ax.set_xticklabels(ax.get_xticklabels(), fontsize=8, rotation=90)
ax.set_xlabel(""); ax.set_ylabel(""); ax.set_title("Candidate-axis genes: detection in nuclei (cap 40 %)", loc="left", pad=22)
fig_show(fig, "ccc_candidate_gene_detection", f"Detection (% nuclei with >= 1 decontX count) of the literature candidate ligands (L) and receptors (R) per cell type and condition; rows grouped by axis in the order HA, collagen, TGFB/ITGB6, PDGF, WNT/RSPO, IL13/IL4, CXCL12/14, IGF1, FGF7/10, lipid; colour bar = `{COL}_color`. LIANA requires >= 10 % ({NOTE}).")
mx = DET.groupby(["gene", "role", "axis"]).frac_detected.max().reset_index().rename(columns={"frac_detected": "max_frac_any_group"})
mx["max_group"] = DET.loc[DET.groupby("gene").frac_detected.idxmax()].set_index("gene").reindex(mx.gene).apply(lambda r: f"{r.celltype}|{r.condition}", axis=1).values
mx["passes_expr_prop_somewhere"] = mx.max_frac_any_group >= 0.1
print(mx.sort_values(["axis", "role"]).to_string(index=False))
show(rn_tables_init())
table_show(mx.round(3), "ccc_candidate_gene_detectability", f"Candidate-axis genes: highest detection fraction over all cell type x condition groups, the group where it is reached, and whether any group passes LIANA's expr_prop 0.1 ({NOTE}).")

# %% [markdown]
# ## 1. Consensus ranking per condition (descriptive)
# `rank_aggregate` on Control and IPF nuclei separately (1,000 permutations). Cached in `ccc/liana_consensus_by_condition.csv.gz`. Pooled rankings have no replicate
# model; they describe which interactions are expressed in each condition.

# %%
f_cons = OUT / "liana_consensus_by_condition.csv.gz"
t = time.time()
if f_cons.exists():
    LR = pd.read_csv(f_cons)
else:
    out = []
    for dx in P["conditions"]:
        sub = A[A.obs.sample_group.astype(str) == dx].copy(); cc._cat(sub, COL)
        li.mt.rank_aggregate(sub, groupby=COL, resource=RES, expr_prop=P["expr_prop"], min_cells=P["min_cells"], use_raw=False, layer="lognorm",
                             n_perms=P["n_perms"], seed=1337, n_jobs=P["n_jobs"], verbose=False)
        out.append(sub.uns["liana_res"].assign(condition=dx)); del sub
    LR = pd.concat(out, ignore_index=True); LR.to_csv(f_cons, index=False)
LR = flag_custom(LR); TIMES["consensus"] = time.time() - t
print(f"consensus: {len(LR):,} rows ({TIMES['consensus'] / 60:.1f} min, cached={f_cons.exists()}); per condition: {LR.condition.value_counts().to_dict()}")
CNT = cc.count_matrices(LR, P); COMP = cc.condition_comparison(LR, P); COMP = flag_custom(COMP)
COMP.to_csv(OUT / "liana_consensus_condition_comparison.csv.gz", index=False)
print("present (magnitude_rank <= 0.01):", {k: int(v.values.sum()) for k, v in CNT.items() if "minus" not in k})

# %%
order = [c for c in A.obs[COL].cat.categories if c in CNT["IPF"].index]
fig, axs = plt.subplots(1, 3, figsize=(24, 8))
for ax, (k, m) in zip(axs, CNT.items()):
    m = m.reindex(index=order, columns=order, fill_value=0)
    sns.heatmap(m, ax=ax, cmap=("RdBu_r" if "minus" in k else "Blues"), center=(0 if "minus" in k else None), cbar_kws={"shrink": 0.5}, xticklabels=True, yticklabels=True)
    ax.set_title(f"{k}: interactions with magnitude_rank <= 0.01", loc="left", fontsize=11); ax.set_xlabel("receiver"); ax.set_ylabel("sender")
    ax.tick_params(labelsize=6)
    for lab in ax.get_xticklabels() + ax.get_yticklabels():
        if lab.get_text() in PROG: lab.set_color(PAL[lab.get_text()]); lab.set_fontweight("bold")
fig.tight_layout()
fig_show(fig, "ccc_consensus_counts", f"Number of interactions with consensus magnitude_rank <= 0.01 per sender (rows) x receiver (columns) in Control, IPF and IPF minus Control; programme states in bold ({NOTE}). Pooled, descriptive.")

# %%
FOCUS_DOT = PROG + ["Fibroblast_Alveolar", "Fibroblast_Fibrotic", "AberrantBasaloid", "ATII", "MacProfibrotic", "Basal", "VE_CapGen"]
items = []                                                   # JS-free drop-down: one dot plot per condition x role
for dx in P["conditions"]:
    d = LR[(LR.condition == dx)]
    for role_, kw in [("sender", dict(source_labels=[c for c in PROG if c in set(d.source)], target_labels=[c for c in FOCUS_DOT if c in set(d.target)])),
                      ("receiver", dict(source_labels=[c for c in FOCUS_DOT if c in set(d.source)], target_labels=[c for c in PROG if c in set(d.target)]))]:
        p = li.pl.dotplot(liana_res=d, colour="magnitude_rank", size="specificity_rank", inverse_colour=True, inverse_size=True, top_n=30,
                          orderby="magnitude_rank", orderby_ascending=True, figure_size=(13, 9), **kw)
        p = p + theme_crick() + __import__("plotnine").theme(axis_text_x=__import__("plotnine").element_text(rotation=90, size=7), axis_text_y=__import__("plotnine").element_text(size=7))
        gg_save(p, f"ccc_dotplot_{dx}_programme_as_{role_}", width=13, height=9)
        items.append(dict(label=f"{dx}: programme states as {role_}s", base=f"ccc_dotplot_{dx}_programme_as_{role_}",
                          text=f"{dx}: top 30 LR interactions (consensus magnitude_rank) with the programme states as {role_}s and focus partners; colour = -log10 magnitude_rank, size = -log10 specificity_rank ({NOTE})."))
show(rn_dropdown_figures("ccc_dotplots", items, prompt="Select condition and role:"))

# %% [markdown]
# ## 2. Patient-level pseudobulk DE for the fibroblast levels (edgeR QL)
# Raw `counts` summed per patient (`Subject.ID`) and fibroblast level; >= 10 nuclei per pseudobulk; >= 3 patients per group; genes with >= 5 counts in >= 3
# pseudobulks; `~ sample_group`; `glmQLFit` / `glmQLFTest`. As calibration the original `clusterName` level `Fibroblast_Alveolar` (all alveolar nuclei, as in book 03)
# is run with the same code.

# %%
MINC, MINS = 10, 3
PB_DIR = OUT / "pb_fib"; PB_DIR.mkdir(exist_ok=True)
obs = A.obs
units = obs["Subject.ID"].astype(str)
def pb_block(mask, label):
    k = units[mask] + "|" + obs.sample_group[mask].astype(str)
    X = A.layers["counts"][np.where(mask)[0]].tocsr(); rows, mats = [], []
    for kk, idx in k.groupby(k.values).indices.items():
        s, dx = kk.split("|"); rows.append(dict(pb_id=f"{label}::{s}", celltype=label, unit=s, sample_group=dx, n_cells=len(idx))); mats.append(sp.csr_matrix(X[idx].sum(0)))
    return pd.DataFrame(rows), sp.vstack(mats)
f_de = OUT / "dge_fibroblast_levels_edgeR_long.csv"
t = time.time()
if not f_de.exists():
    blocks = [pb_block((obs[COL].astype(str) == ct).values, ct) for ct in FIBL] + [pb_block((obs.clusterName.astype(str) == "Fibroblast_Alveolar").values, "CALIB_clusterName_Fibroblast_Alveolar")]
    cd = pd.concat([b[0] for b in blocks], ignore_index=True); Mx = sp.vstack([b[1] for b in blocks]).tocsr()
    import fast_matrix_market as fmm
    fmm.mmwrite(str(PB_DIR / "counts.mtx"), Mx.T.tocoo()); cd.to_csv(PB_DIR / "coldata.csv", index=False)
    pd.Series(A.var_names).to_csv(PB_DIR / "genes.txt", index=False, header=False)
PB_DIR_str, F_DE_str = str(PB_DIR), str(f_de)

# %%
%%R -i PB_DIR_str -i F_DE_str -i MINC -i MINS
suppressMessages({library(edgeR); library(Matrix)})
if (!file.exists(F_DE_str)) {
  cnt <- as(readMM(file.path(PB_DIR_str, "counts.mtx")), "CsparseMatrix"); rownames(cnt) <- readLines(file.path(PB_DIR_str, "genes.txt"))
  cd <- read.csv(file.path(PB_DIR_str, "coldata.csv"), stringsAsFactors = FALSE); colnames(cnt) <- cd$pb_id
  info <- list(); res <- list()
  for (ct in unique(cd$celltype)) {
    m <- cd[cd$celltype == ct & cd$n_cells >= MINC, ]; nA <- sum(m$sample_group == "IPF"); nB <- sum(m$sample_group == "Control")
    st <- if (nA < MINS || nB < MINS) "skipped: < min samples per group" else "ok"
    info[[ct]] <- data.frame(celltype = ct, n_patients_IPF = nA, n_patients_Control = nB, cells_IPF = sum(m$n_cells[m$sample_group == "IPF"]),
                             cells_Control = sum(m$n_cells[m$sample_group == "Control"]), status = st, n_genes_tested = NA)
    if (st != "ok") next
    y <- as.matrix(cnt[, m$pb_id, drop = FALSE]); keep <- rowSums(y >= 5) >= MINS; y <- y[keep, , drop = FALSE]
    grp <- factor(m$sample_group, levels = c("Control", "IPF")); X <- model.matrix(~ grp)
    dg <- DGEList(y); dg <- normLibSizes(dg); dg <- estimateDisp(dg, X); fit <- glmQLFit(dg, X); qt <- glmQLFTest(fit, coef = 2)
    tt <- topTags(qt, n = Inf, sort.by = "none")$table
    res[[ct]] <- data.frame(gene = rownames(tt), logFC = tt$logFC, logFC_log2 = tt$logFC, logCPM = tt$logCPM, f_statistic = tt$F, pval = tt$PValue,
                            padj = tt$FDR, baseMean = rowMeans(cpm(dg)), celltype = ct)
    info[[ct]]$n_genes_tested <- nrow(y)
  }
  write.csv(do.call(rbind, info), sub("_long.csv$", "_info.csv", F_DE_str), row.names = FALSE)
  write.csv(do.call(rbind, res), F_DE_str, row.names = FALSE)
  cat("edgeR", as.character(packageVersion("edgeR")), "\n")
}

# %%
DEF = pd.read_csv(f_de); DEI = pd.read_csv(str(f_de).replace("_long.csv", "_info.csv")); TIMES["fib_DE"] = time.time() - t
print(DEI.to_string(index=False))
G03 = pd.read_csv(WORK / "03_dge_analysis" / ("geosketch" if use_gs else "full") / "dge_results_long.csv")
G03["celltype"] = G03.contrast.str.replace(r"^DGE_", "", regex=True).str.replace(r"_IPF_vs_.*$", "", regex=True)
cal = DEF[DEF.celltype == "CALIB_clusterName_Fibroblast_Alveolar"].merge(G03[G03.celltype == "Fibroblast_Alveolar"], on="gene", suffixes=("_edgeR", "_ggp"))
cal["stat_edgeR"] = np.sign(cal.logFC_edgeR) * np.sqrt(cal.f_statistic_edgeR); cal["stat_ggp"] = np.sign(cal.logFC_ggp) * np.sqrt(cal.f_statistic_ggp.clip(lower=0))
CAL = dict(n_genes=len(cal), r_logFC=stats.pearsonr(cal.logFC_edgeR, cal.logFC_ggp)[0], rho_stat=stats.spearmanr(cal.stat_edgeR, cal.stat_ggp)[0],
           n_sig_edgeR=int((cal.padj_edgeR < 0.05).sum()), n_sig_ggp=int((cal.padj_ggp < 0.05).sum()), n_sig_both=int(((cal.padj_edgeR < 0.05) & (cal.padj_ggp < 0.05)).sum()))
print("calibration edgeR vs glmGamPoi (clusterName Fibroblast_Alveolar):", {k: (round(v, 3) if isinstance(v, float) else v) for k, v in CAL.items()})
json.dump(CAL, open(OUT / "dge_calibration_edgeR_vs_glmGamPoi.json", "w"), indent=1)
fig, ax = plt.subplots(figsize=(5.5, 5)); ax.scatter(cal.stat_ggp, cal.stat_edgeR, s=3, alpha=0.4, color="#3264B9", rasterized=True)
ax.axline((0, 0), slope=1, ls=":", color="#666666"); ax.set_xlabel("glmGamPoi stat (book 03)"); ax.set_ylabel("edgeR QL stat (this chapter)")
ax.set_title(f"Calibration, Fibroblast_Alveolar (clusterName)\nSpearman {CAL['rho_stat']:.2f}; padj<0.05: {CAL['n_sig_ggp']} vs {CAL['n_sig_edgeR']}", loc="left", fontsize=10)
fig_show(fig, "ccc_dge_calibration", f"Signed DE statistic sign(logFC) x sqrt(F) for the original Fibroblast_Alveolar: book-03 glmGamPoi vs edgeR QL run here with identical pseudobulks and filters ({NOTE}).")

# %%
items = []                                                   # JS-free drop-down: volcano + MA per level
for ct in [HP, PP, "Fibroblast_Alveolar"]:
    d = DEF[DEF.celltype == ct]
    if d.empty: print(ct, "not tested"); continue
    v, m = volcano_ma(d, gene="gene", lfc="logFC", padj="padj", basemean="baseMean", lfc_cut=1.0, p_cut=0.05, up_label="Up in IPF", down_label="Down in IPF",
                      title=f"{ct}: IPF vs Control", subtitle=f"patient-level pseudobulk, edgeR QL; padj < 0.05 and |log2FC| > 1; {NOTE}", xlab="log2 fold change (IPF / Control)")
    n_up, n_dn = int(((d.padj < 0.05) & (d.logFC > 0)).sum()), int(((d.padj < 0.05) & (d.logFC < 0)).sum())
    lab_ = "remaining alveolar fibroblasts (programme-state nuclei removed)" if ct == "Fibroblast_Alveolar" else "programme state"
    gg_save(v, f"ccc_dge_volcano_{safe(ct)}", width=7, height=5.5); gg_save(m, f"ccc_dge_ma_{safe(ct)}", width=7, height=5.5)
    items += [dict(label=f"{ct} - volcano", base=f"ccc_dge_volcano_{safe(ct)}", text=f"Volcano: {ct} ({lab_}), IPF vs Control; {n_up} up / {n_dn} down at padj < 0.05 ({NOTE})."),
              dict(label=f"{ct} - MA", base=f"ccc_dge_ma_{safe(ct)}", text=f"MA plot: {ct}, IPF vs Control; x = log10 mean CPM + 1 ({NOTE}).")]
show(rn_dropdown_figures("ccc_dge_volcano_ma", items, prompt="Select level and plot:"))

# %% [markdown]
# ## 3. DE-based differential CCC (IPF vs Control)
# Combined DE table: book-03 glmGamPoi for non-fibroblast cell types + edgeR for the fibroblast levels of the new column. `df_to_lr` (`complex_col = stat`); class
# Up in IPF = ligand and receptor stat > 0 and min(padj) < 0.05. Cell types without a test (fewer than 3 Control patients, e.g. AberrantBasaloid, Fibroblast_Fibrotic)
# cannot take part.

# %%
nonfib = G03[~G03.celltype.isin(["Fibroblast_Alveolar", "Fibroblast_Adventitial", "Fibroblast_Airway", "Fibroblast_Fibrotic"])][["gene", "logFC", "padj", "f_statistic", "celltype"]]
fibde = DEF[DEF.celltype.isin(FIBL)][["gene", "logFC", "padj", "f_statistic", "celltype"]]
DE_ALL = pd.concat([nonfib.assign(de_source="book03_glmGamPoi"), fibde.assign(de_source="this_chapter_edgeR_QL")], ignore_index=True)
DE_ALL.to_csv(OUT / "dge_combined_for_ccc.csv.gz", index=False)
dea = cc.dea_from_de_table(DE_ALL.rename(columns={"celltype": COL}), A, P, ct_col=COL)
print("cell types with DE:", dea[COL].nunique(), sorted(dea[COL].unique()))
f_dlr = OUT / "liana_de_based_ccc.csv.gz"; t = time.time()
if f_dlr.exists():
    DLR = pd.read_csv(f_dlr)
else:
    sub = A[A.obs[COL].astype(str).isin(dea[COL].unique())].copy(); cc._cat(sub, COL)
    DLR = li.multi.df_to_lr(sub, dea_df=dea, groupby=COL, stat_keys=["stat", "logFC", "padj"], use_raw=False, layer="lognorm", resource=RES,
                            expr_prop=P["expr_prop"], min_cells=P["min_cells"], complex_col="stat", verbose=False); del sub
    if "interaction_stat" not in DLR: DLR["interaction_stat"] = (DLR.ligand_stat + DLR.receptor_stat) / 2
    anysig = np.minimum(DLR.ligand_padj, DLR.receptor_padj) < P["de_padj"]
    up = (DLR.ligand_stat > 0) & (DLR.receptor_stat > 0); dn = (DLR.ligand_stat < 0) & (DLR.receptor_stat < 0)
    DLR["class"] = np.select([up & anysig, dn & anysig], ["Up in IPF", "Down in IPF"], "n.s.")
    DLR = DLR.sort_values("interaction_stat", ascending=False); DLR.to_csv(f_dlr, index=False)
DLR = flag_custom(DLR); TIMES["de_based"] = time.time() - t
print(f"DE-based: {len(DLR):,} interactions ({TIMES['de_based'] / 60:.1f} min); classes {DLR['class'].value_counts().to_dict()}")

# %%
fig, axs = plt.subplots(1, 2, figsize=(22, 9))
cts_ = [c for c in A.obs[COL].cat.categories if c in set(DLR.source) | set(DLR.target)]
for ax, cl, cm in zip(axs, ["Up in IPF", "Down in IPF"], ["Reds", "Blues"]):
    m = DLR[DLR["class"] == cl].groupby(["source", "target"]).size().unstack(fill_value=0).reindex(index=cts_, columns=cts_, fill_value=0)
    sns.heatmap(m, ax=ax, cmap=cm, cbar_kws={"shrink": 0.5}, xticklabels=True, yticklabels=True); ax.tick_params(labelsize=7)
    ax.set_title(f"{cl}: LR interactions per sender x receiver", loc="left", fontsize=11); ax.set_xlabel("receiver"); ax.set_ylabel("sender")
    for lab in ax.get_xticklabels() + ax.get_yticklabels():
        if lab.get_text() in PROG: lab.set_color(PAL[lab.get_text()]); lab.set_fontweight("bold")
fig.tight_layout()
fig_show(fig, "ccc_de_based_counts", f"DE-based differential CCC: number of LR interactions up (left) and down (right) in IPF per sender x receiver (both ligand and receptor stat in the same direction, min padj < 0.05; patient-level pseudobulk DE; {NOTE}).")

# %%
items = []                                                   # JS-free drop-down: one tile plot per role
for role_, kw in [("sender", dict(source_labels=[c for c in PROG if c in set(DLR.source)])), ("receiver", dict(target_labels=[c for c in PROG if c in set(DLR.target)]))]:
    d = DLR[DLR["source" if role_ == "sender" else "target"].isin(PROG)]
    fig = li.pl.tileplot(liana_res=d[d["class"] != "n.s."] if (d["class"] != "n.s.").sum() >= 5 else d, fill="expr", label="padj",
                         label_fun=lambda x: "*" if x < 0.05 else np.nan, top_n=25, orderby="interaction_stat", orderby_ascending=False,
                         source_title="Ligand", target_title="Receptor", figure_size=(14, 9), **kw)
    gg_save(fig + theme_crick() + __import__("plotnine").theme(axis_text_x=__import__("plotnine").element_text(rotation=90, size=7)), f"ccc_de_tile_programme_as_{role_}", width=14, height=9)
    items.append(dict(label=f"programme states as {role_}s", base=f"ccc_de_tile_programme_as_{role_}",
                      text=f"Top 25 DE-based interactions (by interaction_stat) with the programme states as {role_}s: fill = mean expression, * = DE padj < 0.05 for that gene in that cell type ({NOTE})."))
show(rn_dropdown_figures("ccc_de_tiles", items, prompt="Select role:"))

# %% [markdown]
# ### What is specific to the programme states?
# For each LR interaction with a programme state as **sender** (or receiver), the same ligand-receptor pair and partner is looked up for the remaining
# `Fibroblast_Alveolar`, `Fibroblast_Adventitial` and `Fibroblast_Airway` (DE-based) and for `Fibroblast_Fibrotic` (consensus IPF only; no Control nuclei).
# **Programme-specific (DE)** = class Up in IPF for the programme state and not Up for any remaining fibroblast level with the same partner.

# %%
REST = ["Fibroblast_Alveolar", "Fibroblast_Adventitial", "Fibroblast_Airway"]
def specificity(side):
    other = "target" if side == "source" else "source"
    key_ = ["ligand_complex", "receptor_complex", other]
    d = DLR[DLR[side].isin(PROG)].copy()
    r = DLR[DLR[side].isin(REST)].copy()
    rw = r.pivot_table(index=key_, columns=side, values="interaction_stat", aggfunc="first").add_prefix("istat_")
    rc = r.pivot_table(index=key_, columns=side, values="class", aggfunc="first").add_prefix("class_")
    d = d.join(rw, on=key_).join(rc, on=key_)
    ccols = [c for c in d.columns if c.startswith("class_")]
    d["rest_any_up"] = (d[ccols] == "Up in IPF").any(axis=1) if ccols else False
    d["max_rest_istat"] = d[[c for c in d.columns if c.startswith("istat_")]].max(axis=1)
    d["delta_vs_rest"] = d.interaction_stat - d.max_rest_istat
    fib_ipf = LR[(LR.condition == "IPF") & (LR[side] == "Fibroblast_Fibrotic")].set_index(key_).magnitude_rank.rename("Fibrotic_IPF_magnitude_rank")
    d = d.join(fib_ipf, on=key_)
    d["programme_specific_up"] = (d["class"] == "Up in IPF") & ~d.rest_any_up
    return d.sort_values("interaction_stat", ascending=False)
SPEC = {s: specificity(s) for s in ["source", "target"]}
for s, d in SPEC.items():
    d.to_csv(OUT / f"programme_state_as_{'sender' if s == 'source' else 'receiver'}_specificity.csv.gz", index=False)
    print(f"programme as {s}: {len(d):,} interactions; Up in IPF {int((d['class'] == 'Up in IPF').sum())}; programme-specific Up {int(d.programme_specific_up.sum())}; by state",
          d[d.programme_specific_up].groupby(s).size().to_dict())
cols_ = ["source", "target", "ligand_complex", "receptor_complex", "ligand_stat", "receptor_stat", "ligand_padj", "receptor_padj", "interaction_stat", "max_rest_istat", "delta_vs_rest", "Fibrotic_IPF_magnitude_rank", "custom_pair"]
TOPS = pd.concat([SPEC[s][SPEC[s].programme_specific_up].groupby(s).head(15).assign(programme_role="sender" if s == "source" else "receiver") for s in SPEC])[["programme_role"] + cols_]
TOPS.to_csv(OUT / "programme_specific_up_top.csv", index=False)
table_show(TOPS.round(3), "ccc_programme_specific_up", f"Top 15 programme-specific interactions up in IPF per programme state and role: Up in IPF for the programme state (DE-based, patient-level) and not Up for the remaining alveolar/adventitial/airway fibroblasts with the same partner; max_rest_istat = best interaction_stat of the remaining fibroblast levels; Fibrotic_IPF_magnitude_rank = consensus rank of the same interaction from Fibroblast_Fibrotic in IPF ({NOTE}).")

# %% [markdown]
# ### Literature candidate axes
# Every resource pair of the candidate axes involving a programme state, with consensus magnitude rank in Control and IPF and the DE-based class.

# %%
AX_ROWS = []
for a, (L_, R_) in AXES.items():
    for s in ["source", "target"]:
        d = LR[LR[s].isin(PROG) & LR.ligand_complex.str.split("_").apply(lambda x: any(g in L_ for g in x)) &
               LR.receptor_complex.str.split("_").apply(lambda x: any(g in R_ for g in x))]
        if d.empty: continue
        w = d.pivot_table(index=["source", "target", "ligand_complex", "receptor_complex"], columns="condition", values="magnitude_rank", aggfunc="first").add_prefix("magrank_").reset_index()
        w = w.merge(DLR[["source", "target", "ligand_complex", "receptor_complex", "interaction_stat", "class"]], how="left", on=["source", "target", "ligand_complex", "receptor_complex"])
        AX_ROWS.append(w.assign(axis=a, programme_role="sender" if s == "source" else "receiver"))
AXT = pd.concat(AX_ROWS, ignore_index=True) if AX_ROWS else pd.DataFrame()
AXT["best_magrank"] = AXT[[c for c in AXT.columns if c.startswith("magrank_")]].min(axis=1)
AXT = flag_custom(AXT).sort_values(["axis", "best_magrank"])
AXT.to_csv(OUT / "candidate_axes_programme_states.csv.gz", index=False)
AXS = AXT.groupby(["axis", "programme_role"]).agg(n_pairs=("ligand_complex", "size"), n_present_IPF=("magrank_IPF", lambda x: int((x <= 0.05).sum())),
                                                 n_present_Control=("magrank_Control", lambda x: int((x <= 0.05).sum())),
                                                 n_up_IPF=("class", lambda x: int((x == "Up in IPF").sum())), n_down_IPF=("class", lambda x: int((x == "Down in IPF").sum()))).reset_index()
print(AXS.to_string(index=False))
table_show(AXS, "ccc_candidate_axes_summary", f"Literature candidate axes with a programme state as sender or receiver: LR rows that pass expr_prop 0.1, rows with consensus magnitude_rank <= 0.05 per condition, rows Up / Down in IPF (DE-based) ({NOTE}).")
table_show(AXT[AXT.best_magrank <= 0.05].head(200).round(4), "ccc_candidate_axes_detail", f"Candidate-axis interactions with a programme state (best consensus magnitude_rank <= 0.05), sorted by axis and rank ({NOTE}).")

# %% [markdown]
# ## 4. Tensor-cell2cell across the 54 cores
# Per-core consensus scores (`rank_aggregate.by_sample`, `n_perms=None`, `return_all_lrs=True`) are cached in `ccc/liana_by_sample.csv.gz`. Tensor cell types: >= 5
# nuclei in >= 50 % of the cores (module rule) **plus the two programme states, forced in** (they are the subject of this chapter; their per-core slices are more
# often missing, which the masked decomposition handles). The covariate of the module (`meta_Dataset`) is constant here (one study), so the factor test has **no
# covariate**; because cores are nested in patients, loadings are additionally averaged per patient and tested with Mann-Whitney (primary), and correlated with
# the core's microCT fibrosis score (Spearman, cores).
#
# **Restart-proof compute (sandbox):** the per-core scores are produced by `ccc/by_sample_parallel.py` (one `li.mt.rank_aggregate` per core, identical parameters to
# `rank_aggregate.by_sample`, 16 workers, cached per core) and the tensor, elbow (one run per rank, cached per rank) and factorisation by
# `ccc/tensor_c2c_cached.py` (same rules as the module script `ccc_liana.py`). This chapter reads their caches; it recomputes only if they are missing.

# %%
t = time.time()
cache = Path(P["tensor_by_sample_cache"])
if cache.exists():
    BS = pd.read_csv(cache)
else:
    B = A.copy(); cc._cat(B, COL); cc._cat(B, "sampleName")
    li.mt.rank_aggregate.by_sample(B, groupby=COL, sample_key="sampleName", resource=RES, expr_prop=P["expr_prop"], min_cells=P["min_cells"], use_raw=False,
                                   layer="lognorm", n_perms=None, return_all_lrs=True, verbose=False)
    BS = B.uns["liana_res"]; BS.to_csv(cache, index=False); del B
TIMES["by_sample"] = time.time() - t
tct, frac = cc.tensor_celltypes(A.obs, P)
TCT = list(dict.fromkeys(tct + PROG))
excl = frac[~frac.index.isin(TCT)]
print(f"by_sample: {len(BS):,} rows ({TIMES['by_sample'] / 60:.1f} min); tensor cell types {len(TCT)} (forced in: {[c for c in PROG if c not in tct]}, their core fraction: {frac[PROG].round(2).to_dict()})")
print("excluded (fraction of cores with >= 5 nuclei):", excl.round(2).to_dict())

# %%
f_tens = OUT / "tensor_factors.pkl"
ctxcols = ["sampleName", "sample_group", "Subject.ID", "fibrosis_grade", "fibrosis_score"]
CTX = A.obs[ctxcols].drop_duplicates("sampleName").set_index("sampleName")
t = time.time()
if f_tens.exists():
    TF = pd.read_pickle(f_tens); RANK, ERR, RULE, F = TF["rank"], TF["err"], TF["rule"], TF["F"]
else:
    bs = BS[BS.source.isin(TCT) & BS.target.isin(TCT)].copy()
    tensor = li.multi.to_tensor_c2c(liana_res=bs, sample_key="sampleName", score_key=P["tensor_score"], how=P["tensor_how"])
    print("tensor shape:", tensor.tensor.shape)
    RANK, ERR, RULE = cc.select_rank(tensor, P["tensor_upper_rank"])
    F = cc.factorise(tensor, RANK, P["tensor_runs"])
    pd.to_pickle(dict(rank=RANK, err=ERR, rule=RULE, F=F, shape=tensor.tensor.shape), f_tens)
TIMES["tensor"] = time.time() - t
print(f"rank {RANK} ({RULE}); errors {np.round(ERR, 4).tolist()} ({TIMES['tensor'] / 60:.1f} min)")
for k, v in F.items(): v.to_csv(OUT / f"tensor_factors_{k}.csv")

# %%
fig, ax = plt.subplots(figsize=(6, 4)); ax.plot(np.arange(1, len(ERR) + 1), ERR, "o-", color="#3264B9"); ax.axvline(RANK, ls="--", color="#C0392B")
ax.set_xlabel("rank"); ax.set_ylabel("normalised reconstruction error"); ax.set_title(f"Tensor-cell2cell rank selection: rank {RANK} ({RULE})", loc="left", fontsize=11)
fig_show(fig, "ccc_tensor_elbow", f"Elbow of the non-negative CP reconstruction error (ranks 1-{P['tensor_upper_rank']}, one run each); dashed = selected rank ({NOTE}).")

# %%
Fs = F["samples"]; L = Fs.join(CTX)
rows = []
for f in Fs.columns:
    a, b = L.loc[L.sample_group == "IPF", f], L.loc[L.sample_group == "Control", f]
    subj = L.groupby("Subject.ID").agg(v=(f, "mean"), g=("sample_group", "first"))
    import statsmodels.formula.api as smf
    fit = smf.ols(f"Q('{f}') ~ C(sample_group, Treatment('Control'))", data=L).fit()
    rows.append(dict(factor=f, median_IPF_core=a.median(), median_Control_core=b.median(), core_mw_p=stats.mannwhitneyu(a, b).pvalue,
                     core_lm_coef=fit.params.iloc[1], core_lm_p=fit.pvalues.iloc[1],
                     subject_mw_p=stats.mannwhitneyu(subj.v[subj.g == "IPF"], subj.v[subj.g == "Control"]).pvalue,
                     subject_n=f"{(subj.g == 'IPF').sum()} IPF / {(subj.g == 'Control').sum()} Control",
                     rho_fibrosis_score=stats.spearmanr(L[f], L.fibrosis_score, nan_policy="omit")[0], rho_p=stats.spearmanr(L[f], L.fibrosis_score, nan_policy="omit")[1]))
TT = pd.DataFrame(rows)
for c in ["core_mw_p", "core_lm_p", "subject_mw_p", "rho_p"]: TT[c.replace("_p", "_padj")] = multipletests(TT[c], method="fdr_bh")[1]
SND, RCV = F["sender"], F["receiver"]
for f in Fs.columns:
    TT.loc[TT.factor == f, "HAS1prog_sender_rank"] = int(SND[f].rank(ascending=False)[HP]); TT.loc[TT.factor == f, "HAS1prog_receiver_rank"] = int(RCV[f].rank(ascending=False)[HP])
    TT.loc[TT.factor == f, "PLIN2prog_sender_rank"] = int(SND[f].rank(ascending=False)[PP]); TT.loc[TT.factor == f, "PLIN2prog_receiver_rank"] = int(RCV[f].rank(ascending=False)[PP])
    TT.loc[TT.factor == f, "top_senders"] = ", ".join(SND[f].nlargest(4).index); TT.loc[TT.factor == f, "top_receivers"] = ", ".join(RCV[f].nlargest(4).index)
    TT.loc[TT.factor == f, "top_LR"] = ", ".join(F["lr"][f].nlargest(8).index)
TT.to_csv(OUT / "tensor_factor_tests.csv", index=False)
table_show(TT.round(4), "ccc_tensor_factor_tests", f"Tensor-cell2cell factors: core-level IPF vs Control (Mann-Whitney and OLS, no covariate: one study), patient-level Mann-Whitney on patient-mean loadings (primary; cores nested in patients), Spearman with the core microCT fibrosis score; BH over factors; rank of each programme state among {len(TCT)} tensor cell types as sender / receiver; top senders, receivers and LR pairs ({NOTE}).")
print(TT[["factor", "subject_mw_p", "subject_mw_padj", "core_lm_padj", "rho_fibrosis_score", "rho_padj", "HAS1prog_sender_rank", "HAS1prog_receiver_rank", "PLIN2prog_sender_rank", "PLIN2prog_receiver_rank"]].round(4).to_string(index=False))

# %%
GRADES = ["Control", "Mild", "Intermediate", "Advanced"]
GCOL = A.obs.drop_duplicates("fibrosis_grade").set_index("fibrosis_grade").fibrosis_grade_color.astype(str).to_dict()
nf = len(Fs.columns); fig, axs = plt.subplots(1, nf, figsize=(2.6 * nf, 4), sharey=True)
axs = np.atleast_1d(axs)
for ax, f in zip(axs, Fs.columns):
    d = L.assign(g=pd.Categorical(L.fibrosis_grade.astype(str), GRADES))
    sns.boxplot(data=d, x="g", y=f, ax=ax, palette=GCOL, showfliers=False, linewidth=0.8); sns.stripplot(data=d, x="g", y=f, ax=ax, color="#333333", size=3)
    r_ = TT.set_index("factor").loc[f]; ax.set_title(f"{f}\npatient padj {r_.subject_mw_padj:.2g}\nrho {r_.rho_fibrosis_score:.2f}", loc="left", fontsize=9)
    ax.set_xlabel(""); ax.set_ylabel("core loading" if ax is axs[0] else ""); ax.tick_params(axis="x", rotation=60, labelsize=8)
fig.tight_layout()
fig_show(fig, "ccc_tensor_sample_loadings", f"Tensor-cell2cell core loadings by microCT fibrosis grade (fibrosis_grade_color); titles: patient-level Mann-Whitney padj (IPF vs Control) and Spearman rho with the fibrosis score ({NOTE}).")

# %%
fig, axs = plt.subplots(1, 2, figsize=(4 + 0.9 * nf * 2, 9))
for ax, (nm, M_) in zip(axs, [("sender", SND), ("receiver", RCV)]):
    M_ = M_.loc[[c for c in A.obs[COL].cat.categories if c in M_.index]]
    sns.heatmap(M_, ax=ax, cmap="Blues", cbar_kws={"shrink": 0.4, "label": "loading"}, yticklabels=True); ax.tick_params(labelsize=7)
    ax.set_title(f"{nm} loadings", loc="left", fontsize=11)
    for lab in ax.get_yticklabels():
        if lab.get_text() in PROG: lab.set_color(PAL[lab.get_text()]); lab.set_fontweight("bold")
fig.tight_layout()
fig_show(fig, "ccc_tensor_sender_receiver", f"Tensor-cell2cell sender and receiver loadings of the {len(TCT)} tensor cell types; programme states in bold ({NOTE}).")

# %%
topLR = pd.concat([F["lr"][f].nlargest(12).rename("loading").reset_index().rename(columns={"index": "lr"}).assign(factor=f) for f in Fs.columns])
topLR.to_csv(OUT / "tensor_factor_top_lr.csv", index=False)
fig, axs = plt.subplots(1, nf, figsize=(3.2 * nf, 4.5))
for ax, f in zip(np.atleast_1d(axs), Fs.columns):
    d = topLR[topLR.factor == f].iloc[::-1]; ax.barh(d.lr, d.loading, color="#3264B9"); ax.set_title(f, loc="left", fontsize=10); ax.tick_params(axis="y", labelsize=7)
fig.tight_layout()
fig_show(fig, "ccc_tensor_top_lr", f"Top 12 LR pairs per Tensor-cell2cell factor (LR loadings; {NOTE}).")

# %%
_now = hashlib.md5(open(OBJ, "rb").read()).hexdigest() if True else None
_lab = ad.read_h5ad(OBJ, backed="r").obs[COL].astype(str).reindex(A.obs_names)
_same = bool((_lab.values == A.obs[COL].astype(str).values).all())
print(f"project object read only by this chapter; md5 at start {MD5_0}, now {_now} ({'unchanged' if _now == MD5_0 else 'rewritten by another notebook during the run'}); {COL} identical cell by cell: {_same}")
assert _same, "annotation column changed during the run - re-run the chapter"
TIMES["total"] = time.time() - T0
json.dump({k: round(v, 1) for k, v in TIMES.items()}, open(OUT / "runtime_08_ccc_liana.json", "w"), indent=1)
print("run times (s):", {k: round(v, 1) for k, v in TIMES.items()})
