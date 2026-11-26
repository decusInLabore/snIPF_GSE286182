# title: Detectability audit and nucleus-aware signatures
# %% [markdown]
# # Detectability of HAS1-high and PLIN2+ fibroblast markers in nuclei
#
# Single-nucleus RNA-seq captures nuclear (often intronic, unspliced) RNA. Short, highly spliced cytoplasmic transcripts such as **HAS1, PLIN2, LUM or PDGFRA** are
# detected in few nuclei, whereas long genes with many introns (**NEGR1, SCN7A, ITGA8**) are detected well. Marker lists from whole-cell scRNA-seq therefore cannot
# be transferred one to one. This chapter measures, for every candidate gene, how often and how strongly it is detected in the project fibroblasts, how much of its signal
# could be ambient RNA from macrophages and AT2 cells, and builds **nucleus-aware signatures** (`HAS1hi_sn`, `PLIN2fib_sn`) from the reference genes of chapter 01 that pass these checks.
#
# | quantity | definition |
# |---|---|
# | candidates | user marker table, literature candidate list, GSE135893 consensus DE genes (chapter 01) |
# | detection | % nuclei with a decontX-corrected count >= 0.5 (`decontX_counts`; raw `counts` > 0 is reported as well), per fibroblast type x `sample_group` |
# | expression | mean log1p(CP10k) of `decontX_counts` per group |
# | subjects | subjects (of 19) with >= 1 detecting fibroblast nucleus, and with detection >= 5 %, among subjects with >= 10 fibroblast nuclei |
# | ambient risk | (a) **retained fraction** = decontX / raw counts summed over fibroblasts (low = counts were assigned to ambient RNA); (b) **ambient ratio** = highest mean CP10k in Mac / MacAlveolar / MacProfibrotic / ATII divided by the mean CP10k in fibroblasts |
# | capture | project fibroblast detection divided by detection in the GSE135893 fibroblasts (scRNA-seq) |
#
# Signature rules (recorded in `design/HAS1_PLIN2_fib_signatures.yaml`): consensus reference genes (chapter 01) that are detected in **>= 5 % of the project fibroblasts**
# (all four fibroblast types pooled), keep **>= 60 % of their counts after decontX** and are **not more than 1.5-fold higher in macrophages / AT2 cells** than in fibroblasts;
# ranked by reference log2 fold change; 15 to 30 genes per set. If fewer than 15 consensus genes pass, the set is filled up to 15 from the chapter-01 **support tier** (cell-level significant,
# edgeR same direction but not significant; ranked by cell-level log2FC; flagged), and only then is the detection threshold relaxed to 3 %. Genes positive in both signatures are removed from both.
# A **table-only** version (user marker table as given) is kept for comparison.
# The project object is read only: no column is written to the h5ad in this phase.
#
# ::: {.callout-important title="Key framing (geosketch pilot)"}
# Discrete **HAS1-high / PLIN2+ fibroblasts** (Habermann et al. 2020) are **not resolvable** in these single-nucleus data: HAS1 is detected in 0.05 % of
# fibroblast nuclei, PLIN2 is partly ambient, no nucleus passes all three evidence lines (0 consensus nuclei) and the reference HAS1-high population comes from
# one donor. The annotation `cta_celltypes_including_HAS1_and_PLIN2_Fibs` carries the top-decile reference-**programme** states `HAS1prog_high_Fibroblast` and
# `PLIN2prog_high_Fibroblast` (analyst decision 2026-11-25), not the published cell types.
# :::

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Check ambient RNA before using a marker: genes highly expressed in abundant cell types (macrophages, AT2 cells) leak into every droplet and give false positives in other cell types.
# - Gene-set scores in sparse nuclear data need genes that are actually detected; report how many signature genes a nucleus carries, not only the score.
#
# Further reading: [Ambient RNA removal](https://www.sc-best-practices.org/preprocessing_visualization/quality_control.html#ambient-rna-correction){target="_blank"} · [Gene-set scoring](https://www.sc-best-practices.org/conditions/gsea_pathway.html){target="_blank"}
# :::
# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("02_detectability_audit.ipynb")
import time, warnings, yaml, datetime
import scipy.sparse as sp, scanpy as sc, anndata as ad
import matplotlib.pyplot as plt, seaborn as sns
from scipy import stats
warnings.filterwarnings("ignore")
T0 = time.time()
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = object_note(adata, use_gs)
MOD = WORK / "06_has1_plin2_fibroblasts"; REFO = MOD / "reference_GSE135893"
OUT = MOD / ("geosketch" if use_gs else "full"); OUT.mkdir(parents=True, exist_ok=True)
SIG_YAML = DESIGN_YAML.parent / "HAS1_PLIN2_fib_signatures.yaml"
FIB = ["Fibroblast_Alveolar", "Fibroblast_Adventitial", "Fibroblast_Airway", "Fibroblast_Fibrotic"]
OUTG = ["Pericyte_Alveolar", "SMC_Vascular", "SMC_Airway"]
AMB = ["Mac", "MacAlveolar", "MacProfibrotic", "ATII"]
GROUPS = ["Control", "IPF"]
DET_DX = 0.5                     # decontX counts are fractional: a nucleus 'detects' a gene with a corrected count >= 0.5
MIN_DET, MIN_DET_RELAX, MIN_RET, MAX_AMB = 5.0, 3.0, 0.6, 1.5
NMIN, NMAX = 15, 30
TABLE = {   # analyst's marker table (positive / negative)
    "HAS1hi_table":    {"positive": ["LUM", "PDGFRA", "HAS1", "TWIST1", "TWIST2", "CD44", "COL1A1", "CXCL14", "VCAN"], "negative": ["PLIN2"]},
    "PLIN2fib_table":  {"positive": ["LUM", "PDGFRA", "PLIN2", "PPARG", "LPL", "FABP4", "ADIPOQ", "CIDEC", "CIDEA"], "negative": ["ACTA2", "COL1A1", "TAGLN"]},
    "Myofibroblast_table": {"positive": ["LUM", "PDGFRA", "ACTA2", "MYLK"], "negative": []},
    "CTHRC1fib_table": {"positive": ["CTHRC1", "COL1A1", "ACTA2", "ASPN", "POSTN", "ADAM12", "TGFB1"], "negative": []},
    "Fibroblast_table": {"positive": ["LUM", "PDGFRA"], "negative": []}}
LIT_HAS1 = "HAS1 HAS2 HAS3 FBN1 TWIST1 TWIST2 CD44 COL1A1 COL1A2 COL3A1 CXCL14 VCAN SFRP2 PI16 MFAP5 DPT SCARA5 PRG4 MSLN WT1 UPK3B CTHRC1 POSTN ASPN TNC FAP ACTA2 TAGLN MYLK".split()
LIT_PLIN2 = "PLIN2 PPARG LPL FABP4 FABP5 ADIPOQ CIDEC CIDEA TCF21 FGF10 APOE LIMCH1 INMT G0S2 CES1 LIPA ANGPTL4 CD36 GPAM DGAT2 PLIN1 PLIN4 NPNT ITGA8 SCN7A NEGR1".split()
ref = {nm: pd.read_csv(REFO / f"reference_DE_{nm}_consensus.csv", index_col=0) for nm in ("HAS1", "PLIN2")}
print({nm: t.direction.value_counts().to_dict() for nm, t in ref.items()})

# %% [markdown]
# ## Per-gene detection and expression in the project
#
# Computed for all genes on the decontX-corrected counts, per cell type of interest (fibroblast types, mural outgroup, ambient sources) and `sample_group`.

# %%
raw = adata.layers["counts"].tocsr(); dx = adata.layers["decontX_counts"].tocsr()
lib = np.asarray(dx.sum(1)).ravel(); lib[lib == 0] = 1
ln = (sp.diags(1e4 / lib) @ dx).tocsr(); cp = ln.copy(); ln.data = np.log1p(ln.data)
ct = adata.obs.clusterName.astype(str).values; grp = adata.obs.sample_group.astype(str).values
subj = adata.obs["Subject.ID"].astype(str).values
genes = adata.var_names
def colmean(M, idx): return np.asarray(M[idx].mean(0)).ravel() if idx.sum() else np.full(M.shape[1], np.nan)
def detfrac(M, idx, thr): return 100 * np.asarray((M[idx] >= thr).mean(0)).ravel() if idx.sum() else np.full(M.shape[1], np.nan)
is_fib = np.isin(ct, FIB)
G = pd.DataFrame(index=genes)
G["fib_pct_dx"] = detfrac(dx, is_fib, DET_DX); G["fib_pct_raw"] = detfrac(raw, is_fib, 1)
G["fib_mean_ln"] = colmean(ln, is_fib); G["fib_cp10k"] = colmean(cp, is_fib)
for g_ in GROUPS:
    s = is_fib & (grp == g_); G[f"fib_pct_dx_{g_}"] = detfrac(dx, s, DET_DX)
long = []
for c_ in FIB + OUTG + AMB:
    for g_ in GROUPS + ["all"]:
        s = (ct == c_) & ((grp == g_) if g_ != "all" else True)
        if s.sum() == 0: continue
        long.append(pd.DataFrame({"gene": genes, "celltype": c_, "sample_group": g_, "n_nuclei": int(s.sum()),
                                  "pct_detected_decontX": detfrac(dx, s, DET_DX), "pct_detected_raw": detfrac(raw, s, 1),
                                  "mean_lognorm_decontX": colmean(ln, s), "mean_cp10k_decontX": colmean(cp, s)}))
long = pd.concat(long, ignore_index=True)
sum_raw_f = np.asarray(raw[is_fib].sum(0)).ravel(); sum_dx_f = np.asarray(dx[is_fib].sum(0)).ravel()
G["fib_retained_frac"] = np.where(sum_raw_f > 0, sum_dx_f / np.maximum(sum_raw_f, 1e-9), np.nan)
amb_cp = pd.DataFrame({c_: colmean(cp, ct == c_) for c_ in AMB}, index=genes)
G["ambient_max_cp10k"] = amb_cp.max(1); G["ambient_max_source"] = amb_cp.idxmax(1)
G["ambient_ratio"] = G.ambient_max_cp10k / G.fib_cp10k.replace(0, np.nan)
G["outgroup_pct_dx"] = detfrac(dx, np.isin(ct, OUTG), DET_DX)
# subjects
fib_sub = pd.Series(subj[is_fib]).value_counts(); ok_sub = fib_sub[fib_sub >= 10].index
sub_pct = pd.DataFrame({s_: detfrac(dx, is_fib & (subj == s_), DET_DX) for s_ in ok_sub}, index=genes)
G["n_subjects_eval"] = len(ok_sub); G["n_subjects_detected"] = (sub_pct > 0).sum(1); G["n_subjects_ge5pct"] = (sub_pct >= 5).sum(1)
sub_grp = adata.obs.drop_duplicates("Subject.ID").set_index("Subject.ID").sample_group.astype(str)
for g_ in GROUPS:
    cols = [s_ for s_ in ok_sub if sub_grp.get(s_) == g_]; G[f"n_subjects_detected_{g_}"] = (sub_pct[cols] > 0).sum(1); G[f"n_subjects_eval_{g_}"] = len(cols)
print(f"fibroblast nuclei: {int(is_fib.sum()):,} ({NOTE}); subjects with >= 10 fibroblast nuclei: {len(ok_sub)} ({sub_grp.reindex(ok_sub).value_counts().to_dict()})")
print(f"genes detected (decontX) in >= 5 % of fibroblast nuclei: {int((G.fib_pct_dx >= 5).sum()):,} of {len(G):,}")

# %% [markdown]
# ## Reference detection and capture ratio
#
# Detection in the GSE135893 cell types (scRNA-seq, chapter 01) is added, including the reference macrophages and AT2 cells, so that whole-cell and nuclear detection can be compared gene by gene.

# %%
rs = pd.read_csv(REFO / "GSE135893_celltype_gene_summary.csv.gz")
rp = rs.pivot_table(index="gene", columns="celltype", values="pct_detected")
rc = rs.pivot_table(index="gene", columns="celltype", values="mean_cp10k")
ref_fib = ["HAS1 High Fibroblasts", "PLIN2+ Fibroblasts", "Fibroblasts", "Myofibroblasts"]
ref_mac = [c_ for c_ in rp.columns if "macrophage" in c_.lower()]; ref_at2 = [c_ for c_ in rp.columns if c_.upper() == "AT2"]
print("reference macrophage types:", ref_mac, "| AT2:", ref_at2)
R = pd.DataFrame(index=genes)
for c_ in ref_fib + ref_mac + ref_at2: R[f"ref_pct_{safe(c_)}"] = rp[c_].reindex(genes)
n_ref = rs.drop_duplicates("celltype").set_index("celltype").n_cells
R["ref_fib_pct"] = (rp[ref_fib].reindex(genes) * n_ref[ref_fib].values).sum(1) / n_ref[ref_fib].sum()
R["ref_mac_at2_max_cp10k"] = rc[ref_mac + ref_at2].reindex(genes).max(1); R["ref_fib_cp10k"] = (rc[ref_fib].reindex(genes) * n_ref[ref_fib].values).sum(1) / n_ref[ref_fib].sum()
G = G.join(R); G["capture_ratio"] = G.fib_pct_dx / G.ref_fib_pct.replace(0, np.nan)
G.to_csv(OUT / "all_genes_fibroblast_detection.csv.gz", float_format="%.4g")

# %% [markdown]
# ## Candidate audit table
#
# One row per candidate gene: source flags, reference DE statistics, project detection per fibroblast type x group, subjects, ambient risk and capture ratio.

# %%
cand = {}
def add(gs, tag):
    for g in gs: cand.setdefault(g, set()).add(tag)
for k, v in TABLE.items(): add(v["positive"], f"{k}_pos"); add(v["negative"], f"{k}_neg")
add(LIT_HAS1, "literature_HAS1"); add(LIT_PLIN2, "literature_PLIN2")
for nm, t in ref.items():
    add(t[t.direction == "up"].index, f"refDE_{nm}_up"); add(t[t.direction == "down"].index, f"refDE_{nm}_down")
    add(t[t.direction_support == "up"].index, f"refSupport_{nm}_up"); add(t[t.direction_support == "down"].index, f"refSupport_{nm}_down")
A = pd.DataFrame({"gene": list(cand), "sources": [";".join(sorted(cand[g])) for g in cand]}).set_index("gene")
A["in_project"] = A.index.isin(genes)
for nm, t in ref.items():
    A[f"ref_{nm}_log2FC"] = t.logFC.reindex(A.index); A[f"ref_{nm}_FDR"] = t.FDR.reindex(A.index); A[f"ref_{nm}_direction"] = t.direction.reindex(A.index)
    A[f"ref_{nm}_log2FC_cell"] = t.log2FC_w.reindex(A.index); A[f"ref_{nm}_direction_support"] = t.direction_support.reindex(A.index)
wide = long[long.celltype.isin(FIB) & long.sample_group.isin(GROUPS)].pivot_table(index="gene", columns=["celltype", "sample_group"], values=["pct_detected_decontX", "mean_lognorm_decontX"])
wide.columns = [f"{c_}_{g_}_{'pct' if v.startswith('pct') else 'meanln'}" for v, c_, g_ in wide.columns]
A = A.join(G).join(wide)
amb_long = long[long.celltype.isin(AMB) & (long.sample_group == "all")].pivot_table(index="gene", columns="celltype", values="pct_detected_decontX")
amb_long.columns = [f"{c_}_pct" for c_ in amb_long.columns]; A = A.join(amb_long)
A["ambient_flag"] = np.where((A.ambient_ratio > MAX_AMB) | (A.fib_retained_frac < MIN_RET), "high", np.where(A.ambient_ratio > 0.5, "moderate", "low"))
A.loc[~A.in_project, "ambient_flag"] = "not_in_project"
A["detectable_5pct"] = A.fib_pct_dx >= MIN_DET
A = A.sort_values("fib_pct_dx", ascending=False)
A.reset_index().to_csv(OUT / "marker_detectability.csv", index=False, float_format="%.4g")
long[long.gene.isin(A.index)].to_csv(OUT / "marker_detectability_long.csv", index=False, float_format="%.4g")
sub_pct.reindex(A.index).dropna(how="all").to_csv(OUT / "marker_detectability_by_subject.csv", float_format="%.3g")
print(f"audit: {len(A)} candidate genes ({int(A.in_project.sum())} in the project); detectable (>= {MIN_DET:g} % fibroblast nuclei): {int(A.detectable_5pct.sum())}")
key = ["sources", "fib_pct_dx", "fib_pct_raw", "fib_pct_dx_Control", "fib_pct_dx_IPF", "n_subjects_detected", "n_subjects_ge5pct", "fib_retained_frac", "ambient_ratio", "ambient_max_source", "ref_fib_pct", "capture_ratio", "ambient_flag"]
user_lit = [g for g in A.index if any(s.startswith(("HAS1hi_table", "PLIN2fib_table", "Myofibroblast_table", "CTHRC1fib_table", "Fibroblast_table", "literature")) for s in cand[g])]
show(rn_tables_init())
table_show(A.loc[user_lit, key].reset_index().round(3), "detectability_table_literature", f"Detectability of the user-table and literature candidates in project fibroblasts ({NOTE}): % nuclei detected (decontX >= 0.5 and raw > 0), subjects detected, decontX retained fraction, ambient ratio (Mac/ATII vs fibroblasts) and capture vs GSE135893 scRNA-seq.")
print(A.loc[[g for g in ["HAS1", "PLIN2", "LUM", "PDGFRA", "COL1A1", "CD44", "VCAN", "PPARG", "LPL", "FABP4", "ADIPOQ", "CIDEC", "NEGR1", "SCN7A", "ITGA8"] if g in A.index],
            ["fib_pct_dx", "fib_pct_raw", "n_subjects_detected", "fib_retained_frac", "ambient_ratio", "ambient_max_source", "ref_fib_pct"]].round(2).to_string())

# %% [markdown]
# ## PLIN2 and ambient RNA
#
# PLIN2 (adipophilin) is a lipid-droplet gene expressed by alveolar macrophages and AT2 cells. Its detection per cell type, the share of all PLIN2 counts by source,
# the decontX retained fraction and the relation of PLIN2 detection in fibroblasts to the per-nucleus decontX contamination estimate.

# %%
gi = genes.get_loc("PLIN2")
pl = pd.DataFrame({"celltype": ct, "group": grp, "raw": raw[:, gi].toarray().ravel(), "dx": dx[:, gi].toarray().ravel(), "cp": cp[:, gi].toarray().ravel(),
                   "contam": adata.obs.decontX_contamination.astype(float).values})
plin2 = pl.groupby("celltype").agg(n_nuclei=("raw", "size"), pct_detected_raw=("raw", lambda x: 100 * (x > 0).mean()), pct_detected_decontX=("dx", lambda x: 100 * (x >= DET_DX).mean()),
                                   mean_cp10k_decontX=("cp", "mean"), sum_raw=("raw", "sum"), sum_decontX=("dx", "sum"), median_decontX_contamination=("contam", "median"))
plin2["retained_frac"] = plin2.sum_decontX / plin2.sum_raw.replace(0, np.nan)
plin2["share_of_all_PLIN2_raw_counts_pct"] = 100 * plin2.sum_raw / plin2.sum_raw.sum()
plin2 = plin2.sort_values("mean_cp10k_decontX", ascending=False); plin2.to_csv(OUT / "PLIN2_ambient_by_celltype.csv", float_format="%.4g")
fp = pl[np.isin(ct, FIB)].copy(); fp["contam_tertile"] = pd.qcut(fp.contam, 3, labels=["low", "mid", "high"])
pt = fp.groupby("contam_tertile").agg(n=("raw", "size"), median_contamination=("contam", "median"), pct_PLIN2_raw=("raw", lambda x: 100 * (x > 0).mean()), pct_PLIN2_decontX=("dx", lambda x: 100 * (x >= DET_DX).mean())).reset_index()
pt.to_csv(OUT / "PLIN2_fibroblast_by_contamination_tertile.csv", index=False)
sh_amb = plin2.loc[[c_ for c_ in AMB if c_ in plin2.index], "share_of_all_PLIN2_raw_counts_pct"].sum(); sh_fib = plin2.loc[[c_ for c_ in FIB if c_ in plin2.index], "share_of_all_PLIN2_raw_counts_pct"].sum()
print(f"PLIN2 raw counts in the {NOTE}: {sh_amb:.1f} % from Mac/MacAlveolar/MacProfibrotic/ATII, {sh_fib:.1f} % from the four fibroblast types")
print(plin2.loc[AMB + FIB + OUTG, ["n_nuclei", "pct_detected_raw", "pct_detected_decontX", "mean_cp10k_decontX", "retained_frac", "median_decontX_contamination"]].round(3).to_string())
print(pt.round(3).to_string(index=False))
table_show(plin2.reset_index().round(4), "PLIN2_ambient_by_celltype", f"PLIN2 per cell type ({NOTE}): detection (raw, decontX), mean CP10k after decontX, decontX retained fraction, share of all PLIN2 raw counts and median per-nucleus decontX contamination. The geosketch over-samples rare types, so shares are indicative.")
table_show(pt.round(3), "PLIN2_fib_contamination", "PLIN2 detection in fibroblast nuclei by tertile of the per-nucleus decontX contamination estimate.")

# %%
fig, axs = plt.subplots(1, 2, figsize=(12, 4.6))
top = plin2.head(20).iloc[::-1]
cols = ["#B2182B" if c_ in AMB else ("#2166AC" if c_ in FIB else ("#7F7F7F" if c_ in OUTG else "#C8C8C8")) for c_ in top.index]
axs[0].barh(top.index, top.mean_cp10k_decontX, color=cols); axs[0].set_xlabel("PLIN2 mean CP10k (decontX)")
axs[0].set_title("PLIN2 by cell type (top 20)", loc="left", fontsize=11)
for c_ in FIB:
    if c_ not in top.index: axs[0].text(0, 0, "")
sel = AMB + FIB + OUTG
axs[1].bar(range(len(sel)), plin2.loc[sel, "pct_detected_raw"], color="#C8C8C8", label="raw counts > 0")
axs[1].bar(range(len(sel)), plin2.loc[sel, "pct_detected_decontX"], color=["#B2182B"] * len(AMB) + ["#2166AC"] * len(FIB) + ["#7F7F7F"] * len(OUTG), label="decontX >= 0.5")
axs[1].set_xticks(range(len(sel))); axs[1].set_xticklabels(sel, rotation=60, ha="right", fontsize=8); axs[1].set_ylabel("% nuclei with PLIN2")
axs[1].legend(frameon=False, fontsize=8); axs[1].set_title("PLIN2 detection: ambient sources vs fibroblasts", loc="left", fontsize=11)
fig.tight_layout()
fig_show(fig, "PLIN2_ambient_by_celltype", f"PLIN2 in the project ({NOTE}). Left: mean decontX-corrected expression, top 20 cell types (red = macrophages / AT2, blue = fibroblasts, grey = mural outgroup). Right: % nuclei detecting PLIN2 before (grey) and after decontX.")

# %% [markdown]
# ## Nucleus-aware signatures
#
# Reference consensus genes (chapter 01) filtered by project detection and ambient risk, ranked by reference log2 fold change.

# %%
def pick(nm, direction, min_det, col="direction", rank="logFC"):
    t = ref[nm]; t = t[t[col] == direction]
    t = t[t.index.isin(genes) & ~t.index.str.match(r"^(MT-|RPL|RPS|MRPL|MRPS)")]
    d = G.reindex(t.index)
    ok = (d.fib_pct_dx >= min_det) & (d.fib_retained_frac >= MIN_RET) & ((d.ambient_ratio <= MAX_AMB) | d.ambient_ratio.isna())
    t = t[ok.values]
    t = t.sort_values(rank, ascending=(direction == "down"))
    return list(t.index)
SIG, LOG, TIER = {}, [], {}
for nm, sname in [("HAS1", "HAS1hi_sn"), ("PLIN2", "PLIN2fib_sn")]:
    SIG[sname] = {}
    for direction, key_ in [("up", "positive"), ("down", "negative")]:
        thr = MIN_DET; gl = pick(nm, direction, thr); sup = []
        if len(gl) < NMIN:          # fill from the support tier (cell-level significant, edgeR same direction), ranked by the cell-level log2FC
            sup = [g for g in pick(nm, direction, thr, "direction_support", "log2FC_w") if g not in gl][:NMIN - len(gl)]
        if len(gl) + len(sup) < NMIN:
            thr = MIN_DET_RELAX; gl = pick(nm, direction, thr)
            sup = [g for g in pick(nm, direction, thr, "direction_support", "log2FC_w") if g not in gl][:max(0, NMIN - len(gl))]
        for g in gl: TIER[(sname, g)] = "consensus"
        for g in sup: TIER[(sname, g)] = "support"
        SIG[sname][key_] = gl + sup
        LOG.append(dict(signature=sname, set=key_, candidates_consensus=int((ref[nm].direction == direction).sum()), candidates_support=int((ref[nm].direction_support == direction).sum()),
                        passing_consensus=len(gl), added_support=len(sup), detection_threshold_pct=thr))
both = set(SIG["HAS1hi_sn"]["positive"]) & set(SIG["PLIN2fib_sn"]["positive"])
for s_ in SIG:
    for k_ in SIG[s_]:
        SIG[s_][k_] = [g for g in SIG[s_][k_] if not (k_ == "positive" and g in both)][:NMAX]
for r_ in LOG: r_["final_n"] = len(SIG[r_["signature"]][r_["set"]])
log_df = pd.DataFrame(LOG); log_df["removed_shared_positive"] = len(both)
print(log_df.to_string(index=False)); print("shared positives removed:", sorted(both))
for s_ in SIG:
    for k_ in SIG[s_]: print(f"{s_} {k_} ({len(SIG[s_][k_])}): {', '.join(SIG[s_][k_])}")
table_show(log_df, "signature_selection", f"Selection of the nucleus-aware signatures: consensus reference genes per set, genes passing detection (>= threshold % of project fibroblast nuclei, {NOTE}), decontX retained fraction >= {MIN_RET} and ambient ratio <= {MAX_AMB}, final size (max {NMAX}).")

# %% [markdown]
# ## Signature behaviour in the project (read-only check)
#
# Scores (scanpy `score_genes`, decontX log-normalised expression; score = positive minus negative set) per nucleus; the number of positive-set genes detected per fibroblast nucleus;
# and **coherence**: mean pairwise Pearson correlation of the positive genes across per-core fibroblast pseudobulks (log CPM), compared with 200 random gene sets of the same size drawn from genes with >= 5 % detection.
# A coherent set (genes rise and fall together across cores) is what a varying amount of a real cell state would produce. Scores are kept in `workdir` only.

# %%
sets_eval = {"HAS1hi_sn": SIG["HAS1hi_sn"], "PLIN2fib_sn": SIG["PLIN2fib_sn"], "HAS1hi_table": TABLE["HAS1hi_table"], "PLIN2fib_table": TABLE["PLIN2fib_table"]}
sa = ad.AnnData(ln, obs=adata.obs[["clusterName", "sample_group", "Subject.ID", "sampleName"]].copy(), var=pd.DataFrame(index=genes))
scores = pd.DataFrame(index=adata.obs_names)
for s_, d_ in sets_eval.items():
    pos = [g for g in d_["positive"] if g in genes]; neg = [g for g in d_["negative"] if g in genes]
    sc.tl.score_genes(sa, pos, score_name="p", random_state=0); v = sa.obs.p.values.copy()
    if neg: sc.tl.score_genes(sa, neg, score_name="n", random_state=0); v = v - sa.obs.n.values
    scores[f"score_{s_}"] = v
    scores[f"ngenes_pos_{s_}"] = np.asarray((dx[:, [genes.get_loc(g) for g in pos]] >= DET_DX).sum(1)).ravel()
scores.to_csv(OUT / "signature_scores_preview.csv", float_format="%.4g")
so = scores.join(adata.obs[["clusterName", "sample_group", "Subject.ID"]].astype(str))
summ = []
for s_ in sets_eval:
    for c_ in FIB + OUTG + AMB:
        for g_ in GROUPS:
            x = so[(so.clusterName == c_) & (so.sample_group == g_)]
            if len(x) == 0: continue
            summ.append(dict(signature=s_, celltype=c_, sample_group=g_, n=len(x), mean_score=x[f"score_{s_}"].mean(), pct_ge1_pos_gene=100 * (x[f"ngenes_pos_{s_}"] >= 1).mean(),
                             pct_ge3_pos_genes=100 * (x[f"ngenes_pos_{s_}"] >= 3).mean(), median_pos_genes=x[f"ngenes_pos_{s_}"].median()))
summ = pd.DataFrame(summ); summ.to_csv(OUT / "signature_scores_summary.csv", index=False, float_format="%.4g")
# subject-level: alveolar fibroblasts, Control vs IPF (subject means, Mann-Whitney; indicative)
subj_tab = []
fa = so[so.clusterName == "Fibroblast_Alveolar"]
for s_ in sets_eval:
    m_ = fa.groupby(["Subject.ID", "sample_group"])[f"score_{s_}"].mean().reset_index()
    a_, b_ = m_[m_.sample_group == "Control"][f"score_{s_}"], m_[m_.sample_group == "IPF"][f"score_{s_}"]
    subj_tab.append(dict(signature=s_, n_control=len(a_), n_ipf=len(b_), mean_control=a_.mean(), mean_ipf=b_.mean(), mannwhitney_p=stats.mannwhitneyu(a_, b_).pvalue))
subj_tab = pd.DataFrame(subj_tab)
# coherence across cores
pbk = adata.obs.sampleName.astype(str).values
cores = pd.Series(pbk[is_fib]).value_counts(); cores = cores[cores >= 20].index
PB = np.vstack([np.asarray(raw[is_fib & (pbk == c_)].sum(0)).ravel() for c_ in cores])
lcpm = np.log2(PB / PB.sum(1, keepdims=True) * 1e6 + 1); lcpm = pd.DataFrame(lcpm, index=cores, columns=genes)
pool = G.index[(G.fib_pct_dx >= 5)]; rng = np.random.default_rng(1)
def coh(gl):
    gl = [g for g in gl if g in lcpm.columns and lcpm[g].std() > 0]
    if len(gl) < 3: return np.nan
    r = np.corrcoef(lcpm[gl].T.values); return r[np.triu_indices_from(r, 1)].mean()
co = []
for s_, d_ in sets_eval.items():
    obs_ = coh(d_["positive"]); n_ = len([g for g in d_["positive"] if g in genes])
    null = np.array([coh(list(rng.choice(pool, n_, replace=False))) for _ in range(200)])
    co.append(dict(signature=s_, n_positive=n_, mean_pairwise_r=obs_, null_mean=np.nanmean(null), null_q95=np.nanquantile(null, 0.95), empirical_p=(1 + (null >= obs_).sum()) / 201))
co = pd.DataFrame(co).merge(subj_tab, on="signature"); co.to_csv(OUT / "signature_coherence_and_group.csv", index=False, float_format="%.4g")
print(f"per-core fibroblast pseudobulks with >= 20 nuclei: {len(cores)}")
print(co.round(4).to_string(index=False))
print(summ[summ.celltype.isin(["Fibroblast_Alveolar", "Fibroblast_Fibrotic", "Pericyte_Alveolar", "MacAlveolar", "ATII"])].round(3).to_string(index=False))
table_show(co.round(4), "signature_coherence", f"Signature coherence across per-core fibroblast pseudobulks (mean pairwise r of positive genes vs 200 random detection-matched sets) and alveolar-fibroblast subject-mean scores Control vs IPF (Mann-Whitney, indicative; {NOTE}).")
table_show(summ.round(3), "signature_scores_summary", f"Signature scores per cell type and group ({NOTE}): mean score, % nuclei with >= 1 and >= 3 positive genes detected, median positive genes per nucleus.")

# %%
fig, axs = plt.subplots(1, 2, figsize=(12, 4.8))
for ax, s_ in zip(axs, ["HAS1hi_sn", "PLIN2fib_sn"]):
    d_ = so[so.clusterName.isin(FIB + OUTG)].copy(); d_["clusterName"] = pd.Categorical(d_.clusterName, FIB + OUTG)
    sns.violinplot(data=d_, x="clusterName", y=f"score_{s_}", hue="sample_group", palette={"Control": "#7F7F7F", "IPF": "#B2182B"}, cut=0, inner="quartile", linewidth=0.6, ax=ax, density_norm="width")
    ax.set_xlabel(""); ax.set_ylabel(f"{s_} score (pos - neg)"); ax.set_title(s_, loc="left", fontsize=11)
    plt.setp(ax.get_xticklabels(), rotation=45, ha="right", fontsize=8); ax.legend(frameon=False, fontsize=8)
fig.tight_layout()
fig_show(fig, "signature_scores_violin", f"Nucleus-aware signature scores in fibroblast types and the mural outgroup by sample group ({NOTE}). Preview only; not written to the object.")

# %%
sel_g = [g for g in ["HAS1", "HAS2", "CD44", "TWIST1", "TWIST2", "VCAN", "CXCL14", "COL1A1", "LUM", "PDGFRA", "PLIN2", "PPARG", "LPL", "FABP4", "ADIPOQ", "CIDEC", "CIDEA", "TCF21", "LIMCH1", "NPNT", "ITGA8", "SCN7A", "NEGR1", "ACTA2", "TAGLN", "CTHRC1", "POSTN"] if g in genes]
sub = sa[np.isin(ct, FIB + OUTG + AMB), sel_g].copy(); sub.obs["clusterName"] = pd.Categorical(sub.obs.clusterName.astype(str), FIB + OUTG + AMB)
dp = sc.pl.dotplot(sub, sel_g, groupby="clusterName", show=False, cmap="Reds", figsize=(12, 4.2), return_fig=True, expression_cutoff=0.0)
dp.make_figure(); fig = dp.fig
fig_show(fig, "marker_dotplot_project", f"User-table and literature markers in project nuclei ({NOTE}; decontX log-normalised; dot size = % nuclei with expression, colour = mean expression): fibroblast types, mural outgroup and ambient sources.")

# %% [markdown]
# ## Signature file
#
# The gene sets and the rules that produced them are written to `design/HAS1_PLIN2_fib_signatures.yaml` (small curated table, in git).

# %%
doc = {"name": "HAS1_PLIN2_fib_signatures", "version": "0.1 (geosketch pilot)", "created": datetime.date.today().isoformat(),
       "created_by": "analysis/notebook_sources/06_has1_plin2_fibroblasts/02_detectability_audit.py",
       "reference": {"dataset": "GSE135893 (Habermann et al., Sci Adv 2020)", "de_tables": "workdir/06_has1_plin2_fibroblasts/reference_GSE135893/reference_DE_<HAS1|PLIN2>_consensus.csv",
                     "caveat_HAS1": "all HAS1 High Fibroblasts of GSE135893 come from one IPF donor: HAS1hi signatures are single-donor and provisional",
                     "caveat_PLIN2": "PLIN2+ DE paired over the donors with >= 10 PLIN2+ cells (see chapter 01); the population is dominated by the same donor as HAS1hi"},
       "rules": {"consensus": "edgeR QL pseudobulk FDR < 0.05 and |log2FC| > 1, Wilcoxon padj < 0.05 same direction, detected in >= 20 % of the higher group",
                 "support_tier": "used only to fill a set to the minimum size: Wilcoxon padj < 0.05 and |log2FC| > 1 (detection rule as above), edgeR log2FC same sign beyond 0.5 but FDR >= 0.05",
                 "project_detection_pct_min": MIN_DET, "project_detection_pct_relaxed": MIN_DET_RELAX, "detection_definition": f"decontX_counts >= {DET_DX} in the four Fibroblast_* clusterName types pooled ({NOTE})",
                 "decontX_retained_fraction_min": MIN_RET, "ambient_ratio_max": MAX_AMB, "ambient_sources": AMB, "size": [NMIN, NMAX],
                 "excluded": "mitochondrial / ribosomal genes; positives shared by both signatures"},
       "selection_log": log_df.to_dict(orient="records"),
       "signatures": {**{k: {"positive": v["positive"], "negative": v["negative"],
                             "support_tier_genes": [g for g in v["positive"] + v["negative"] if TIER.get((k, g)) == "support"]} for k, v in SIG.items()},
                      **{k: {"positive": v["positive"], "negative": v["negative"], "note": "user marker table as given (table-only version)"} for k, v in TABLE.items()}}}
def _clean(o):
    if isinstance(o, dict): return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, list): return [_clean(v) for v in o]
    if isinstance(o, (np.integer,)): return int(o)
    if isinstance(o, (np.floating,)): return float(o)
    return o
SIG_YAML.write_text("# HAS1-high and PLIN2+ fibroblast signatures for project 632 (nucleus-aware + table-only), see 06_has1_plin2_fibroblasts/02_detectability_audit\n" +
                    yaml.safe_dump(_clean(doc), sort_keys=False, width=200))
print("written", SIG_YAML.relative_to(ROOT), f"({SIG_YAML.stat().st_size} bytes)")
print(f"chapter run time {(time.time() - T0) / 60:.1f} min")
