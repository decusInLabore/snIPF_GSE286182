# title: Multi-hop communication chains through the HAS1prog / PLIN2prog programme states (hypotheses)
# %% [markdown]
# # Multi-hop communication chains (hypotheses)
#
# A **chain** is A -(L1:R1)-> X -(L2:R2)-> B, built from the LIANA+ results of chapter 08 (consensus per condition, DE-based CCC, per-core scores), where at least one
# of A, X, B is a programme state (`HAS1prog_high_Fibroblast`, `PLIN2prog_high_Fibroblast`; reference-derived programme states, not the published cell types).
#
# | criterion | rule |
# |---|---|
# | hop present | consensus magnitude_rank <= 0.05 in IPF nuclei (both hops) |
# | hop 1 receptor in X active | receptor stat in X (patient-level DE, sign(logFC) x sqrt(F)) > 0 |
# | hop 1 ligand | stat > 0 in A, or A has no Control nuclei to test (IPF-emergent sender, e.g. AberrantBasaloid, Fibroblast_Fibrotic; flagged) |
# | X downstream activity | receptor mapped to PROGENy pathways / CollecTRI TFs (curated table); contrast-level ULM on X's DE statistic (IPF vs Control) > 0 for >= 1 mapped activity |
# | hop 2 ligand up in X | ligand stat in X > 0 |
# | hop 2 receptor in B | stat >= 0 or not testable |
# | ligand source plausible (ambient guard) | mean lognorm of the ligand in the sender (IPF) >= 20 % of the highest cell-type mean; removes e.g. collagen "from" T cells (ambient fibroblast RNA) |
#
# Ranking: mean of the percentile ranks of (i) hop-1 and hop-2 DE interaction statistics, (ii) X pathway/TF support, (iii) the **per-core** chain score difference
# (IPF minus Control, patient means; chain core score = min of the two hop scores 1 - magnitude_rank per core, 0 if absent) and (iv) the fraction of IPF cores in which
# both hops are present. Bonus flag: the hop-2 ligand is a CollecTRI target or PROGENy footprint gene of X's mapped TF/pathway. **All chains are hypotheses**.
#
# ::: {.callout-important title="Key framing (geosketch pilot)"}
# Discrete **HAS1-high / PLIN2+ fibroblasts** (Habermann et al. 2020) are **not resolvable** in these single-nucleus data: HAS1 is detected in 0.05 % of
# fibroblast nuclei, PLIN2 is partly ambient, no nucleus passes all three evidence lines (0 consensus nuclei) and the reference HAS1-high population comes from
# one donor. The annotation `cta_celltypes_including_HAS1_and_PLIN2_Fibs` carries the top-decile reference-**programme** states `HAS1prog_high_Fibroblast` and
# `PLIN2prog_high_Fibroblast` (analyst decision 2026-11-25), not the published cell types.
# :::

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Intercellular relays inferred from expression are hypotheses; they require spatial co-localisation and perturbation evidence.
# - Link receptor to downstream activity with prior-knowledge footprints (PROGENy, CollecTRI), estimated from replicate-level statistics.
#
# Further reading: [Cell-cell communication](https://www.sc-best-practices.org/mechanisms/cell_cell_communication.html){target="_blank"} · [Gene regulatory networks / TF activity](https://www.sc-best-practices.org/mechanisms/gene_regulatory_networks.html){target="_blank"}
# :::
# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("09_ccc_chains.ipynb")
import time, warnings, hashlib, json
import anndata as ad, matplotlib.pyplot as plt, seaborn as sns
from matplotlib.patches import FancyBboxPatch
from scipy import stats
from statsmodels.stats.multitest import multipletests
import decoupler as dc
warnings.filterwarnings("ignore")
T0 = time.time()
use_gs = geosketch_mode(design, USE_GEOSKETCH)
MOD = WORK / "06_has1_plin2_fibroblasts"; BASE = MOD / ("geosketch" if use_gs else "full"); OUT = BASE / "ccc"; IDN = BASE / "identification"
COL = "cta_celltypes_including_HAS1_and_PLIN2_Fibs"
HP, PP = "HAS1prog_high_Fibroblast", "PLIN2prog_high_Fibroblast"; PROG = [HP, PP]
FIBL = ["Fibroblast_Alveolar", "Fibroblast_Adventitial", "Fibroblast_Airway", "Fibroblast_Fibrotic", HP, PP]
OBJ = object_paths(design, ROOT)[1 if use_gs else 0]
MD5_0 = hashlib.md5(open(OBJ, "rb").read()).hexdigest()
A = ad.read_h5ad(OBJ); NOTE = object_note(A, use_gs)
PAL = A.obs.drop_duplicates(COL).set_index(COL)[f"{COL}_color"].astype(str).to_dict()
LR = pd.read_csv(OUT / "liana_consensus_by_condition.csv.gz")
DLR = pd.read_csv(OUT / "liana_de_based_ccc.csv.gz")
BS = pd.read_csv(OUT / "liana_by_sample.csv.gz", usecols=["sampleName", "source", "target", "ligand_complex", "receptor_complex", "magnitude_rank"])
DE = pd.read_csv(OUT / "dge_combined_for_ccc.csv.gz")
DE["stat"] = np.sign(DE.logFC) * np.sqrt(DE.f_statistic.clip(lower=0)); DE["padj"] = DE.padj.fillna(1)
NET_T = pd.read_csv(IDN / "net_collectri_human.csv")[["source", "target", "weight"]]
NET_P = pd.read_csv(IDN / "net_progeny_human_top500.csv")[["source", "target", "weight"]]
CTX = A.obs[["sampleName", "sample_group", "Subject.ID", "fibrosis_grade", "fibrosis_score"]].drop_duplicates("sampleName").set_index("sampleName")
print(f"{NOTE} | consensus {len(LR):,} | DE-based {len(DLR):,} | per-core {len(BS):,} rows, {BS.sampleName.nunique()} cores | DE cell types {DE.celltype.nunique()} | decoupler {dc.__version__}")

# %% [markdown]
# ## Receptor -> pathway / TF map (curated)
# Receptor genes (complex subunits split at `_`) are mapped to PROGENy pathways and CollecTRI TFs from canonical signalling knowledge. Receptors without a map
# (e.g. lipoprotein receptors, most adhesion molecules) give no X-activity support; their chains are kept only if the other criteria hold and are flagged.

# %%
RMAP = [
 (r"^TGFBR[123]$|^ACVRL1$|^ENG$|^ITGB6$|^ITGB8$", ["TGFb"], ["SMAD2", "SMAD3", "SMAD4"]),
 (r"^PDGFR[AB]$", ["PI3K", "MAPK"], ["EGR1", "FOS", "STAT3"]),
 (r"^FGFR[1-4]$", ["MAPK", "PI3K"], ["ETV4", "ETV5", "EGR1"]),
 (r"^EGFR$|^ERBB[234]$", ["EGFR", "MAPK"], ["EGR1", "FOS"]),
 (r"^IL4R$|^IL13RA[12]$|^IL2RG$", ["JAK-STAT"], ["STAT6"]),
 (r"^IL6R$|^IL6ST$|^LIFR$|^OSMR$|^IL11RA$", ["JAK-STAT"], ["STAT3"]),
 (r"^IFNGR[12]$|^IFNAR[12]$", ["JAK-STAT"], ["STAT1", "IRF1"]),
 (r"^TNFRSF1[AB]$|^LTBR$|^TNFRSF12A$|^IL1R1$|^IL1RAP$|^TLR[24]$", ["TNFa", "NFkB"], ["NFKB1", "RELA"]),
 (r"^FZD\d+$|^LRP[56]$|^LGR[456]$|^ROR[12]$|^RYK$", ["WNT"], ["LEF1", "TCF7L2", "TCF7"]),
 (r"^KDR$|^FLT1$|^FLT4$|^NRP[12]$", ["VEGF"], ["ETS1"]),
 (r"^CD44$|^HMMR$", ["MAPK", "PI3K"], ["EGR1", "FOS"]),
 (r"^ITGA\d+$|^ITGB[1-5]$|^ITGAV$|^DDR[12]$", ["PI3K", "MAPK"], ["TEAD1", "YAP1"]),
 (r"^NOTCH[1-4]$", [], ["RBPJ", "HES1"]),
 (r"^IGF1R$|^INSR$", ["PI3K"], ["FOXO1"]),
 (r"^CXCR4$|^ACKR3$|^CCR\d+$|^CXCR\d+$", ["PI3K", "MAPK"], []),
 (r"^BMPR1[AB]$|^BMPR2$|^ACVR1$|^ACVR2[AB]$", [], ["SMAD1", "SMAD5"]),
 (r"^MET$", ["MAPK", "PI3K"], ["ETV4"]),
 (r"^PTCH[12]$|^SMO$", [], ["GLI1", "GLI2"]),
]
import re
def map_receptor(rc):
    pw, tf = set(), set()
    for g in rc.split("_"):
        for pat, p_, t_ in RMAP:
            if re.search(pat, g): pw |= set(p_); tf |= set(t_)
    return sorted(pw), sorted(tf)
pd.DataFrame([dict(pattern=a, progeny=";".join(b), collectri_tfs=";".join(c)) for a, b, c in RMAP]).to_csv(OUT / "receptor_pathway_tf_map.csv", index=False)
print(f"{len(RMAP)} receptor rules; e.g. TGFBR1_TGFBR2 -> {map_receptor('TGFBR1_TGFBR2')}, IL13RA1_IL4R -> {map_receptor('IL13RA1_IL4R')}")

# %% [markdown]
# ## X downstream activity: contrast-level PROGENy / CollecTRI (ULM on the DE statistic)
# For every cell type with a patient-level DE test, ULM on the gene-wise signed DE statistic (IPF vs Control) gives an activity score per pathway / TF
# (positive = higher in IPF). For the fibroblast levels, per-nucleus ULM on `lognorm` averaged per core is also computed to check consistency across cores.

# %%
S = DE.pivot_table(index="celltype", columns="gene", values="stat").fillna(0)
accP, pvP = dc.mt.ulm(data=S, net=NET_P, tmin=5); accT, pvT = dc.mt.ulm(data=S, net=NET_T, tmin=5)
ACT = pd.concat([accP.stack().rename("score").to_frame().join(pvP.stack().rename("p")).assign(kind="PROGENy"),
                 accT.stack().rename("score").to_frame().join(pvT.stack().rename("p")).assign(kind="CollecTRI")]).reset_index()
ACT.columns = ["celltype", "activity", "score", "p", "kind"]; ACT.to_csv(OUT / "contrast_activity_progeny_collectri.csv.gz", index=False)
ACTD = ACT.set_index(["celltype", "activity"]).score.to_dict()
ACTP = ACT.set_index(["celltype", "activity"]).p.to_dict()
fibs_ = [c for c in FIBL if c in accP.index]
M = accP.loc[fibs_]
fig, ax = plt.subplots(figsize=(10, 3.8))
sns.heatmap(M, cmap=sns.color_palette("RdBu_r", as_cmap=True), center=0, annot=True, fmt=".1f", annot_kws={"size": 7}, ax=ax, cbar_kws={"label": "ULM score (IPF vs Control)"})
for lab in ax.get_yticklabels():
    if lab.get_text() in PROG: lab.set_color(PAL[lab.get_text()]); lab.set_fontweight("bold")
ax.set_title("PROGENy pathway activity of the IPF vs Control DE statistic, fibroblast levels", loc="left", fontsize=11); ax.set_xlabel(""); ax.set_ylabel("")
fig_show(fig, "chains_progeny_contrast_fibroblasts", f"PROGENy (top 500 footprint genes) ULM on the patient-level DE statistic sign(logFC) x sqrt(F), fibroblast levels with a DE test; positive = pathway footprint higher in IPF ({NOTE}).")
show(rn_tables_init())
tfs_show = sorted({t for _, _, ts in RMAP for t in ts} & set(accT.columns))
table_show(accT.loc[fibs_, tfs_show].T.round(2).reset_index().rename(columns={"index": "TF"}), "chains_tf_contrast_fibroblasts",
           f"CollecTRI ULM scores of the receptor-linked TFs on the IPF vs Control DE statistic per fibroblast level (positive = targets up in IPF; {NOTE}).")

# %%
fibA = A[A.obs[COL].astype(str).isin(FIBL)].copy(); fibA.X = fibA.layers["lognorm"]
dc.mt.ulm(data=fibA, net=NET_P, tmin=5); scP = fibA.obsm["score_ulm"].copy()
dc.mt.ulm(data=fibA, net=NET_T[NET_T.source.isin(tfs_show)], tmin=5); scT = fibA.obsm["score_ulm"].copy()
NUC = pd.concat([scP, scT], axis=1); NUC[COL] = fibA.obs[COL].astype(str).values; NUC["sampleName"] = fibA.obs.sampleName.astype(str).values
CORE = NUC.groupby([COL, "sampleName"]).filter(lambda d: len(d) >= 5).groupby([COL, "sampleName"]).mean(numeric_only=True)
CORE.to_csv(OUT / "fibroblast_activity_per_core.csv.gz")
def core_consistency(ct, acts):
    """fraction of IPF cores whose mean activity exceeds the median of the Control cores (max over mapped activities); NaN if < 3 cores per group"""
    if ct not in CORE.index.get_level_values(0): return np.nan
    d = CORE.loc[ct].join(CTX.sample_group); best = np.nan
    for a in acts:
        if a not in d: continue
        i, c = d.loc[d.sample_group == "IPF", a], d.loc[d.sample_group == "Control", a]
        if len(i) >= 3 and len(c) >= 3: best = np.nanmax([best, (i > c.median()).mean()])
    return best
print("cores with >= 5 nuclei per fibroblast level:", CORE.reset_index().groupby(COL).size().to_dict())

# %% [markdown]
# ## Hop table
# All interactions present in IPF (consensus magnitude_rank <= 0.05) with ligand / receptor DE statistics of their cell types (complexes: subunit with the smallest
# stat, as in LIANA), Control consensus rank, and per-core scores.

# %%
HOPMAX = 0.05
ipf = LR[(LR.condition == "IPF") & (LR.magnitude_rank <= HOPMAX)][["source", "target", "ligand_complex", "receptor_complex", "magnitude_rank", "specificity_rank", "lr_means"]].rename(columns={"magnitude_rank": "magrank_IPF", "specificity_rank": "specrank_IPF"})
ctl = LR[LR.condition == "Control"].set_index(["source", "target", "ligand_complex", "receptor_complex"]).magnitude_rank.rename("magrank_Control")
H = ipf.join(ctl, on=["source", "target", "ligand_complex", "receptor_complex"])
DEk = DE.set_index(["celltype", "gene"])[["stat", "padj"]]
tested = set(DE.celltype)
def cx_stat(ct, cx):
    if ct not in tested: return (np.nan, np.nan)
    v = [DEk.loc[(ct, g)] for g in cx.split("_") if (ct, g) in DEk.index]
    if not v: return (0.0, 1.0)                               # gene filtered out of the DE (low counts) -> no change
    k = int(np.argmin([x.stat for x in v])); return (float(v[k].stat), float(v[k].padj))
H[["ligand_stat", "ligand_padj"]] = [cx_stat(s, l) for s, l in zip(H.source, H.ligand_complex)]
H[["receptor_stat", "receptor_padj"]] = [cx_stat(t, r) for t, r in zip(H.target, H.receptor_complex)]
H["source_testable"] = H.source.isin(tested); H["target_testable"] = H.target.isin(tested)
# ligand-source plausibility (ambient guard): mean lognorm of every ligand subunit in the sender (IPF nuclei) >= 20 % of the highest cell-type mean
LG = sorted({g for c in H.ligand_complex for g in c.split("_") if g in A.var_names})
ipfA = A[A.obs.sample_group.astype(str) == "IPF"]
Xl = ipfA[:, LG].layers["lognorm"]
MEANS = pd.DataFrame({ct: np.asarray(Xl[np.where(ipfA.obs[COL].astype(str).values == ct)[0]].mean(0)).ravel() for ct in ipfA.obs[COL].astype(str).unique()}, index=LG).T
REL_SRC = MEANS / MEANS.max(0)
def plaus(ct, cx):
    return float(min(REL_SRC.at[ct, g] for g in cx.split("_") if g in REL_SRC.columns))
H["ligand_rel_to_top_source"] = [plaus(s, l) for s, l in zip(H.source, H.ligand_complex)]
H["ligand_top_source"] = [MEANS[l.split("_")[0]].idxmax() for l in H.ligand_complex]
H["ligand_source_plausible"] = H.ligand_rel_to_top_source >= 0.2
print(f"hops with a plausible ligand source (>= 20 % of the top cell type's mean): {int(H.ligand_source_plausible.sum()):,} of {len(H):,}")
MEANS.T.to_csv(OUT / "ligand_mean_lognorm_by_celltype_IPF.csv.gz")
H["hop_id"] = H.source + "|" + H.ligand_complex + "^" + H.receptor_complex + "|" + H.target
BS["hop_id"] = BS.source + "|" + BS.ligand_complex + "^" + BS.receptor_complex + "|" + BS.target
CS = BS[BS.hop_id.isin(H.hop_id)].pivot_table(index="hop_id", columns="sampleName", values="magnitude_rank", aggfunc="first")
CS = (1 - CS).fillna(0.0)                                  # per-core hop score; absent (cell type < 5 nuclei or gene below expr_prop) = 0
CP = (BS[BS.hop_id.isin(H.hop_id)].pivot_table(index="hop_id", columns="sampleName", values="magnitude_rank", aggfunc="first") <= HOPMAX).astype(float)
CS = CS.reindex(index=H.hop_id.unique(), columns=CTX.index, fill_value=0.0); CP = CP.reindex(index=CS.index, columns=CTX.index).fillna(0.0)
print(f"hops present in IPF: {len(H):,}; with per-core scores: {(CS.sum(1) > 0).sum():,}")

# %% [markdown]
# ## Chains
# Relay chains with X = programme state (primary) and chains with a programme state as A or B (X = another DE-tested cell type).

# %%
ipfc, ctlc = CTX.index[CTX.sample_group == "IPF"], CTX.index[CTX.sample_group == "Control"]
subj = CTX["Subject.ID"]
h1_ok = (H.receptor_stat > 0) & ((H.ligand_stat > 0) | ~H.source_testable) & H.ligand_source_plausible
h2_ok = (H.ligand_stat > 0) & ((H.receptor_stat >= 0) | ~H.target_testable) & H.ligand_source_plausible
H1, H2 = H[h1_ok & H.target_testable], H[h2_ok & H.source_testable]
# only joins that can involve a programme state: X in PROG (any A, B), or A in PROG (hop 1 from PROG), or B in PROG (hop 2 into PROG)
parts = [H1[H1.target.isin(PROG)].merge(H2[H2.source.isin(PROG)], left_on="target", right_on="source", suffixes=("_1", "_2")),
         H1[H1.source.isin(PROG) & ~H1.target.isin(PROG)].merge(H2[~H2.source.isin(PROG)], left_on="target", right_on="source", suffixes=("_1", "_2")),
         H1[~H1.source.isin(PROG) & ~H1.target.isin(PROG)].merge(H2[H2.target.isin(PROG) & ~H2.source.isin(PROG)], left_on="target", right_on="source", suffixes=("_1", "_2"))]
ch = pd.concat(parts, ignore_index=True)
ch = ch[(ch.source_1 != ch.target_1)]                       # X != A (autocrine first hop excluded)
ch = ch.rename(columns={"source_1": "A", "target_1": "X", "target_2": "B"}).drop(columns=["source_2"])
ch = ch[ch.A.isin(PROG) | ch.X.isin(PROG) | ch.B.isin(PROG)]
ch = ch[~((ch.ligand_complex_1 == ch.ligand_complex_2) & (ch.receptor_complex_1 == ch.receptor_complex_2))]
print(f"candidate chains: {len(ch):,} (X = programme state: {int(ch.X.isin(PROG).sum()):,})")
mp = {rc: map_receptor(rc) for rc in ch.receptor_complex_1.unique()}
ch["X_pathways"] = ch.receptor_complex_1.map(lambda r: ";".join(mp[r][0])); ch["X_TFs"] = ch.receptor_complex_1.map(lambda r: ";".join(mp[r][1]))
def support(x, rc):
    pw, tf = mp[rc]; vals = [(a, ACTD.get((x, a), np.nan), ACTP.get((x, a), np.nan)) for a in pw + tf]
    vals = [v for v in vals if not np.isnan(v[1])]
    if not vals: return (np.nan, "", np.nan)
    b = max(vals, key=lambda v: v[1]); return (b[1], b[0], b[2])
sup = {(x, r): support(x, r) for x, r in ch[["X", "receptor_complex_1"]].drop_duplicates().itertuples(index=False)}
ch["X_activity_best"] = [sup[(x, r)][0] for x, r in zip(ch.X, ch.receptor_complex_1)]
ch["X_activity_name"] = [sup[(x, r)][1] for x, r in zip(ch.X, ch.receptor_complex_1)]
ch["X_activity_p"] = [sup[(x, r)][2] for x, r in zip(ch.X, ch.receptor_complex_1)]
ch = ch[ch.X_activity_best > 0].copy()                     # downstream activity consistent (mapped receptors only)
ccf = {(x, r): core_consistency(x, mp[r][0] + mp[r][1]) for x, r in ch[["X", "receptor_complex_1"]].drop_duplicates().itertuples(index=False)}
ch["X_activity_core_frac"] = [ccf[(x, r)] for x, r in zip(ch.X, ch.receptor_complex_1)]
tgt_T = NET_T.groupby("source").target.apply(set).to_dict(); tgt_P = NET_P[NET_P.weight > 0].groupby("source").target.apply(set).to_dict()
def footprint(r, l2):
    pw, tf = mp[r]; gs = set(l2.split("_"))
    return any(gs & tgt_T.get(t, set()) for t in tf) or any(gs & tgt_P.get(p, set()) for p in pw)
fpm = {(r, l): footprint(r, l) for r, l in ch[["receptor_complex_1", "ligand_complex_2"]].drop_duplicates().itertuples(index=False)}
ch["L2_is_footprint_target"] = [fpm[(r, l)] for r, l in zip(ch.receptor_complex_1, ch.ligand_complex_2)]
print(f"chains after X-activity filter: {len(ch):,}; with L2 a footprint target: {int(ch.L2_is_footprint_target.sum()):,}")

# %%
CAP = 400_000                                               # per chain type: keep the best chains by the static (non-core) part of the score before per-core scoring
_st = lambda d: (d.ligand_stat_1.fillna(d.receptor_stat_1) + d.receptor_stat_1 + d.ligand_stat_2 + d.receptor_stat_2.fillna(0)) / 4
ch["chain_type"] = np.where(ch.X.isin(PROG), "relay via programme state", np.where(ch.A.isin(PROG), "programme state as A", "programme state as B"))
N_BEFORE_CAP = ch.chain_type.value_counts().to_dict()
ch = ch.assign(_s=_st(ch)).sort_values("_s", ascending=False).groupby("chain_type", group_keys=False).head(CAP).drop(columns="_s").reset_index(drop=True)
print(f"chains per type before cap: {N_BEFORE_CAP}; scored: {ch.chain_type.value_counts().to_dict()}")
h1i = CS.index.get_indexer(ch.hop_id_1); h2i = CS.index.get_indexer(ch.hop_id_2)
CSv, CPv = CS.values, CP.values
chain_core = np.minimum(CSv[h1i], CSv[h2i]); chain_pres = CPv[h1i] * CPv[h2i]
cc_df = pd.DataFrame(chain_core, columns=CS.columns)
sm = cc_df.T.groupby(subj.reindex(CS.columns).values).mean().T                # chain x subject
sg = CTX.drop_duplicates("Subject.ID").set_index("Subject.ID").sample_group.reindex(sm.columns)
si, sc_ = sm.loc[:, (sg == "IPF").values].values, sm.loc[:, (sg == "Control").values].values
ch["core_score_IPF_subjmean"] = si.mean(1); ch["core_score_Control_subjmean"] = sc_.mean(1)
ch["core_delta"] = ch.core_score_IPF_subjmean - ch.core_score_Control_subjmean
ch["core_mw_p"] = stats.mannwhitneyu(si, sc_, axis=1, alternative="two-sided").pvalue
ch["frac_IPF_cores_both_hops"] = chain_pres[:, CS.columns.isin(ipfc)].mean(1); ch["frac_Control_cores_both_hops"] = chain_pres[:, CS.columns.isin(ctlc)].mean(1)
ch["frac_IPF_subjects_above_Control_max"] = (si > sc_.max(1, keepdims=True)).mean(1)
ch["istat_1"] = np.where(ch.source_testable_1, (ch.ligand_stat_1 + ch.receptor_stat_1) / 2, ch.receptor_stat_1)
ch["istat_2"] = (ch.ligand_stat_2 + np.where(ch.target_testable_2, ch.receptor_stat_2, ch.ligand_stat_2)) / 2
pr = lambda s: s.rank(pct=True)
ch["chain_score"] = (pr(ch.istat_1) + pr(ch.istat_2) + pr(ch.X_activity_best) + pr(ch.core_delta) + pr(ch.frac_IPF_cores_both_hops)) / 5
ch["core_mw_padj"] = multipletests(ch.core_mw_p.fillna(1), method="fdr_bh")[1]
ch["IPF_emergent_sender"] = ~ch.source_testable_1
ch["custom_pair"] = (ch.ligand_complex_1.isin(["HAS1", "HAS3"])) | (ch.ligand_complex_2.isin(["HAS1", "HAS3"]))
ch["chain"] = ch.A + " -[" + ch.ligand_complex_1 + ":" + ch.receptor_complex_1 + "]-> " + ch.X + " -[" + ch.ligand_complex_2 + ":" + ch.receptor_complex_2 + "]-> " + ch.B
ch = ch.sort_values("chain_score", ascending=False).reset_index(drop=True); ch["rank"] = np.arange(1, len(ch) + 1)
KEEP = ["rank", "chain_type", "chain", "A", "ligand_complex_1", "receptor_complex_1", "X", "X_activity_name", "X_activity_best", "X_activity_p", "X_activity_core_frac",
        "ligand_complex_2", "receptor_complex_2", "B", "ligand_stat_1", "receptor_stat_1", "receptor_padj_1", "ligand_stat_2", "ligand_padj_2", "receptor_stat_2",
        "magrank_IPF_1", "magrank_Control_1", "magrank_IPF_2", "magrank_Control_2", "core_score_IPF_subjmean", "core_score_Control_subjmean", "core_delta", "core_mw_p", "core_mw_padj",
        "frac_IPF_cores_both_hops", "frac_Control_cores_both_hops", "frac_IPF_subjects_above_Control_max", "ligand_rel_to_top_source_1", "ligand_rel_to_top_source_2", "L2_is_footprint_target", "IPF_emergent_sender", "custom_pair", "chain_score"]
CH = ch[KEEP]; CH.to_csv(OUT / "ccc_chains_all.csv.gz", index=False)
print(CH.chain_type.value_counts().to_dict())

# %% [markdown]
# ### Programme specificity of relay chains
# For every relay chain through a programme state, the same A, L1:R1, L2:R2, B through the remaining `Fibroblast_Alveolar` is looked up (same criteria). A relay
# is **programme-specific** if the alveolar version fails the criteria or scores lower on the per-core difference.

# %%
alv = ch[ch.X == "Fibroblast_Alveolar"].set_index(["A", "ligand_complex_1", "receptor_complex_1", "ligand_complex_2", "receptor_complex_2", "B"])[["chain_score", "core_delta"]].add_prefix("viaAlveolar_")
REL = ch[ch.X.isin(PROG)].join(alv, on=["A", "ligand_complex_1", "receptor_complex_1", "ligand_complex_2", "receptor_complex_2", "B"])
REL["programme_specific"] = REL.viaAlveolar_chain_score.isna() | (REL.core_delta > REL.viaAlveolar_core_delta)
print(f"relay chains via programme states: {len(REL):,}; programme-specific: {int(REL.programme_specific.sum()):,}; by X:", REL.groupby("X").programme_specific.agg(["size", "sum"]).to_dict())

# %%
def top_unique(d, n, by="chain_score"):
    """top n chains, at most 2 per (A, X, B) and one per L1:R1 / L2:R2 combination so the table is not dominated by one cell-type triple"""
    d = d.sort_values(by, ascending=False)
    d = d.drop_duplicates(["X", "ligand_complex_1", "receptor_complex_1", "ligand_complex_2", "receptor_complex_2"])   # one chain per LR combination
    return d.groupby(["A", "X", "B"], sort=False).head(2).head(n)
TOP = pd.concat([top_unique(REL[REL.X == x], 15) for x in PROG] + [top_unique(ch[ch.chain_type == t], 10) for t in ["programme state as A", "programme state as B"]])
TOP["programme_specific"] = TOP.index.map(REL.programme_specific.to_dict())
TOP = TOP[KEEP + ["programme_specific"]]
TOP.to_csv(OUT / "ccc_chains_top.csv", index=False)
with pd.ExcelWriter(OUT / "ccc_chains_top.xlsx") as xw:
    TOP.to_excel(xw, sheet_name="top_chains", index=False)
    pd.DataFrame({"column": ["chain_score", "core_delta", "frac_IPF_cores_both_hops", "X_activity_best", "L2_is_footprint_target", "IPF_emergent_sender", "programme_specific"],
                  "meaning": ["mean percentile rank of hop DE statistics, X activity, per-core delta and IPF core fraction", "IPF minus Control mean of patient-mean chain core scores (min of the two hop scores per core)",
                              "fraction of IPF cores in which both hops have magnitude_rank <= 0.05", "best contrast-level ULM score of the receptor-linked PROGENy pathways / CollecTRI TFs in X",
                              "hop-2 ligand is a target of X's mapped TF (CollecTRI) or pathway footprint (PROGENy)", "sender A has no Control nuclei to test (IPF-only cell type)",
                              "relay: the same chain via the remaining Fibroblast_Alveolar fails the criteria or has a smaller per-core delta"]}).to_excel(xw, sheet_name="legend", index=False)
table_show(TOP.round(4), "ccc_chains_top", f"Top multi-hop chains (hypotheses): 15 per programme state as relay X and 10 each with a programme state as A or B (one per L1:R1 + L2:R2 combination and X, max 2 per cell-type triple); hop DE statistics, X pathway/TF support, per-core change and consistency ({NOTE}).")

# %% [markdown]
# ### Best chain per literature candidate axis
# For every candidate axis (chapter 08), the best-scoring chain in which hop 1 or hop 2 uses an axis ligand and receptor. Axes with no chain are listed with the
# reason (no hop passes the criteria).

# %%
AXES = {"HA -> CD44/HMMR": (["HAS1", "HAS2", "HAS3"], ["CD44", "HMMR"]),
        "collagen -> integrin/SDC1/CD44/DDR": (["COL1A1", "COL1A2", "COL3A1", "COL4A1", "COL4A2", "COL5A1", "COL6A3", "COL14A1", "COL15A1"], ["ITGA1", "ITGA2", "ITGA11", "ITGB1", "SDC1", "CD44", "DDR1", "DDR2", "ITGA10"]),
        "TGFB -> TGFBR / ITGB6": (["TGFB1", "TGFB2", "TGFB3"], ["TGFBR1", "TGFBR2", "TGFBR3", "ITGAV", "ITGB6", "ITGB8"]),
        "PDGF -> PDGFR": (["PDGFA", "PDGFB", "PDGFC", "PDGFD"], ["PDGFRA", "PDGFRB"]),
        "WNT / RSPO": (["WNT2", "WNT2B", "WNT5A", "WNT7B", "RSPO1", "RSPO2", "RSPO3"], ["FZD1", "FZD2", "FZD4", "FZD7", "LRP5", "LRP6", "LGR4", "LGR5", "LGR6"]),
        "IL13/IL4 -> IL4R/IL13RA1": (["IL13", "IL4"], ["IL4R", "IL13RA1", "IL13RA2", "IL2RG"]),
        "CXCL12/CXCL14 -> CXCR4/ACKR3": (["CXCL12", "CXCL14"], ["CXCR4", "ACKR3"]),
        "IGF1 -> IGF1R": (["IGF1"], ["IGF1R"]),
        "FGF7/FGF10 -> FGFR2": (["FGF7", "FGF10"], ["FGFR2", "FGFR1"]),
        "lipid (APOE -> LRP1/LDLR etc.)": (["APOE", "ANGPTL4", "LPL"], ["LRP1", "LDLR", "VLDLR", "SDC2", "TREM2", "LRP5", "LRP6"])}
def has(cx, genes): return any(g in genes for g in cx.split("_"))
AXR = []
for ax_, (Lg, Rg) in AXES.items():
    m1 = ch.ligand_complex_1.map(lambda c: has(c, Lg)) & ch.receptor_complex_1.map(lambda c: has(c, Rg))
    m2 = ch.ligand_complex_2.map(lambda c: has(c, Lg)) & ch.receptor_complex_2.map(lambda c: has(c, Rg))
    hopm = H.ligand_complex.map(lambda c: has(c, Lg)) & H.receptor_complex.map(lambda c: has(c, Rg)) & (H.source.isin(PROG) | H.target.isin(PROG))
    d = ch[m1 | m2]
    if len(d):
        r = d.iloc[0]
        AXR.append(dict(axis=ax_, n_chains=len(d), best_rank=int(r["rank"]), best_chain=r.chain, chain_score=r.chain_score, core_delta=r.core_delta, core_mw_p=r.core_mw_p,
                        frac_IPF_cores_both_hops=r.frac_IPF_cores_both_hops, n_programme_hops_present_IPF=int(hopm.sum()), note=""))
    else:
        AXR.append(dict(axis=ax_, n_chains=0, n_programme_hops_present_IPF=int(hopm.sum()),
                        note="no chain: hop(s) with a programme state present in IPF but fail DE / activity / plausibility criteria" if hopm.sum() else "no hop with a programme state passes expr_prop 0.1 + magnitude_rank <= 0.05 in IPF"))
AXR = pd.DataFrame(AXR); AXR.to_csv(OUT / "ccc_chains_best_per_axis.csv", index=False)
print(AXR[["axis", "n_chains", "best_rank", "n_programme_hops_present_IPF", "note"]].to_string(index=False))
table_show(AXR.round(4), "ccc_chains_best_per_axis", f"Best chain per literature candidate axis (hop 1 or hop 2 uses an axis ligand and receptor); n_programme_hops_present_IPF = hops of that axis with a programme state as sender or receiver present in IPF ({NOTE}).")

# %% [markdown]
# ## Chain diagram

# %%
def short(c): return c.replace("_high_Fibroblast", "").replace("Fibroblast_", "Fib_")
def chain_diagram(d, title, base, text):
    n = len(d); fig, ax = plt.subplots(figsize=(15, 0.75 * n + 1.2)); ax.set_xlim(-0.9, 15); ax.set_ylim(-0.5, n); ax.axis("off")
    xs = [1.2, 7.5, 13.8]
    for i, r in enumerate(d.itertuples()):
        y = n - 1 - i
        for x, ct in zip(xs, [r.A, r.X, r.B]):
            col = PAL.get(ct, "#BEBEBE")
            ax.add_patch(FancyBboxPatch((x - 1.1, y - 0.28), 2.2, 0.56, boxstyle="round,pad=0.03", fc=col, ec="#333333", lw=0.8, alpha=0.9))
            ax.text(x, y, short(ct), ha="center", va="center", fontsize=8, color="white" if ct in (PP,) or sum(int(col[k:k + 2], 16) for k in (1, 3, 5)) < 380 else "black", fontweight="bold")
        for (x0, x1), lab in [((xs[0] + 1.15, xs[1] - 1.15), f"{r.ligand_complex_1} : {r.receptor_complex_1}"), ((xs[1] + 1.15, xs[2] - 1.15), f"{r.ligand_complex_2} : {r.receptor_complex_2}")]:
            ax.annotate("", xy=(x1, y), xytext=(x0, y), arrowprops=dict(arrowstyle="-|>", color="#333333", lw=1.0))
            ax.text((x0 + x1) / 2, y + 0.12, lab, ha="center", va="bottom", fontsize=7.5)
        ax.text(xs[1], y - 0.33, f"{r.X_activity_name} {r.X_activity_best:+.1f}{' *' if r.L2_is_footprint_target else ''} | core Δ {r.core_delta:+.2f}, IPF cores {r.frac_IPF_cores_both_hops:.0%} vs Ctrl {r.frac_Control_cores_both_hops:.0%}", ha="center", va="top", fontsize=6.5, color="#C0392B")
        ax.text(-0.85, y, f"#{r.rank}", ha="left", va="center", fontsize=7, color="#4D4D4D")
    ax.set_title(title, loc="left", fontsize=11)
    rn_save_fig(fig, base); plt.close(fig)
    DIAG.append(dict(label=title.split(" (")[0], base=base, text=text))
DIAG = []                                                    # JS-free drop-down: one diagram per programme state + A/B chains
for x in PROG:
    d = TOP[(TOP.X == x)].head(10)
    if len(d): chain_diagram(d, f"Relay chains through {x} (hypotheses)", f"chains_diagram_{safe(x)}",
                             f"Top relay chains A -(ligand:receptor)-> {x} -(ligand:receptor)-> B, ranked by chain score; red = best receptor-linked X activity (contrast-level ULM; * = hop-2 ligand is a footprint/TF target), per-core chain-score difference IPF minus Control (patient means) and % of IPF / Control cores with both hops present; # = rank among all chains; boxes coloured by `{COL}_color`. Hypotheses from expression ({NOTE}).")
d = TOP[TOP.chain_type != "relay via programme state"].head(12)
if len(d): chain_diagram(d, "Chains with a programme state as first sender or final receiver (hypotheses)", "chains_diagram_programme_AB",
                         f"Top chains with a programme state as A or B (X = another DE-tested cell type); labels as in the relay-chain diagrams ({NOTE}).")
show(rn_dropdown_figures("chain_diagrams", DIAG, prompt="Select chain diagram:"))

# %%
fig, ax = plt.subplots(figsize=(7, 5.5))
for t, c in zip(["relay via programme state", "programme state as A", "programme state as B"], ["#3264B9", "#C669FF", "#B9E66E"]):
    d = ch[ch.chain_type == t]; ax.scatter(d.core_delta, d.frac_IPF_cores_both_hops, s=6, alpha=0.4, color=c, label=f"{t} (n={len(d):,})", rasterized=True)
for r in TOP.head(8).itertuples(): ax.annotate(f"#{r.rank}", (r.core_delta, r.frac_IPF_cores_both_hops), fontsize=7)
ax.axvline(0, ls=":", color="#666666"); ax.set_xlabel("per-core chain score, IPF minus Control (patient means)"); ax.set_ylabel("fraction of IPF cores with both hops present")
ax.set_title("Chain change vs consistency across cores", loc="left", fontsize=11); ax.legend(frameon=False, fontsize=8)
fig_show(fig, "chains_delta_vs_consistency", f"All chains passing the criteria: per-core change (x) against the fraction of IPF cores in which both hops are present (y); top chains labelled by rank ({NOTE}).")

# %%
_now = hashlib.md5(open(OBJ, "rb").read()).hexdigest() if True else None
_lab = ad.read_h5ad(OBJ, backed="r").obs[COL].astype(str).reindex(A.obs_names)
_same = bool((_lab.values == A.obs[COL].astype(str).values).all())
print(f"project object read only by this chapter; md5 at start {MD5_0}, now {_now} ({'unchanged' if _now == MD5_0 else 'rewritten by another notebook during the run'}); {COL} identical cell by cell: {_same}")
assert _same, "annotation column changed during the run - re-run the chapter"
print(f"chapter run time {(time.time() - T0) / 60:.1f} min")
json.dump({"total_s": round(time.time() - T0, 1)}, open(OUT / "runtime_09_ccc_chains.json", "w"))
