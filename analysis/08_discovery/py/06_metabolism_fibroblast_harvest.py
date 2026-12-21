"""08_discovery, focus topics requested by the lab (2026-12-21): IPF metabolism and HAS1/PLIN2 fibroblasts.

Harvest only. Reads existing results of book 03 (pseudobulk DGE; raw-count backup = primary, decontX = reference),
book 05 (METAFlux), book 06 (HAS1prog/PLIN2prog programme states) and the local copy of the 578 DGE tables.
No nucleus-level object is read and nothing upstream is changed.

Outputs: $WS (default workdir/08_discovery/metab_fib)
  module_definitions.csv            curated metabolic gene modules (hand-curated, analyst-reviewable)
  module_tests_celltypes.csv        per book-03 contrast x module: competitive Wilcoxon of stat, raw and decontX
  module_tests_fibroblast.csv       same for book-06 programme-state contrasts and 578 HAS1/PLIN2 contrasts
  module_scores_fib_pb.csv          per pseudobulk (subject x state) module score from book-06 logCPM
  hallmark_metabolic_fgsea.csv      metabolic Hallmark / pathway fgsea rows from books 03, 06 and 578
  metaflux_metabolic_summary.csv    METAFlux compartment pathway tests + fibrosis trends (metabolic families)
  fib_crosscohort.csv               632 HAS1prog/PLIN2prog vs 578 HAS1HighFib/PLIN2posFib logFC agreement
  fib_module_genes.csv              logFC of key module genes in the fibroblast contrasts
  summary.json
"""
import json, os, re
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr
from statsmodels.stats.multitest import multipletests

PROJ = Path("/nemo/stp/babs/working/boeings/projects/yunemvam/brintha.selvarajah/632_snRNAseq_IPF_GSE286182")
WD = PROJ / "workdir"
OUT = Path(os.environ.get("WS", WD / "08_discovery/metab_fib")); OUT.mkdir(parents=True, exist_ok=True)
B03_RAW = WD / "backups/20261221_03_dge_rawcounts/workdir_geosketch"
B03_DCX = WD / "03_dge_analysis/geosketch"
B05 = WD / "05_metaflux_analysis/geosketch"
B06 = WD / "06_has1_plin2_fibroblasts/geosketch/characterisation"
REF = PROJ / "data/reference_IPF578_dge_full"

MODULES = {
    "glycolysis": "HK2 PFKFB3 PFKP PFKL ALDOA GAPDH PGK1 ENO1 PKM TPI1 SLC2A1 SLC2A3",
    "lactate_export": "LDHA SLC16A3 SLC16A1 BSG",
    "pdh_gate": "PDK1 PDK2 PDK3 PDK4 PDHA1 PDHB",
    "oxphos_nuclear": "NDUFA4 NDUFB8 NDUFS1 NDUFV1 SDHA SDHB UQCRC1 UQCRC2 COX4I1 COX5A COX7A2 ATP5F1A ATP5F1B CYCS",
    "mito_biogenesis": "PPARGC1A PPARGC1B TFAM NRF1 ESRRA ESRRG",
    "fatty_acid_oxidation": "CPT1A CPT2 ACADM ACADL ACADVL HADHA HADHB ECHS1 ACAA2 PPARA ETFDH",
    "lipid_uptake_storage": "PLIN2 PLIN1 PLIN4 PLIN5 CD36 LPL FABP4 FABP5 PPARG DGAT1 DGAT2 APOE MGLL PNPLA2",
    "de_novo_lipogenesis": "ACLY ACACA FASN SCD ELOVL6 SREBF1 MLXIPL",
    "cholesterol_synthesis": "HMGCR HMGCS1 MVK MVD FDFT1 SQLE LSS DHCR7 DHCR24 INSIG1 LDLR SREBF2",
    "glutaminolysis": "GLS GLS2 GLUD1 GOT2 SLC1A5 SLC38A1 SLC38A2",
    "serine_glycine_1C": "PHGDH PSAT1 PSPH SHMT1 SHMT2 MTHFD1 MTHFD2 ALDH1L2",
    "proline_collagen_synthesis": "ALDH18A1 PYCR1 PYCR2 PRODH P4HA1 P4HA2 P4HA3 PLOD1 PLOD2 LOX LOXL2 SLC38A2",
    "hyaluronan_udp_sugar": "HAS1 HAS2 HAS3 UGDH UGP2 UXS1 GFPT1 GFPT2 GNPNAT1 UAP1 HYAL1 HYAL2 CEMIP TMEM2",
    "hypoxia_hif": "HIF1A EPAS1 VEGFA BNIP3 EGLN3 EGLN1 NDRG1 CA9 ADM ANKRD37",
    "redox_nox": "NOX4 TXNIP NQO1 HMOX1 SLC7A11 GPX4 SOD2 TXNRD1 GCLM",
    "nad_sirtuin": "NAMPT NMNAT1 NMNAT2 NNMT SIRT1 SIRT3 CD38 PARP1",
    "amino_acid_sensing_mtor": "MTOR RPTOR RHEB SESN2 DDIT4 ATF4 ASNS CHAC1",
    "arginine_polyamine": "ARG1 ARG2 ASS1 ASL ODC1 SRM SMS OAT",
    "eicosanoid": "PTGS1 PTGS2 PTGES PTGIS PTGER2 PTGER4 ALOX5 ALOX5AP LTA4H HPGD",
    "retinoid": "ALDH1A1 ALDH1A2 ALDH1A3 RBP1 LRAT STRA6 CRABP2 CYP26B1",
}
MODULES = {k: v.split() for k, v in MODULES.items()}
pd.DataFrame([(k, g) for k, v in MODULES.items() for g in v], columns=["module", "gene"]).to_csv(OUT / "module_definitions.csv", index=False)


def std(df, gene, lfc, padj, f=None, stat=None):
    d = pd.DataFrame({"gene": df[gene], "logFC": df[lfc], "padj": df[padj], "contrast": df["contrast"]})
    d["stat"] = df[stat] if stat else np.sign(df[lfc]) * np.sqrt(df[f].clip(lower=0))
    return d.dropna(subset=["stat"])


def module_tests(d, source):
    rows = []
    for c, g in d.groupby("contrast"):
        s = g.set_index("gene")["stat"]
        lf = g.set_index("gene")["logFC"]; pa = g.set_index("gene")["padj"]
        for m, genes in MODULES.items():
            inm = s.index.intersection(genes)
            if len(inm) < 3:
                continue
            rest = s.drop(inm)
            p = mannwhitneyu(s[inm], rest, alternative="two-sided").pvalue
            rows.append(dict(source=source, contrast=c, module=m, n_genes=len(inm),
                             median_stat=s[inm].median(), median_stat_rest=rest.median(), mean_logFC=lf[inm].mean(),
                             n_up=int(((pa[inm] < 0.05) & (lf[inm] > 0.5)).sum()), n_down=int(((pa[inm] < 0.05) & (lf[inm] < -0.5)).sum()),
                             p=p, genes_tested=",".join(sorted(inm))))
    r = pd.DataFrame(rows)
    r["padj"] = multipletests(r.p, method="fdr_bh")[1] if len(r) else []
    r["direction"] = np.where(r.padj < 0.1, np.where(r.median_stat > r.median_stat_rest, "up in num", "down in num"), "n.s.")
    return r


# --- book 03 cell types: raw (primary) and decontX (reference) ---------------------------------------------
raw = std(pd.read_csv(B03_RAW / "dge_results_long.csv"), "gene", "logFC", "padj", f="f_statistic")
dcx = std(pd.read_csv(B03_DCX / "dge_results_long.csv"), "gene", "logFC", "padj", f="f_statistic")
ok = pd.read_csv(B03_RAW / "dge_contrast_overview.csv")
keep = set(ok.loc[ok.get("n_genes_tested", pd.Series(9999, index=ok.index)).fillna(0) >= 5000, "contrast"])
raw, dcx = raw[raw.contrast.isin(keep)], dcx[dcx.contrast.isin(keep)]
mt = pd.concat([module_tests(raw, "632_raw_counts"), module_tests(dcx, "632_decontX")])
mt["celltype"] = mt.contrast.str.replace(r"^DGE_|_IPF_vs_.*$", "", regex=True)
mt.to_csv(OUT / "module_tests_celltypes.csv", index=False)

# --- fibroblast programme states (book 06, edgeR, raw counts) + 578 HAS1/PLIN2 contrasts ----------------------
f06 = pd.read_csv(B06 / "dge_results_long.csv")
f06 = std(f06, "gene", "logFC", "padj", stat="stat")
r578 = pd.read_csv(REF / "dge_results_long.csv")
r578 = r578[r578.contrast.str.contains("HAS1HighFib|PLIN2posFib|DGE_Fibroblast_IPF|DGE_Myofibroblast_IPF")]
r578 = std(r578, "name", "lfc", "adj_pval", f="f_statistic")
mf = pd.concat([module_tests(f06, "632_book06_edgeR"), module_tests(r578, "578_reference")])
mf.to_csv(OUT / "module_tests_fibroblast.csv", index=False)

key = sorted({g for m in ["lipid_uptake_storage", "hyaluronan_udp_sugar", "glycolysis", "fatty_acid_oxidation",
                          "proline_collagen_synthesis", "hypoxia_hif", "redox_nox", "retinoid"] for g in MODULES[m]})
fg = pd.concat([f06.assign(source="632"), r578.assign(source="578")])
fg = fg[fg.gene.isin(key)].pivot_table(index="gene", columns=["source", "contrast"], values="logFC")
fg.columns = [f"{a}|{b}" for a, b in fg.columns]
fg.reset_index().merge(pd.DataFrame([(g, m) for m, v in MODULES.items() for g in v], columns=["gene", "module"])
                       .groupby("gene").module.agg(";".join).reset_index()).to_csv(OUT / "fib_module_genes.csv", index=False)

# per-pseudobulk module score (mean of within-gene z of logCPM) from book 06
pb = pd.read_csv(B06 / "pb_logcpm.csv", index_col=0)
z = pb.sub(pb.mean(1), axis=0).div(pb.std(1).replace(0, np.nan), axis=0)
sa = pd.read_csv(B06 / "subject_programme_abundance.csv")[["Subject_ID", "sample_group", "mean_fibrosis_score"]]
sa["Subject_ID"] = sa.Subject_ID.astype(str)
rows = []
for m, genes in MODULES.items():
    g = z.index.intersection(genes)
    if len(g) < 3:
        continue
    for col, v in z.loc[g].mean().items():
        subj, state = col.split("|")
        rows.append(dict(module=m, n_genes=len(g), Subject_ID=subj, state=state, score=v))
ms = pd.DataFrame(rows).merge(sa, on="Subject_ID", how="left")
ms.to_csv(OUT / "module_scores_fib_pb.csv", index=False)

# --- metabolic Hallmark / pathway fgsea rows ---------------------------------------------------------------
pat = re.compile(r"GLYCOLY|OXIDATIVE_PHOS|FATTY_ACID|ADIPOGEN|CHOLESTEROL|MTORC1|HYPOXIA|PEROXISOME|"
                 r"TCA|CITRATE|LIPID|GLUTAMIN|SERINE|ONE_CARBON|PROLINE|HYALURON|GLYCOSAMINOGLYCAN|STEROL|"
                 r"PURINE|PYRIMIDINE|NAD|AMINO_ACID|PENTOSE|RETINO|EICOSANOID|PROSTAGLANDIN|REACTIVE_OXYGEN", re.I)
fs = []
for src, p in [("632_raw_counts", B03_RAW / "fgsea_results.csv"), ("632_decontX", B03_DCX / "fgsea_results.csv"),
               ("632_book06", B06 / "fgsea_results.csv"), ("578_reference", REF / "fgsea_results.csv")]:
    d = pd.read_csv(p)
    if src == "578_reference":
        d = d[d.contrast.str.contains("HAS1HighFib|PLIN2posFib|Fibroblast|ATII|AT2")]
    d = d[d.pathway.str.contains(pat) & d.collection.isin(["Hallmark Signatures", "Pathways"])]
    fs.append(d.drop(columns=[c for c in ["leadingEdge"] if c in d]).assign(source=src,
              leading_edge=d.leadingEdge.str.split(",").str[:8].str.join(",") if "leadingEdge" in d else ""))
fs = pd.concat(fs); fs.to_csv(OUT / "hallmark_metabolic_fgsea.csv", index=False)

# --- METAFlux ---------------------------------------------------------------------------------------------
cp = pd.read_csv(B05 / "compartment_pathway_tests.csv").assign(table="compartment_pathway_IPF_vs_Control")
tr = pd.read_csv(B05 / "fibrosis_trend_tests.csv")
tr = tr[tr.family == "compartment pathway"].assign(table="fibrosis_trend_" + tr.model)
mfx = pd.concat([cp[["table", "compartment", "feature", "effect", "p", "padj", "direction", "effect_core", "padj_core", "direction_core"]],
                 tr[["table", "compartment", "feature", "slope", "p", "padj", "direction", "n_subjects"]].rename(columns={"slope": "effect"})])
mfx.to_csv(OUT / "metaflux_metabolic_summary.csv", index=False)

# --- cross-cohort agreement of the fibroblast states ---------------------------------------------------------
pairs = [("HAS1prog_vs_otherFib", "DGE_HAS1HighFib_IPF_vs_Myofib_IPF"), ("PLIN2prog_vs_otherFib", "DGE_PLIN2posFib_IPF_vs_Myofib_IPF"),
         ("HAS1prog_IPF_vs_Control", "DGE_HAS1HighFib_IPF_vs_Fib_Control"), ("PLIN2prog_IPF_vs_Control", "DGE_PLIN2posFib_IPF_vs_Fib_Control"),
         ("otherFib_IPF_vs_Control", "DGE_Fibroblast_IPF_vs_Fibroblast_Control")]
hp = [c for c in f06.contrast.unique() if c.startswith("HAS1prog_vs_PLIN")]
if hp:
    pairs.append((hp[0], "DGE_PLIN2posFib_IPF_vs_HAS1HighFib_IPF"))
cc = []
for a, b in pairs:
    x = f06[f06.contrast == a].set_index("gene"); y = r578[r578.contrast == b].set_index("gene")
    if x.empty or y.empty:
        continue
    sign = -1 if b.endswith("HAS1HighFib_IPF") else 1   # HAS1 vs PLIN2 is the reverse of PLIN2 vs HAS1
    g = x.index.intersection(y.index)
    rho = spearmanr(x.loc[g, "logFC"], sign * y.loc[g, "logFC"]).statistic
    sx = x[(x.padj < 0.05) & (x.logFC.abs() > 0.5)].index.intersection(g)
    agree = (np.sign(x.loc[sx, "logFC"]) == np.sign(sign * y.loc[sx, "logFC"])).mean() if len(sx) else np.nan
    cc.append(dict(contrast_632=a, contrast_578=b, sign_578=sign, n_shared=len(g), spearman_logFC=rho,
                   n_sig_632=len(sx), sign_agreement_sig632=agree))
pd.DataFrame(cc).to_csv(OUT / "fib_crosscohort.csv", index=False)

summ = dict(n_modules=len(MODULES), n_celltype_contrasts=int(mt.contrast.nunique()),
            module_hits_raw_q01=int(((mt.source == "632_raw_counts") & (mt.padj < 0.1)).sum()),
            module_hits_dcx_q01=int(((mt.source == "632_decontX") & (mt.padj < 0.1)).sum()),
            fib_module_hits_q01=int((mf.padj < 0.1).sum()), crosscohort=cc)
(OUT / "summary.json").write_text(json.dumps(summ, indent=1, default=float))
print(json.dumps(summ, indent=1, default=float))
