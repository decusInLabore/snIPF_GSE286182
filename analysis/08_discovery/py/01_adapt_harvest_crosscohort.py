"""08_discovery stages 1, 2, 5 and the cross-cohort part of stage 7 (project 632, SNIPF632).

Skills: discovery-adaptor-scrnaseq (stage 1), discovery-contract (stage 2), discovery-observation-harvest
(stage 5, cheap pass), cross-cohort null (stage 7, against the independent IPF scRNA-seq cohort of project 578,
read-only). Runs as a Slurm job (slurm/job_template.sh, STEP=py). Reads only finished tables; writes only to
<project>/workdir/08_discovery/.

Data basis: the 632 geosketch pilot (patient-level pseudobulk glmGamPoi, book 03_dge_analysis).
"""
import json, subprocess, sys, datetime
from pathlib import Path
import numpy as np, pandas as pd, yaml
from scipy import stats

PROJ = Path("/nemo/stp/babs/working/boeings/projects/yunemvam/brintha.selvarajah/632_snRNAseq_IPF_GSE286182")
REPO = PROJ / "scripts/snIPF_GSE286182"
DGE = PROJ / "workdir/03_dge_analysis/geosketch"
ANA = PROJ / "workdir/analysis"
REF578 = PROJ / "data/reference_IPF578_dge_full"   # copy of project 578 analysis_V2/dge/full, see PROVENANCE.txt
OUT = PROJ / "workdir/08_discovery/discovery"
INP, WRK = OUT / "input", OUT / "work"
for d in (INP, WRK, OUT / "run"):
    d.mkdir(parents=True, exist_ok=True)
PADJ, LFC = 0.05, 0.5

# ---------------- stage 1: adaptor (single-cell) -----------------------------------------------------------------
ov = pd.read_csv(DGE / "dge_contrast_overview.csv")
ok = ov[ov.status == "ok"].copy()
# contract rule: >= 5000 tested genes per contrast; smaller pseudobulks (expression filter) are excluded and recorded
LOWGENES = ok.loc[ok.n_genes_tested < 5000, ["celltype", "n_genes_tested"]].to_dict("records")
ok = ok[ok.n_genes_tested >= 5000]
long = pd.read_csv(DGE / "dge_results_long.csv")
long = long[long.contrast.isin(ok.contrast)]
c2g = dict(zip(ok.contrast, ok.celltype))
con = pd.DataFrame({
    "contrast_id": long.contrast, "group": long.contrast.map(c2g), "gene_id": long.gene, "symbol": long.gene,
    "human_symbol": long.gene, "logFC": long.logFC,
    "stat": np.sign(long.logFC) * np.sqrt(long.f_statistic.clip(lower=0)),   # signed sqrt(F) ~ |t|, sign of logFC
    "pvalue": long.pval.fillna(1.0), "padj": long.padj.fillna(1.0), "base_mean": long.baseMean})
ncells = dict(zip(ok.contrast, ok.cells_a + ok.cells_b))
con["n_cells"] = con.contrast_id.map(ncells)
con.to_csv(INP / "contrasts.tsv", sep="\t", index=False)

sam = pd.read_csv(REPO / "design/SNIPF632.samples.csv")
sam = sam[sam.include.astype(str) == "True"]
pd.DataFrame({"sample_id": sam.sampleName, "sample_name": sam.sampleName,
              "subject_id": "S" + sam.meta_Subject.astype(str),
              "f_disease": sam.sample_group, "f_fibrosis_grade": sam.meta_FibrosisGrade,
              "f_sex": sam.meta_Sex, "surface_density": sam.meta_SurfaceDensity}
             ).to_csv(INP / "samples.tsv", sep="\t", index=False)

study = {
    "study_id": "SNIPF632",
    "title": "snRNA-seq of microCT-graded IPF and control lung cores (GSE286182)", "gene_id_type": "hgnc_symbol",
    "species": "homo_sapiens", "assay": "snrna_seq",
    "tissue": ["UBERON:0002048 lung"], "disease": ["MONDO:0008345 idiopathic pulmonary fibrosis"],
    "trait": ["EFO:0000768 idiopathic pulmonary fibrosis"], "perturbation": "none (disease_state)",
    "group_column": "clusterName (manuscript cell types, renamedFinal)",
    "groups": sorted(ok.celltype.unique().tolist()),
    "contrasts": [{"id": c, "group": g, "kind": "disease_state", "case": "IPF", "control": "Control"}
                  for c, g in c2g.items()],
    "data_basis": "geosketch pilot, 50,000 of 488,392 nuclei; patient-level pseudobulk (9 IPF / 10 Control)"}
(INP / "study.yaml").write_text(yaml.safe_dump(study, sort_keys=False))
(INP / "manifest.json").write_text(json.dumps({
    "adaptor": "discovery-adaptor-scrnaseq", "written_at": datetime.datetime.now().isoformat(timespec="seconds"),
    "sources": [str(DGE / "dge_results_long.csv"), str(DGE / "dge_contrast_overview.csv"),
                str(REPO / "design/SNIPF632.samples.csv")],
    "versions": {"python": sys.version.split()[0], "pandas": pd.__version__},
    "notes": ["human data: no ortholog mapping (0 one-to-many dropped)",
              "stat = sign(logFC) * sqrt(F) from glmGamPoi quasi-likelihood F test",
              f"{(ov.status != 'ok').sum()} cell types skipped upstream (< min samples per group)",
              f"excluded by the adaptor, < 5000 tested genes: {LOWGENES}"]}, indent=2))

# ---------------- stage 2: contract ------------------------------------------------------------------------------
val = subprocess.run([sys.executable, str(REPO / "analysis/claude_skills/discovery-contract/scripts/validate_contract.py"),
                      str(INP)], capture_output=True, text=True)
(OUT / "run/contract_check.txt").write_text(val.stdout + val.stderr + f"\nexit={val.returncode}\n")
print(val.stdout[-2000:])
if val.returncode != 0:
    sys.exit("contract failed - fix the adaptor")

# ---------------- stage 5: observation harvest (cheap pass) ------------------------------------------------------
sig = con[(con.padj < PADJ) & (con.logFC.abs() >= LFC)]
# O1 DE burden vs power
o1 = ok[["celltype", "n_samples_a", "n_samples_b", "cells_a", "cells_b", "n_DE_padj05"]].copy()
o1["cells_total"] = o1.cells_a + o1.cells_b
rho1, p1 = stats.spearmanr(o1.cells_total, o1.n_DE_padj05)
o1.sort_values("n_DE_padj05", ascending=False).to_csv(WRK / "obs1_de_burden.tsv", sep="\t", index=False)
# O2 recurrent genes across cell types
rec = sig.groupby("symbol").agg(n_celltypes=("group", "nunique"), n_up=("logFC", lambda x: (x > 0).sum()),
                                n_dn=("logFC", lambda x: (x < 0).sum()), mean_logFC=("logFC", "mean"),
                                celltypes=("group", lambda x: ",".join(sorted(set(x))))).reset_index()
rec["direction_consistent"] = (rec.n_up == 0) | (rec.n_dn == 0)
rec = rec.sort_values(["n_celltypes", "mean_logFC"], ascending=[False, False])
rec.to_csv(WRK / "obs2_recurrent_genes.tsv", sep="\t", index=False)
# O3 cell-type-private large movers
priv = sig[sig.symbol.isin(rec.loc[rec.n_celltypes == 1, "symbol"])]
priv = priv.assign(absl=priv.logFC.abs()).sort_values("absl", ascending=False).groupby("group").head(5)
priv[["group", "symbol", "logFC", "padj", "base_mean"]].to_csv(WRK / "obs3_private_movers.tsv", sep="\t", index=False)
# O4 composition along fibrosis
comp = pd.read_csv(ANA / "composition_trend_tests.csv")
comp[comp.FDR_cluster_robust < 0.05].sort_values("FDR_cluster_robust").to_csv(
    WRK / "obs4_composition_trends.tsv", sep="\t", index=False)
# O5 pseudo-replication: patient vs core level
sens = pd.read_csv(DGE / "sensitivity_patient_vs_core.csv")
sens["core_over_patient"] = sens.n_DE_core / sens.n_DE_patient.replace(0, np.nan)
sens.to_csv(WRK / "obs5_patient_vs_core.tsv", sep="\t", index=False)

# ---------------- stage 7 (part): cross-cohort null against project 578 (scRNA-seq, GSE136831 et al.) -----------
MAP = {  # 632 clusterName -> 578 clusterName; 'exact' = same cell type, 'approx' = parent / nearest type
    "ATI": ("ATI", "exact"), "ATII": ("ATII", "exact"), "Basal": ("Basal", "exact"),
    "Ciliated": ("Ciliated", "exact"), "Secretory": ("Club", "approx"), "SecretorySFTPB": ("Club", "approx"),
    "Fibroblast_Alveolar": ("Fibroblast", "approx"), "Fibroblast_Adventitial": ("Fibroblast", "approx"),
    "LymphEndo": ("Lymphatic", "exact"), "Mac": ("Macrophage", "exact"),
    "MacAlveolar": ("Macrophage_Alveolar", "exact"), "MacProfibrotic": ("Macrophage", "approx"),
    "Mast": ("Mast", "exact"), "Pericyte_Alveolar": ("Pericyte", "approx"), "SMC_Vascular": ("SMC", "approx"),
    "T": ("T", "exact"), "VE_Arterial": ("VE_Arterial", "exact"), "VE_CapAero": ("VE_Capillary_A", "approx"),
    "VE_CapGen": ("VE_Capillary_B", "approx"), "VE_Venule": ("VE_Venous", "exact"),
    "VE_Venule-pb": ("VE_Peribronchial", "exact"), "cMonocyte": ("cMonocyte", "exact"),
    "ncMonocyte": ("ncMonocyte", "exact"), "ILC": ("ILC_A", "approx"),
    "Bplasma_IGHA": ("B_Plasma", "approx"), "Bplasma_IGHG": ("B_Plasma", "approx"), "Bmemory": ("B", "approx")}
r = pd.read_csv(REF578 / "dge_results_long.csv").rename(
    columns={"name": "symbol", "lfc": "logFC_578", "adj_pval": "padj_578"})
rows, genes = [], []
for g in sorted(con.group.unique()):
    if g not in MAP:
        continue
    g578, qual = MAP[g]
    c578 = f"DGE_{g578}_IPF_vs_{g578}_Control"
    a = con[con.group == g][["symbol", "logFC", "padj"]]
    b = r[r.contrast == c578][["symbol", "logFC_578", "padj_578"]]
    if b.empty:
        continue
    m = a.merge(b, on="symbol").dropna(subset=["logFC", "logFC_578"])
    rho, _ = stats.spearmanr(m.logFC, m.logFC_578)
    s632 = m[(m.padj < PADJ) & (m.logFC.abs() >= LFC)]
    s578 = m[(m.padj_578.fillna(1) < PADJ) & (m.logFC_578.abs() >= LFC)]
    rep = s632[(s632.padj_578.fillna(1) < PADJ) & (np.sign(s632.logFC) == np.sign(s632.logFC_578))]
    dirc = (np.sign(s632.logFC) == np.sign(s632.logFC_578)).mean() if len(s632) else np.nan
    rows.append({"celltype_632": g, "celltype_578": g578, "mapping": qual, "genes_common": len(m),
                 "spearman_logFC_all": round(rho, 3), "sig_632": len(s632), "sig_578": len(s578),
                 "sig632_same_direction_in_578": round(dirc, 3) if dirc == dirc else np.nan,
                 "replicated_sig_both_same_sign": len(rep),
                 "frac_632_sig_replicated": round(len(rep) / len(s632), 3) if len(s632) else np.nan})
    s632 = s632.assign(celltype_632=g, celltype_578=g578, replicated=s632.symbol.isin(rep.symbol),
                       sign_agrees=np.sign(s632.logFC) == np.sign(s632.logFC_578))
    genes.append(s632)
cc = pd.DataFrame(rows).sort_values("spearman_logFC_all", ascending=False)
cc.to_csv(WRK / "crosscohort_578_celltype.tsv", sep="\t", index=False)
gg = pd.concat(genes)
gg.to_csv(WRK / "crosscohort_578_genes.tsv", sep="\t", index=False)
# replicated vs snRNA-only: genes significant in 632 that 578 measured but did not support (opposite sign, or flat)
gg[~gg.sign_agrees].sort_values("padj").to_csv(WRK / "crosscohort_578_discordant.tsv", sep="\t", index=False)

# pathway-level concordance (fgsea, collections common to both)
f632 = pd.read_csv(DGE / "fgsea_results.csv"); f578 = pd.read_csv(REF578 / "fgsea_results.csv")
prow = []
for _, x in cc.iterrows():
    a = f632[f632.contrast.str.startswith(f"DGE_{x.celltype_632}_IPF")]
    b = f578[f578.contrast == f"DGE_{x.celltype_578}_IPF_vs_{x.celltype_578}_Control"]
    m = a.merge(b, on=["pathway", "collection"], suffixes=("_632", "_578")).dropna(subset=["NES_632", "NES_578"])
    if len(m) < 20:
        continue
    both = m[(m.padj_632 < 0.05) & (m.padj_578 < 0.05) & (np.sign(m.NES_632) == np.sign(m.NES_578))]
    prow.append({"celltype_632": x.celltype_632, "pathways_common": len(m),
                 "spearman_NES": round(stats.spearmanr(m.NES_632, m.NES_578)[0], 3),
                 "sig_both_same_sign": len(both),
                 "top_shared": "; ".join(both.assign(a=both.NES_632.abs()).sort_values("a", ascending=False)
                                         .pathway.head(5))})
pd.DataFrame(prow).to_csv(WRK / "crosscohort_578_pathways.tsv", sep="\t", index=False)

summary = {"n_contrasts": int(ok.shape[0]), "n_rows": int(len(con)), "n_sig_lfc05": int(len(sig)),
           "obs1_spearman_cells_vs_nDE": [round(float(rho1), 3), float(p1)],
           "n_recurrent_ge5": int((rec.n_celltypes >= 5).sum()),
           "crosscohort_pairs": int(len(cc)), "median_spearman": float(cc.spearman_logFC_all.median())}
(OUT / "run/stage_1_2_5_7_summary.json").write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
