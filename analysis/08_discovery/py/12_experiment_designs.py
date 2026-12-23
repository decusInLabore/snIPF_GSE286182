"""08_discovery chapter 16: metabolic follow-up experiments the lab could run, with the numbers behind them.

For every metabolic hypothesis that chapters 13-15 left standing, this writes: the experiment that would decide it,
what each rival explanation predicts, the measured effect in this dataset, and how many donors or wells the measured
effect size implies. Nothing is ordered or started: it is a costed menu for the analyst and the lab.

Power: two-sample t test, two-sided alpha 0.05, 80 % power, n per group = 2 (z_{1-a/2} + z_{1-b})^2 / d^2 with
d = effect / pooled SD; SD is recovered from the test's own effect and p value (Welch t with the observed n).
For tracing and plate assays the same d is used as a planning value, which assumes a cell-culture or slice readout
is no noisier than donor-level pseudobulk; that assumption is stated in the table and is usually optimistic.

Outputs ($WS, default workdir/08_discovery/experiments)
  experiment_designs.csv   one row per proposed experiment
  power_table.csv          per standing hypothesis: observed effect, Cohen's d, n per group for 80 % power
  summary.json
"""
import json, os
from pathlib import Path
import numpy as np
import pandas as pd
import yaml
from scipy import stats

PROJ = Path("/nemo/stp/babs/working/boeings/projects/yunemvam/brintha.selvarajah/632_snRNAseq_IPF_GSE286182")
MOD = PROJ / "scripts/snIPF_GSE286182/analysis/08_discovery"
LIT = PROJ / "workdir/08_discovery/literature_tests"
DMP = PROJ / "workdir/08_discovery/depmap"
OUT = Path(os.environ.get("WS", PROJ / "workdir/08_discovery/experiments")); OUT.mkdir(parents=True, exist_ok=True)
H = yaml.safe_load(open(MOD / "literature_hypotheses.yaml"))
HYP = {h["id"]: h for h in H["hypotheses"]}

# ---------------------------------------------------------------------------- catalogue of add-on experiments
# assay -> what it measures, the unit of replication, and what it costs in material. Written by the analyst-facing
# skill, not derived from data; the hypothesis ids say where each assay applies.
ASSAYS = {
    "tracing_13C_glucose": dict(
        assay="13C6-glucose tracing in precision-cut lung slices (mild vs advanced regions of the same explant)",
        measures="labelling of lactate, UDP-GlcNAc, UDP-glucuronate, hyaluronan, serine and glycine",
        unit="explant lung (paired regions)", applies=["M01", "M02", "M17", "M04"]),
    "tracing_13C_glutamine": dict(
        assay="13C5-glutamine tracing in precision-cut lung slices or isolated fibroblasts",
        measures="labelling of glutamate, a-ketoglutarate, proline and hydroxyproline",
        unit="explant lung or donor fibroblast line", applies=["M03", "M05"]),
    "tracing_13C_serine": dict(
        assay="13C3-serine / 13C2-glycine tracing in donor-matched lung fibroblasts +/- TGF-b",
        measures="label in glycine, the one-carbon pool and secreted collagen hydroxyproline",
        unit="donor fibroblast line", applies=["M04", "M05"]),
    "seahorse": dict(
        assay="Seahorse extracellular flux on primary IPF vs control lung fibroblasts and on AT2 organoids",
        measures="oxygen consumption, extracellular acidification, glycolytic reserve, fatty-acid oxidation capacity",
        unit="donor line (3 wells each)", applies=["M01", "M02", "M06", "M07", "M24"]),
    "spatial_metabolomics": dict(
        assay="MALDI imaging mass spectrometry on sections adjacent to the graded cores",
        measures="lactate, UDP-sugars, NAD+/NADH, acylcarnitines, cholesterol esters and phosphatidylcholines in situ",
        unit="core (adjacent section)", applies=["M01", "M08", "M10", "M13", "M14", "M17", "M20", "M22"]),
    "nad_assay": dict(
        assay="NAD+/NADH and NADase activity in sorted alveolar epithelium and fibroblasts",
        measures="NAD+ level, CD38 activity, NAMPT protein",
        unit="donor", applies=["M13", "M14", "M15"]),
    "lipidomics": dict(
        assay="Lipidomics of lavage and of sorted AT2 cells / macrophages",
        measures="surfactant phospholipid classes, cholesterol esters, oxidised phospholipids",
        unit="donor", applies=["M08", "M10", "M21"]),
    "crispr_screen": dict(
        assay="Metabolism-focused CRISPR screen in primary IPF lung fibroblasts (collagen reporter readout)",
        measures="which metabolic genes are needed for collagen output in the disease cell itself",
        unit="screen (3 donor lines)", applies=["M04", "M05", "M17", "M16"]),
    "pge2_assay": dict(
        assay="PGE2 output of primary fibroblasts from the same donors, unstimulated and after IL-1b",
        measures="secreted PGE2 next to PTGS2 / PTGES transcript in the same cells",
        unit="donor line", applies=["M22"]),
    "has_block": dict(
        assay="4-methylumbelliferone or HAS2 knockdown in IPF fibroblasts, with hexosamine rescue (GlcNAc)",
        measures="hyaluronan output, invasion, collagen; rescue separates substrate supply from HAS activity",
        unit="donor line", applies=["M17"]),
}

# ---------------------------------------------------------------------------- what is still standing
ver = pd.read_csv(LIT / "hypothesis_verdicts_632.csv")
t632 = pd.read_csv(LIT / "hypothesis_tests_632.csv")
r578 = pd.read_csv(LIT / "hypothesis_tests_578.csv")
rep = r578.set_index(["hypothesis_id", "test_i", "celltype"]).replicated.to_dict()


def sd_from_test(effect, p, n_a, n_b):
    """recover the pooled SD from a two-sided Welch t test: |t| = |effect| / (SD sqrt(1/n_a + 1/n_b))."""
    if not np.isfinite(p) or p <= 0 or p >= 1 or not np.isfinite(effect) or effect == 0:
        return np.nan
    t = stats.t.isf(p / 2, max(n_a + n_b - 2, 1))
    return abs(effect) / t / np.sqrt(1 / n_a + 1 / n_b) if t > 0 else np.nan


def n_for_power(d, power=0.8, alpha=0.05):
    if not np.isfinite(d) or d == 0:
        return np.nan
    return float(np.ceil(2 * (stats.norm.isf(alpha / 2) + stats.norm.isf(1 - power)) ** 2 / d ** 2))


rows = []
for _, v in ver.iterrows():
    h = HYP[v.hypothesis_id]
    if h["area"] != "metabolism":
        continue
    a = t632[(t632.hypothesis_id == v.hypothesis_id) & (t632.test_i == v.test_i) &
             (t632.celltype == v.celltype) & (t632.lens == "A_disease")]
    sd = d = np.nan
    if len(a):
        a = a.iloc[0]
        sd = sd_from_test(a.effect, a.p, a.n_a, a.n_b)
        d = abs(a.effect) / sd if np.isfinite(sd) and sd > 0 else np.nan
    key = (v.hypothesis_id, v.test_i, v.celltype)
    rows.append(dict(hypothesis_id=v.hypothesis_id, title=h["title"], celltype=v.celltype,
                     label=v.label if isinstance(v.label, str) else "", verdict=v.verdict, timing=v.timing,
                     replicated_578=rep.get(key, np.nan), effect_A=v.effect_A, p_A=v.p_A,
                     effect_C=v.effect_C, p_C=v.p_C, sd_est=sd, cohens_d=d,
                     n_per_group_80pc=n_for_power(d),
                     human_evidence=h.get("human_evidence", ""), citations="; ".join(h.get("citations", []))))
power = pd.DataFrame(rows).sort_values(["verdict", "p_A"])
power.to_csv(OUT / "power_table.csv", index=False)

# ---------------------------------------------------------------------------- rival explanations per hypothesis
RIVALS = {
    "M01": "composition (more glycolytic cell states rather than higher flux per cell); hypoxia alone; ambient RNA",
    "M02": "AT2 identity loss rather than a metabolic switch; whole-cell vs nuclear capture",
    "M03": "lower glutamine use because fibrotic fibroblasts proliferate less; ambient RNA",
    "M04": "general integrated stress response (any stress) rather than a serine-glycine demand for collagen",
    "M05": "collagen transcription itself, with proline genes following passively",
    "M06": "loss of the lipofibroblast niche (fewer such cells) rather than a switch within a cell",
    "M07": "lower mitochondrial content overall rather than a specific loss of fatty-acid oxidation",
    "M08": "AT2 depletion and replacement by other states rather than a change within AT2",
    "M10": "sterol sufficiency from uptake (LDLR) rather than a synthesis defect",
    "M13": "immune-cell CD38 contaminating the epithelial signal (ambient or doublets)",
    "M14": "age difference between donors rather than disease",
    "M17": "collagen programme co-regulation; HAS1 fibroblast state frequency rather than flux",
    "M21": "more monocyte-derived macrophages rather than more lipid handling per macrophage",
    "M22": "fewer PGE2-competent fibroblasts; post-transcriptional control of PTGS2",
}
designs = []
for _, r in power[power.verdict != "inconclusive"].iterrows():
    for key, a in ASSAYS.items():
        if r.hypothesis_id not in a["applies"]:
            continue
        n = r.n_per_group_80pc
        designs.append(dict(hypothesis_id=r.hypothesis_id, title=r.title, celltype=r.celltype,
                            verdict=r.verdict, replicated_578=r.replicated_578, assay_key=key, assay=a["assay"],
                            measures=a["measures"], unit=a["unit"],
                            rival_explanations=RIVALS.get(r.hypothesis_id, ""),
                            discriminates=("the tracing readout separates flux from cell-state frequency: a rival that "
                                           "works through composition predicts no change per cell"
                                           if key.startswith("tracing") or key == "seahorse" else
                                           "an in-situ readout ties the metabolite to the fibrotic region, which a "
                                           "whole-tissue or composition explanation does not predict"
                                           if key == "spatial_metabolomics" else
                                           "a perturbation changes the cause, so a correlation-based rival cannot explain the result"),
                            observed_effect_log2=r.effect_A, cohens_d=r.cohens_d,
                            n_per_group_80pc=n, planning_note=("planning value from donor-level pseudobulk; a cell or "
                                                               "slice assay is usually noisier, so treat n as a floor")))
designs = pd.DataFrame(designs)
designs.to_csv(OUT / "experiment_designs.csv", index=False)

ess = pd.read_csv(DMP / "essentiality.csv") if (DMP / "essentiality.csv").exists() else pd.DataFrame()
missing = sorted(set(power[power.verdict != "inconclusive"].hypothesis_id) - set(designs.hypothesis_id)) if len(designs) else []
json.dump(dict(n_standing=int((power.verdict != "inconclusive").sum()), n_designs=len(designs),
               standing_without_design=missing,
               n_assays=int(designs.assay_key.nunique()) if len(designs) else 0,
               median_n_per_group=float(np.nanmedian(power.n_per_group_80pc)) if len(power) else None,
               pan_essential_targets=ess[ess.call.str.startswith("pan-essential")].gene.tolist() if len(ess) else []),
          open(OUT / "summary.json", "w"), indent=1)
print(json.dumps(json.load(open(OUT / "summary.json")), indent=1))
