"""08_discovery chapter 15: DepMap / CCLE as a mechanistic prior for the metabolic leads of chapters 13-14.

Data (public, downloaded by py/08_depmap_download.py into data/reference_depmap_24Q4, md5 in manifest.tsv):
  DepMap 24Q4 Public  Model.csv, CRISPRGeneEffect.csv (Chronos), OmicsExpressionProteinCodingGenesTPMLogp1.csv
  PRISM 24Q2          Repurposing_Public_24Q2_LFC_COLLAPSED.csv + treatment metadata
  CCLE metabolomics   Li et al. 2019 Nat Med (PMID 31068703), 225 metabolites x 928 lines

WHAT THIS CAN AND CANNOT SAY. DepMap holds 42 non-cancer fibroblast models, 6 of them lung, but only ONE fibroblast
model (Hs 729, not lung) has a CRISPR screen. So no dependency can be read off lung fibroblasts directly. Everything
here is a prior from cancer and immortalised lines in 2D culture, not a measurement in fibrotic lung:
  1 tractability   is a candidate enzyme essential in nearly every line (a poor drug target) or dispensable?
  2 co-dependency  which genes share a knock-out profile with each lead enzyme: data-driven pathway wiring
  3 co-expression  in the fibroblast and mesenchymal lines, does the lead enzyme travel with the rest of its module?
  4 metabolite     does expression of the module predict the matching metabolite in CCLE (transcript -> metabolite)?
  5 compounds      which PRISM compounds hit the lead genes' pathways (names only; no efficacy claim)

Outputs ($WS, default workdir/08_discovery/depmap)
  lead_genes.csv            the lead genes taken from the chapter 13-14 verdicts, with why each was chosen
  essentiality.csv          per lead gene: mean/median Chronos, fraction of lines dependent, common-essential call
  codependency.csv          top co-dependent genes per lead gene (Pearson over screened lines)
  module_coexpression.csv   module coherence in fibroblast / mesenchymal lines vs all lines
  metabolite_links.csv      module score vs metabolite level across CCLE lines (Spearman, BH within module)
  prism_compounds.csv       PRISM compounds annotated against the lead pathways
  model_coverage.csv        which fibroblast models exist and what data they have
  summary.json
"""
import json, os
from pathlib import Path
import numpy as np
import pandas as pd
import yaml
from scipy import stats
from statsmodels.stats.multitest import multipletests

PROJ = Path("/nemo/stp/babs/working/boeings/projects/yunemvam/brintha.selvarajah/632_snRNAseq_IPF_GSE286182")
MOD = PROJ / "scripts/snIPF_GSE286182/analysis/08_discovery"
DM = PROJ / "data/reference_depmap_24Q4"
LIT = PROJ / "workdir/08_discovery/literature_tests"
OUT = Path(os.environ.get("WS", PROJ / "workdir/08_discovery/depmap")); OUT.mkdir(parents=True, exist_ok=True)
H = yaml.safe_load(open(MOD / "literature_hypotheses.yaml"))
HYP = {h["id"]: h for h in H["hypotheses"]}

# ------------------------------------------------------------------------------------------------ lead genes
ver = pd.read_csv(LIT / "hypothesis_verdicts_632.csv")
r578 = pd.read_csv(LIT / "hypothesis_tests_578.csv")
rep = set(map(tuple, r578.loc[r578.replicated, ["hypothesis_id", "test_i", "celltype"]].values))
leads = []
for _, v in ver.iterrows():
    if v.verdict not in ("support", "contradict"):
        continue
    h = HYP[v.hypothesis_id]
    t = h["tests"][int(v.test_i)]
    if h["area"] != "metabolism":
        continue
    why = f"{v.verdict} in {v.celltype}" + (" and replicated in the 578 cohorts"
                                            if (v.hypothesis_id, v.test_i, v.celltype) in rep else "")
    for g in t["genes"] + (t.get("genes_den") or []):
        leads.append(dict(gene=g, hypothesis_id=v.hypothesis_id, title=h["title"], celltype=v.celltype,
                          module=t.get("label", "") or h["title"], verdict=v.verdict, why=why))
leads = pd.DataFrame(leads).drop_duplicates(["gene", "hypothesis_id", "celltype"])
leads.to_csv(OUT / "lead_genes.csv", index=False)
LEAD_GENES = sorted(leads.gene.unique())
MODULES = {f"{hid}:{m}": sorted(set(g.gene)) for (hid, m), g in leads.groupby(["hypothesis_id", "module"])}
print(f"{len(LEAD_GENES)} lead genes from {leads.hypothesis_id.nunique()} decided metabolic hypotheses")

# ------------------------------------------------------------------------------------------------ models
model = pd.read_csv(DM / "Model.csv", low_memory=False)
fib = model[(model.OncotreeLineage == "Fibroblast") | (model.OncotreeLineage.isin(["Soft Tissue", "Pleura"]))]


def read_wide(path, want):
    """read a DepMap wide matrix keeping only the requested gene columns (headers are 'SYMBOL (entrez)')."""
    head = pd.read_csv(path, nrows=0)
    keep = {c: c.split(" (")[0] for c in head.columns[1:] if c.split(" (")[0] in want}
    df = pd.read_csv(path, usecols=[head.columns[0]] + list(keep), low_memory=False)
    df = df.rename(columns={head.columns[0]: "ModelID", **keep}).set_index("ModelID")
    return df.loc[:, ~df.columns.duplicated()]


ce_head = pd.read_csv(DM / "CRISPRGeneEffect.csv", nrows=0)
all_crispr_genes = {c.split(" (")[0] for c in ce_head.columns[1:]}
CE = read_wide(DM / "CRISPRGeneEffect.csv", set(LEAD_GENES))
EXP = read_wide(DM / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", set(LEAD_GENES))
cov = model.assign(has_crispr=model.ModelID.isin(CE.index), has_expression=model.ModelID.isin(EXP.index))
cov[cov.OncotreeLineage.isin(["Fibroblast", "Normal"])][
    ["ModelID", "CellLineName", "OncotreeLineage", "OncotreeSubtype", "has_crispr", "has_expression"]
].to_csv(OUT / "model_coverage.csv", index=False)
n_fib_screened = int(cov[(cov.OncotreeLineage == "Fibroblast") & cov.has_crispr].shape[0])
print(f"{CE.shape[1]} lead genes in CRISPR ({CE.shape[0]} lines); fibroblast models screened: {n_fib_screened}")

# ------------------------------------------------------------------------------------------------ 1 tractability
rows = []
for g in CE.columns:
    s = CE[g].dropna()
    rows.append(dict(gene=g, n_lines=len(s), mean_chronos=s.mean(), median_chronos=s.median(),
                     frac_dependent=float((s < -0.5).mean()), frac_strong=float((s < -1.0).mean()),
                     call=("pan-essential (poor target: needed by nearly every line)" if (s < -0.5).mean() > 0.9 else
                           "selectively essential" if (s < -0.5).mean() > 0.1 else
                           "largely dispensable in culture")))
ess = pd.DataFrame(rows).merge(leads.groupby("gene").agg(hypotheses=("hypothesis_id", lambda s: ",".join(sorted(set(s)))),
                                                         modules=("module", lambda s: "; ".join(sorted(set(s))))),
                               on="gene", how="left").sort_values("frac_dependent", ascending=False)
ess.to_csv(OUT / "essentiality.csv", index=False)

# ------------------------------------------------------------------------------------------------ 2 co-dependency
CE_ALL = pd.read_csv(DM / "CRISPRGeneEffect.csv", low_memory=False).rename(columns={ce_head.columns[0]: "ModelID"}).set_index("ModelID")
CE_ALL.columns = [c.split(" (")[0] for c in CE_ALL.columns]
CE_ALL = CE_ALL.loc[:, ~CE_ALL.columns.duplicated()]
keep = CE_ALL.columns[CE_ALL.std() > 0.1]
A = CE_ALL[keep].apply(lambda c: c.fillna(c.mean()))
Az = (A - A.mean()) / A.std().replace(0, np.nan)
rows = []
for g in [g for g in LEAD_GENES if g in Az.columns and CE[g].std() > 0.1 if g in CE]:
    r = (Az.T @ Az[g]) / (len(Az) - 1)
    top = r.drop(g).sort_values(ascending=False).head(10)
    for partner, v in top.items():
        rows.append(dict(gene=g, partner=partner, r=float(v),
                         hypotheses=",".join(sorted(set(leads[leads.gene == g].hypothesis_id)))))
pd.DataFrame(rows).to_csv(OUT / "codependency.csv", index=False)

# ------------------------------------------------------------------------------------------------ 3 module coherence
mes = set(model[model.OncotreeLineage.isin(["Fibroblast", "Soft Tissue", "Pleura", "Bone"])].ModelID)
rows = []
for name, genes in MODULES.items():
    gs = [g for g in genes if g in EXP.columns]
    if len(gs) < 3:
        continue
    for label, idx in (("all lines", EXP.index), ("fibroblast / mesenchymal", EXP.index.intersection(list(mes)))):
        M = EXP.loc[idx, gs].dropna(axis=1, how="all")
        if len(M) < 20 or M.shape[1] < 3:
            continue
        C = M.corr()
        off = C.values[np.triu_indices_from(C.values, 1)]
        rows.append(dict(module=name, lines=label, n_lines=len(M), n_genes=M.shape[1],
                         mean_pairwise_r=float(np.nanmean(off))))
pd.DataFrame(rows).to_csv(OUT / "module_coexpression.csv", index=False)

# ------------------------------------------------------------------------------------------------ 4 metabolites
met = pd.read_csv(DM / "CCLE_metabolomics_clean.csv").rename(columns={"Unnamed: 0": "ccle_name"})
lines = pd.read_csv(DM / "CCLE_metabolomics_lines.csv")
name2id = model.set_index("StrippedCellLineName").ModelID.to_dict()
met["stripped"] = met.ccle_name.str.split("_").str[0]
met["ModelID"] = met.stripped.map(name2id)
met = met.dropna(subset=["ModelID"]).set_index("ModelID")
met = met.drop(columns=[c for c in ("ccle_name", "stripped") if c in met.columns])
met = met[~met.index.duplicated()]                       # one row per model (CCLE lists some lines twice)
shared = EXP.index[~EXP.index.duplicated()].intersection(met.index)
rows = []
for name, genes in MODULES.items():
    gs = [g for g in genes if g in EXP.columns]
    if len(gs) < 3 or len(shared) < 50:
        continue
    z = ((EXP.loc[shared, gs] - EXP.loc[shared, gs].mean()) / EXP.loc[shared, gs].std().replace(0, np.nan)).mean(1)
    sub = []
    for m in met.columns:
        y = pd.to_numeric(met.loc[shared, m], errors="coerce")
        ok = y.notna() & z.notna()
        if ok.sum() < 50:
            continue
        rho, p = stats.spearmanr(z[ok], y[ok])
        sub.append(dict(module=name, metabolite=m, rho=float(rho), p=float(p), n_lines=int(ok.sum())))
    if sub:
        s = pd.DataFrame(sub)
        s["padj"] = multipletests(s.p, method="fdr_bh")[1]
        rows.append(s)
mlink = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
if len(mlink):
    mlink.sort_values(["module", "padj"]).to_csv(OUT / "metabolite_links.csv", index=False)

# ------------------------------------------------------------------------------------------------ 5 compounds
cmp_p = DM / "Repurposing_Public_24Q2_Extended_Primary_Compound_List.csv"
tr = pd.read_csv(cmp_p, low_memory=False) if cmp_p.exists() else pd.DataFrame()
tcol = next((c for c in tr.columns if "target" in c.lower()), None)
ncol = next((c for c in tr.columns if "name" in c.lower()), None)
if tcol is None or ncol is None:
    hit, cols = pd.DataFrame(columns=["name", "target"]), ["name", "target"]
else:
    tr[tcol] = tr[tcol].fillna("")
    hit = tr[tr[tcol].apply(lambda s: any(g in [x.strip() for x in str(s).replace("|", ",").split(",")] for g in LEAD_GENES))]
    cols = [c for c in [ncol, tcol] + [c for c in tr.columns if "moa" in c.lower()] if c in hit.columns]
hit[cols].drop_duplicates().to_csv(OUT / "prism_compounds.csv", index=False)

json.dump(dict(n_lead_genes=len(LEAD_GENES), n_in_crispr=int(CE.shape[1]), n_models=int(len(model)),
               n_fibroblast_models=int((model.OncotreeLineage == "Fibroblast").sum()),
               n_fibroblast_models_screened=n_fib_screened,
               n_lung_fibroblast_models=int(((model.OncotreeLineage == "Fibroblast") &
                                             (model.OncotreeSubtype.astype(str).str.contains("Lung"))).sum()),
               n_pan_essential=int((ess.call.str.startswith("pan-essential")).sum()),
               n_selective=int((ess.call == "selectively essential").sum()),
               n_metabolite_links=int((mlink.padj < 0.05).sum()) if len(mlink) else 0,
               n_prism_compounds=int(len(hit)), n_ccle_lines_shared=int(len(shared))),
          open(OUT / "summary.json", "w"), indent=1)
print(json.dumps(json.load(open(OUT / "summary.json")), indent=1))
