"""08_discovery stage 6: discovery-biologic-study-index (IPF project, operational project 94) and
discovery-biologic-category-resonance against the bioLOGIC curated categories (all *_lab_categories tables,
panglaodb, mysigdb_sc_sig; UK_Biobank_GWAS reported separately as an in-house GWAS proxy).

Hypergeometric test per (query list, category); background panel = curated categories of the archive used as
queries (up to 2,000 sampled) + the project 578 per-cell-type IPF lists; resonance = log2((hit_rate_mine + a) /
(bg_rate + a)), a = 1/n_panel. Reported link: q < 0.05 and resonance > 1; bg_rate >= 0.25 -> 'generic'.
Runs as a Slurm job. Reads the discovery contract and the read-only DB dumps; writes workdir/08_discovery only.
"""
import re, json
from pathlib import Path
import numpy as np, pandas as pd
from scipy import sparse, stats
from statsmodels.stats.multitest import multipletests

PROJ = Path("/nemo/stp/babs/working/boeings/projects/yunemvam/brintha.selvarajah/632_snRNAseq_IPF_GSE286182")
W = PROJ / "workdir/08_discovery"
BIO, INP, WRK = W / "biologic", W / "discovery/input", W / "discovery/work"
REF578 = PROJ / "data/reference_IPF578_dge_full"   # copy of project 578 analysis_V2/dge/full, see PROVENANCE.txt
PADJ, LFC, MINQ, CMIN, CMAX, RAWP = 0.05, 0.5, 10, 10, 500, 0.01
rng = np.random.default_rng(632)

# ---- study index (IPF project) ---------------------------------------------------------------------------------
ex = pd.read_csv(BIO / "ipf_experiments.csv")
tabs = pd.read_csv(BIO / "all_tables.csv").rename(columns=str.lower)
tabs = tabs[~tabs.table_name.str.contains("_bak", case=False)]
idx = []
for _, e in ex.iterrows():
    t = tabs[tabs.table_name.str.startswith(f"{e.experiment_code}_")]
    idx.append({"experiment_id": e.id, "experiment_code": e.experiment_code, "name": e["name"],
                "lead_scientist": e.lead_scientist, "n_data_tables": len(t),
                "has_gene_table": bool(t.table_name.str.contains("rna_seq_table").any()),
                "schema": ",".join(sorted(t.table_schema.unique())),
                "role_here": {"GSE286182": "this study", "IPF": "cross-cohort reference (project 578 files)"}
                .get(e.experiment_code, "index record only (no data tables)")})
pd.DataFrame(idx).to_csv(WRK / "study_index_ipf.tsv", sep="\t", index=False)

# ---- universe and query lists ---------------------------------------------------------------------------------
con = pd.read_csv(INP / "contrasts.tsv", sep="\t")
U = sorted(con.symbol.dropna().unique()); gi = {g: i for i, g in enumerate(U)}
def lists_from(df, gcol, lcol, pcol, ccol, tag):
    out = {}
    s = df[(df[pcol] < PADJ) & (df[lcol].abs() >= LFC)]
    for (c, up), d in s.groupby([ccol, s[lcol] > 0]):
        genes = [gi[x] for x in d[gcol] if x in gi]
        if len(genes) >= MINQ:
            out[f"{tag}|{c}|{'up' if up else 'down'}"] = genes
    return out
mine = lists_from(con, "symbol", "logFC", "padj", "group", "632")
r = pd.read_csv(REF578 / "dge_results_long.csv")
ref578 = lists_from(r, "name", "lfc", "adj_pval", "contrast", "578")

# ---- categories ------------------------------------------------------------------------------------------------
cat = pd.read_csv(BIO / "categories_long.tsv", sep="\t", dtype=str)
cat = cat.dropna(subset=["genes"])
def parse(s):
    return {gi[g] for g in (x.strip().upper() for x in re.split(r"[,;\s]+", s)) if g in gi}
cat["members"] = cat.genes.map(parse)
cat["n_in_U"] = cat.members.map(len)
cat = cat[(cat.n_in_U >= CMIN) & (cat.n_in_U <= CMAX)].reset_index(drop=True)
gwas = cat[cat.source_table == "UK_Biobank_GWAS"].reset_index(drop=True)
cat = cat[cat.source_table != "UK_Biobank_GWAS"].reset_index(drop=True)
print("categories in range:", len(cat), " GWAS sets:", len(gwas), " my lists:", len(mine), " 578 lists:", len(ref578))

def matrix(sets, n):
    rows, cols = [], []
    for j, s in enumerate(sets):
        rows += list(s); cols += [j] * len(s)
    return sparse.csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, len(sets)))

def hyper(qsets, cdf):
    Q = matrix(qsets, len(U)); C = matrix(cdf.members.tolist(), len(U))
    K = (Q.T @ C).toarray()
    N = np.array([len(s) for s in qsets])[:, None]; n = cdf.n_in_U.values[None, :]
    return K, stats.hypergeom.sf(K - 1, len(U), n, N)

# background panel
pool = cat.index.to_numpy()
panel_idx = rng.choice(pool, size=min(2000, len(pool)), replace=False)
panel = [cat.members[i] for i in panel_idx] + list(ref578.values())
_, Pbg = hyper(panel, cat)
for row, ci in enumerate(panel_idx):          # a category is not evidence for itself
    Pbg[row, ci] = np.nan
bg_rate = np.nanmean(Pbg < RAWP, axis=0); a = 1 / len(panel)

names = list(mine); K, P = hyper([set(mine[k]) for k in names], cat)
hit_rate = (P < RAWP).mean(axis=0)
resonance = np.log2((hit_rate + a) / (bg_rate + a))
rows = []
for i, q in enumerate(names):
    qv = multipletests(P[i], method="fdr_bh")[1]
    for j in np.where(qv < 0.05)[0]:
        rows.append({"query": q, "celltype": q.split("|")[1], "direction": q.split("|")[2],
                     "source_table": cat.source_table[j], "cat_id": cat.cat_id[j], "cat_name": cat.cat_name[j],
                     "cat_size_in_U": cat.n_in_U[j], "overlap": int(K[i, j]), "query_size": len(mine[q]),
                     "p": P[i, j], "q": qv[j], "bg_rate": round(bg_rate[j], 4),
                     "resonance": round(resonance[j], 3),
                     "scope_lab": "same (Literature / IPF)" if cat.source_table[j] == "sc_lab_categories" else "different",
                     "class": "generic" if bg_rate[j] >= 0.25 else ("link" if resonance[j] > 1 else "below resonance")})
hits = pd.DataFrame(rows).sort_values(["class", "q"])
hits.to_csv(WRK / "category_resonance_hits.tsv", sep="\t", index=False)
pd.DataFrame({"source_table": cat.source_table, "cat_id": cat.cat_id, "cat_name": cat.cat_name, "bg_rate": bg_rate}
             ).to_csv(WRK / "category_background.tsv", sep="\t", index=False)

# in-house GWAS proxy (UK Biobank sets in bioLOGIC) - reported, not scored for resonance
grow = []
if len(gwas):
    Kg, Pg = hyper([set(mine[k]) for k in names], gwas)
    for i, q in enumerate(names):
        qv = multipletests(Pg[i], method="fdr_bh")[1]
        for j in np.where(Pg[i] < 0.01)[0]:
            grow.append({"query": q, "gwas_set": gwas.cat_name[j], "overlap": int(Kg[i, j]),
                         "genes": ",".join(sorted(U[g] for g in set(mine[q]) & gwas.members[j])),
                         "p": Pg[i, j], "q": qv[j]})
pd.DataFrame(grow).to_csv(WRK / "ukbb_gwas_overlap.tsv", sep="\t", index=False)
summ = {"categories_tested": int(len(cat)), "panel_size": len(panel), "my_lists": len(names),
        "hits_q05": int(len(hits)), "links": int((hits["class"] == "link").sum()) if len(hits) else 0,
        "generic": int((hits["class"] == "generic").sum()) if len(hits) else 0, "gwas_rows_p01": len(grow)}
(W / "discovery/run/stage_6_summary.json").write_text(json.dumps(summ, indent=2)); print(summ)
