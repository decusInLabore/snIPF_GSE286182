"""08_discovery, focus topic 3 (analyst request 2026-12-21): function hypotheses for the Bähler "priority unstudied"
genes from book 07, by guilt by association in the IPF data.

Inputs (read only): patient-level pseudobulk raw counts (workdir/08_discovery/decontx_check/counts/pb, same
pseudobulks and filters as book 03), book 07 gene ranking, project gene sets, and the 08 metabolic modules.
Method:
  * log2 CPM per pseudobulk; genes with mean log2CPM >= 1 kept; each gene centred within cell type, so remaining
    covariation is donor / disease driven and not cell identity.
  * candidates: book-07 genes with >= 1 significant hit (n_hits > 0), detected after filtering.
  * per candidate: Pearson r of centred profiles against all genes; top 100 positive partners -> hypergeometric ORA
    (Hallmark, Pathways, GO-BP sets of 15-500 genes, metabolic modules); background = expressed genes.
  * null: the same for 200 random expressed genes matched to no candidate, giving an empirical rate of
    "any set at q < 0.05" to calibrate how informative an annotation is.
Outputs ($WS, default workdir/08_discovery/bahler_coexp): partners_top.csv, ora_results.csv, module_corr.csv,
null_calibration.json, summary.json.
"""
import json, os
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests

PROJ = Path("/nemo/stp/babs/working/boeings/projects/yunemvam/brintha.selvarajah/632_snRNAseq_IPF_GSE286182")
PB = PROJ / "workdir/08_discovery/decontx_check/counts/pb"
GS = PROJ / "workdir/analysis/genesets"
BAH = PROJ / "workdir/07_bahler_gene_scan/geosketch/gene_ranking.tsv"
MOD = PROJ / "workdir/08_discovery/metab_fib/module_definitions.csv"
OUT = Path(os.environ.get("WS", PROJ / "workdir/08_discovery/bahler_coexp")); OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(632)

X = mmread(PB / "counts.mtx").tocsc().astype(float)      # genes x pseudobulks
genes = pd.read_csv(PB / "genes.txt", header=None)[0].values
cd = pd.read_csv(PB / "coldata.csv")
assert X.shape == (len(genes), len(cd))
X = X.toarray()
lib = X.sum(0)
L = np.log2(X / lib * 1e6 + 1)
keep = L.mean(1) >= 1
excl = np.array([g.startswith(("MT-", "IGH", "IGK", "IGL", "RPL", "RPS")) for g in genes])
keep &= ~excl
L, genes = L[keep], genes[keep]
ct = cd.group.str.split("|").str[0].values
R = L.copy()
for c in np.unique(ct):
    m = ct == c
    R[:, m] -= R[:, m].mean(1, keepdims=True)
Z = R - R.mean(1, keepdims=True)
Z /= np.linalg.norm(Z, axis=1, keepdims=True) + 1e-12
gi = {g: i for i, g in enumerate(genes)}
print(f"pseudobulks {L.shape[1]}, cell types {len(np.unique(ct))}, expressed genes {len(genes)}")


def read_gmt(p):
    out = {}
    for line in open(p):
        f = line.rstrip("\n").split("\t")
        out[f[0]] = set(f[2:])
    return out


sets = {}
for name, fn in [("Hallmark", "Hallmark_Signatures.gmt"), ("Pathways", "Pathways.gmt"), ("GO-BP", "GO_BP.gmt")]:
    for k, v in read_gmt(GS / fn).items():
        v = v & set(genes)
        if 15 <= len(v) <= 500:
            sets[(name, k)] = v
mods = pd.read_csv(MOD).groupby("module").gene.apply(set).to_dict()
for k, v in mods.items():
    v = v & set(genes)
    if len(v) >= 3:
        sets[("metabolic_module", k)] = v
bg = len(genes)


def ora(partners):
    ps = set(partners); n = len(ps); rows = []
    for (col, k), v in sets.items():
        o = len(ps & v)
        if o < 3:
            continue
        rows.append((col, k, len(v), o, o / (n * len(v) / bg), hypergeom.sf(o - 1, bg, len(v), n), ",".join(sorted(ps & v)[:12])))
    r = pd.DataFrame(rows, columns=["collection", "gene_set", "set_size", "overlap", "fold", "p", "genes"])
    if len(r):
        r["padj"] = multipletests(r.p, method="fdr_bh")[1]   # BH within candidate (over tested sets)
    return r


def partners(g, k=100):
    r = Z @ Z[gi[g]]
    r[gi[g]] = -np.inf
    o = np.argsort(-r)[:k]
    return genes[o], r[o], r


rk = pd.read_csv(BAH, sep="\t")
cand = rk[(rk.n_hits > 0) & rk.gene.isin(gi)].copy()
print("candidates", len(cand))
P, O, MC = [], [], []
for _, row in cand.iterrows():
    g = row.gene
    pg, pr, rall = partners(g)
    P.append(pd.DataFrame({"gene": g, "rank_partner": range(1, 21), "partner": pg[:20], "r": pr[:20]}))
    o = ora(pg)
    if len(o):
        O.append(o.assign(gene=g))
    for m, v in mods.items():
        idx = [gi[x] for x in v if x in gi and x != g]
        if len(idx) >= 3:
            MC.append(dict(gene=g, module=m, n=len(idx), mean_r=float(np.mean(rall[idx])), max_r=float(np.max(rall[idx]))))
pd.concat(P).to_csv(OUT / "partners_top.csv", index=False)
ores = pd.concat(O) if O else pd.DataFrame()
ores.sort_values(["gene", "p"]).to_csv(OUT / "ora_results.csv", index=False)
mc = pd.DataFrame(MC)
# z of a module's mean r against the gene's distribution of mean r over random gene sets of the same size
mc.to_csv(OUT / "module_corr.csv", index=False)

# null calibration: random expressed genes (not candidates)
pool = np.setdiff1d(genes, cand.gene.values)
hits = []
for g in rng.choice(pool, 200, replace=False):
    o = ora(partners(g)[0])
    hits.append(int(len(o) and (o.padj < 0.05).any()))
null = dict(n_random=200, frac_any_set_q05=float(np.mean(hits)))
(OUT / "null_calibration.json").write_text(json.dumps(null))
cand_any = ores.groupby("gene").padj.min().lt(0.05).reindex(cand.gene).fillna(False) if len(ores) else pd.Series(dtype=bool)
summ = dict(n_pseudobulks=int(L.shape[1]), n_expressed_genes=int(bg), n_candidates=int(len(cand)),
            frac_candidates_any_set_q05=float(cand_any.mean()), null=null)
(OUT / "summary.json").write_text(json.dumps(summ, indent=1))
print(json.dumps(summ, indent=1))
