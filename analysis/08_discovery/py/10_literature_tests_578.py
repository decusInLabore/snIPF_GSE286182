"""08_discovery chapter 13-14: re-test the literature hypotheses in the three independent cohorts of project 578.

Reference: project 578 integrated whole-cell scRNA-seq object (GSE136831 Adams 2020, GSE135893 Habermann 2020,
GSE128033 Morse 2019). READ ONLY, read in place, never copied or modified (analyst decision 2026-12-22); the md5 is
checked before and after. Only gene programmes are re-tested: cell-type proportions are NOT, because whole-cell
dissociation biases them (analyst decision 2026-12-23).

Model (same for every test): donor pseudobulks (log2 CPM, >= 10 cells) of the matched cell type; module score =
mean over the genes of the set (ratio tests: numerator minus denominator); score ~ condition + cohort by OLS, plus
the per-cohort difference. The empirical p compares the pooled coefficient with 50 expression-matched random gene
sets of the same size. Replication = pooled p < 0.05 in the direction predicted by the literature AND >= 2 of 3
cohorts with the same sign.

Outputs ($WS, default workdir/08_discovery/literature_tests)
  hypothesis_tests_578.csv   one row per hypothesis x test x cell type (pooled + per-cohort columns)
  reference_md5_578.json     md5 before and after, cell counts per matched label
"""
import json, os, sys
from pathlib import Path
import numpy as np
import pandas as pd
import yaml

PROJ = Path("/nemo/stp/babs/working/boeings/projects/yunemvam/brintha.selvarajah/632_snRNAseq_IPF_GSE286182")
MOD = PROJ / "scripts/snIPF_GSE286182/analysis/08_discovery"
sys.path.insert(0, str(PROJ / "scripts/snIPF_GSE286182/analysis/claude_skills/bahler-discriminating-tests/scripts"))
import tier2_checks as t2  # read_reference / Reference: the same read-only reader used by book 10

OUT = Path(os.environ.get("WS", PROJ / "workdir/08_discovery/literature_tests")); OUT.mkdir(parents=True, exist_ok=True)
H = yaml.safe_load(open(MOD / "literature_hypotheses.yaml"))
T = yaml.safe_load(open(PROJ / "scripts/snIPF_GSE286182/design/SNIPF632.bahler_hypothesis_scan.yaml"))["tier2_reference"]
REF = Path(T["object"])
COLS = dict(cohort=T["columns"]["cohort"], donor=T["columns"]["donor"], condition=T["columns"]["condition"],
            celltype=T["columns"]["celltype"])
AUTHOR_COL = "cta_author_harmonised"      # analyst decision 2026-12-23: labels for the cell types the HLCA column lacks
LEVELS = T["condition_levels"]
RNG = np.random.default_rng(0)
MIN_CELLS, MIN_DONORS, N_NULL = 10, 3, 200

md5_before = t2.verify_md5(REF, T["md5"])
obs, var, L = t2.read_reference(REF, list(dict.fromkeys(list(COLS.values()) + [AUTHOR_COL])), [T["layers"]["counts"]])
R = t2.Reference(obs, var, L[T["layers"]["counts"]], list(var), COLS, LEVELS)
author = obs[AUTHOR_COL].astype(str).values
print(f"reference: {obs.shape[0]:,} cells, {len(var):,} genes, {obs[COLS['cohort']].nunique()} cohorts")


def mask_for(ct632):
    m = H["map578"].get(ct632)
    if not m:
        return None, None
    labels = set(m["labels"])
    col = author if m["source"] == "author" else R.ct
    return np.isin(col, list(labels)), m


def ols_cohort(y: pd.Series, cond, coh):
    """y ~ condition + cohort; returns the condition coefficient, its p, and the per-cohort differences."""
    D = pd.get_dummies(pd.Series(coh), drop_first=True).astype(float).values
    X = np.column_stack([np.ones(len(cond)), cond.astype(float), D])
    beta, *_ = np.linalg.lstsq(X, y.values, rcond=None)
    resid = y.values - X @ beta
    dof = max(len(cond) - X.shape[1], 1)
    xtx = np.linalg.pinv(X.T @ X)
    se = float(np.sqrt((resid ** 2).sum() / dof * xtx[1, 1]))
    from scipy import stats as st
    p = float(2 * st.t.sf(abs(beta[1] / se), dof)) if se > 0 else np.nan
    per = {}
    for c in sorted(set(coh)):
        s = coh == c
        a, b = y.values[s & (cond == 1)], y.values[s & (cond == 0)]
        per[c] = float(a.mean() - b.mean()) if len(a) >= MIN_DONORS and len(b) >= MIN_DONORS else np.nan
    return float(beta[1]), se, p, per


rows = []
counts = {}
pb_cache = {}
for h in H["hypotheses"]:
    for ti, t in enumerate(h.get("tests", [])):
        if t["kind"] == "composition":
            continue
        for ct in t["celltypes"]:
            mask, m = mask_for(ct)
            if mask is None or mask.sum() < MIN_CELLS * MIN_DONORS * 2:
                continue
            if ct not in pb_cache:
                M = R.pb(mask, min_cells=MIN_CELLS)
                cond = (R.cond_of_donor.reindex(M.index).values == LEVELS[0]).astype(int)
                coh = R.cohort_of_donor.reindex(M.index).values
                pb_cache[ct] = (M, cond, coh)
                counts[ct] = dict(label_578="+".join(m["labels"]), source=m["source"], confidence=m["confidence"],
                                  n_cells=int(mask.sum()), n_donors=int(len(M)),
                                  n_ipf=int((cond == 1).sum()), n_control=int((cond == 0).sum()))
            M, cond, coh = pb_cache[ct]
            if (cond == 1).sum() < MIN_DONORS or (cond == 0).sum() < MIN_DONORS:
                continue
            up = [g for g in t["genes"] if g in M.columns]
            dn = [g for g in (t.get("genes_den") or []) if g in M.columns]
            if not up or (t.get("genes_den") and not dn):
                continue
            y = M[up].mean(1) - (M[dn].mean(1) if dn else 0)
            b, se, p, per = ols_cohort(y, cond, coh)
            # empirical null: expression-matched random sets of the same size
            mean_expr = M.mean(0)
            cut = mean_expr.rank(method="min") // max(int(round(len(mean_expr) / 24)), 1)
            pool = {bn: list(cut[cut == bn].index.difference(up)) for bn in cut.loc[up].unique()}
            null = []
            for _ in range(N_NULL):
                ns = [RNG.choice(pool[cut[g]]) for g in up if len(pool.get(cut[g], []))]
                if not ns:
                    continue
                yn = M[list(ns)].mean(1) - (M[dn].mean(1) if dn else 0)
                null.append(ols_cohort(yn, cond, coh)[0])
            p_emp = float((np.abs(null) >= abs(b)).mean()) if len(null) >= 20 else np.nan
            want = +1 if t["direction"] == "up" else -1
            signs = [np.sign(v) for v in per.values() if np.isfinite(v)]
            solid = bool(p < 0.05 and np.isfinite(p_emp) and p_emp < 0.05)
            repl = bool(solid and np.sign(b) == want and sum(s == want for s in signs) >= 2)
            # a result that is solid but points the OTHER way is not "no replication": it replicates the opposite
            repl_opp = bool(solid and np.sign(b) == -want and sum(s == -want for s in signs) >= 2)
            direction = ("as published" if np.sign(b) == want else "opposite to published") if solid else "not resolved"
            rows.append(dict(hypothesis_id=h["id"], area=h["area"], title=h["title"], test_i=ti,
                             label=t.get("label", ""), predicted=t["direction"], celltype=ct,
                             label_578=counts[ct]["label_578"], confidence=counts[ct]["confidence"],
                             n_genes=len(up), n_ipf=counts[ct]["n_ipf"], n_control=counts[ct]["n_control"],
                             effect=b, se=se, p=p, p_emp=p_emp, replicated=repl,
                             replicated_opposite=repl_opp, direction_578=direction,
                             n_cohorts_same_sign=int(sum(s == want for s in signs)),
                             **{f"effect_{c}": v for c, v in per.items()}))

res = pd.DataFrame(rows)
res.to_csv(OUT / "hypothesis_tests_578.csv", index=False)
md5_after = t2.verify_md5(REF, md5_before)
json.dump(dict(object=str(REF), md5_before=md5_before, md5_after=md5_after, unchanged=md5_before == md5_after,
               celltypes=counts, n_tests=len(res), n_replicated=int(res.replicated.sum()) if len(res) else 0),
          open(OUT / "reference_md5_578.json", "w"), indent=1)
print(f"{len(res)} tests, {int(res.replicated.sum()) if len(res) else 0} replicated as published, "
      f"{int(res.replicated_opposite.sum()) if len(res) else 0} replicated in the opposite direction; "
      f"reference unchanged: {md5_before == md5_after}")
