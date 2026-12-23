"""08_discovery chapter 13-14: test the published hypotheses of literature_hypotheses.yaml on this dataset (632).

Three lenses per test, all on existing full-object pseudobulks (book 10 chapter 00b; nothing upstream is read or changed):
  A  disease      patient-level pseudobulks, IPF vs Control (decontX counts; raw counts for the ambient flag)
  B  early        core-level pseudobulks, least-fibrotic IPF cores (grade Mild) vs Control cores
  C  gradient     core-level pseudobulks of IPF cores only, score ~ fibrosis (surface density), subject as a random
                  effect (statsmodels MixedLM); the direction is "more fibrotic = higher score"
Scores: mean log2 CPM z-scored across the pseudobulks of one cell type, minus the mean of 200 expression-matched
random genes (empirical null; the same matching as scanpy score_genes). Ratio tests use mean(num) - mean(den).
Composition: share of the cell type among the nuclei of the core (632 only; analyst decision 2026-12-23).

Outputs ($WS, default workdir/08_discovery/literature_tests)
  hypothesis_tests_632.csv     one row per hypothesis x test x cell type x lens
  hypothesis_verdicts_632.csv  one row per hypothesis x test x cell type: support / contradict / inconclusive + timing
  composition_tests.csv        cell-type share per core: IPF vs control, mild vs control, gradient within IPF
  celltype_of_gene.csv         GWAS risk genes and blood biomarkers: which cell type expresses them, and the trend
  summary.json
"""
import json, os
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scipy.io as sio
import yaml
from scipy import stats
from statsmodels.regression.mixed_linear_model import MixedLM
from statsmodels.stats.multitest import multipletests

PROJ = Path("/nemo/stp/babs/working/boeings/projects/yunemvam/brintha.selvarajah/632_snRNAseq_IPF_GSE286182")
MOD = PROJ / "scripts/snIPF_GSE286182/analysis/08_discovery"
IN = PROJ / "workdir/10_bahler_hypothesis_scan/full/inputs"
OUT = Path(os.environ.get("WS", PROJ / "workdir/08_discovery/literature_tests")); OUT.mkdir(parents=True, exist_ok=True)
H = yaml.safe_load(open(MOD / "literature_hypotheses.yaml"))
SAMPLES = pd.read_csv(PROJ / "scripts/snIPF_GSE286182/design/SNIPF632.samples.csv")
RNG = np.random.default_rng(0)
N_CTRL, MIN_CELLS, MIN_UNITS, N_NULL = 400, 20, 4, 200


# ------------------------------------------------------------------------------------------------ pseudobulk loading
def load_pb(d: Path):
    cnt = sio.mmread(d / "pb" / "counts.mtx").tocsc()           # genes x pseudobulks
    genes = pd.Index(pd.read_csv(d / "pb" / "genes.txt", header=None)[0].astype(str))
    cd = pd.read_csv(d / "pb" / "coldata.csv")
    lib = np.asarray(cnt.sum(0)).ravel()
    return cnt.tocsr(), genes, cd, lib


def logcpm(cnt, lib, gi, cols):
    """log2 CPM of the gene rows `gi` for the pseudobulk columns `cols` (dense, genes x units)."""
    X = cnt[gi][:, cols].toarray().astype(float)
    return np.log2(X / np.maximum(lib[cols], 1)[None, :] * 1e6 + 1)


def control_genes(mean_expr: pd.Series, genes, n=N_CTRL, n_bins=25):
    """expression-matched random control genes (scanpy score_genes binning)."""
    s = mean_expr[~mean_expr.index.duplicated()]
    cut = s.rank(method="min") // max(int(round(len(s) / (n_bins - 1))), 1)
    want = [g for g in genes if g in cut.index]
    if not want:
        return []
    per = max(int(np.ceil(n / len(want))), 1)
    ctrl = set()
    for b in cut.loc[want].unique():
        pool = np.array(cut[cut == b].index.difference(want))
        if len(pool):
            ctrl |= set(RNG.choice(pool, min(per * 3, len(pool)), replace=False))
    return sorted(ctrl)[:n]


# ------------------------------------------------------------------------------------------------ models
def ols_group(y, g):
    """two-group difference (mean(g==1) - mean(g==0)), Welch t test."""
    a, b = y[g == 1], y[g == 0]
    if len(a) < 3 or len(b) < 3:
        return None
    t = stats.ttest_ind(a, b, equal_var=False)
    return dict(effect=float(a.mean() - b.mean()), p=float(t.pvalue), n_a=len(a), n_b=len(b))


def within_subject_slope(y, x, grp):
    """Gradient model, used for EVERY cell type so that slopes and p values are comparable across rows.

    y and x are centred within each subject and fitted by OLS with n_subjects - 1 degrees of freedom. This removes
    between-patient differences, uses only the variation between cores of the same lung, is always defined, and is
    conservative. A mixed model with a random intercept was tried first and rejected: it failed to converge for
    several cell types (including both capillary types and ATII), so the cell types that did converge would have
    been compared against a different, less conservative test. The mixed-model estimate is kept alongside as a
    sensitivity value where it converges, and is never used for a verdict.
    """
    y, x, grp = np.asarray(y, float), np.asarray(x, float), np.asarray(grp)
    if len(set(grp)) < 3 or np.std(x) == 0:
        return None
    g = pd.Series(grp)
    yc = y - pd.Series(y).groupby(g).transform("mean").values
    xc = x - pd.Series(x).groupby(g).transform("mean").values
    if np.std(xc) == 0:
        return None
    b = float((xc @ yc) / (xc @ xc))
    resid = yc - b * xc
    dof = max(len(set(grp)) - 1, 1)
    se = float(np.sqrt((resid ** 2).sum() / dof / (xc @ xc)))
    p = float(2 * stats.t.sf(abs(b / se), dof)) if se > 0 else np.nan
    out = dict(effect=b, p=p, n_a=len(y), n_b=len(set(grp)), model="within-subject OLS")
    try:
        f = MixedLM(y, np.column_stack([np.ones(len(y)), x]), groups=grp).fit(reml=True, method="lbfgs")
        if np.isfinite(f.pvalues[1]):
            out["effect_mixed"], out["p_mixed"] = float(f.fe_params[1]), float(f.pvalues[1])
    except Exception:
        pass
    return out


def empirical_p(obs, null):
    null = np.asarray([v for v in null if np.isfinite(v)])
    if len(null) < 20 or not np.isfinite(obs):
        return np.nan
    return float((np.abs(null) >= abs(obs)).mean())


# ------------------------------------------------------------------------------------------------ set-up
DX, genes_dx, cd_dx, lib_dx = load_pb(IN / "dge_decontx")
RAW, genes_raw, cd_raw, lib_raw = load_pb(IN / "dge_rawcounts")
TR, genes_tr, cd_tr, lib_tr = load_pb(IN / "trend")
for cd in (cd_dx, cd_raw):
    cd["celltype"] = cd.group.str.split("|").str[0]
    cd["condition"] = cd.group.str.split("|").str[1]
core = cd_tr[cd_tr.level == "core"].copy()
grade = SAMPLES.set_index("sampleName").meta_FibrosisGrade
core["grade"] = grade.reindex(core.unit).values
core["is_ipf"] = core.grade.isin(["Mild", "Intermediate", "Advanced"])
mild = core[core.grade == "Mild"]
N_MILD_DONORS = int(mild.subject.nunique())
print(f"{len(cd_dx):,} patient and {len(core):,} core pseudobulks; "
      f"{core.unit.nunique()} cores ({core[core.is_ipf].unit.nunique()} IPF); "
      f"lens B rests on {mild.unit.nunique()} Mild cores from {N_MILD_DONORS} IPF donors")

gpos_dx = {g: i for i, g in enumerate(genes_dx)}
gpos_raw = {g: i for i, g in enumerate(genes_raw)}
gpos_tr = {g: i for i, g in enumerate(genes_tr)}
# mean expression per cell type (for control-gene matching), from the patient pseudobulks
mean_by_ct = {}
for ct, idx in cd_dx.groupby("celltype").groups.items():
    cols = cd_dx.index.get_indexer(idx)
    cols = cols[cd_dx.n_cells.values[cols] >= MIN_CELLS]
    if len(cols) < MIN_UNITS:
        continue
    M = np.asarray((DX[:, cols].sum(1))).ravel() / max(lib_dx[cols].sum(), 1) * 1e6
    mean_by_ct[ct] = pd.Series(np.log2(M + 1), index=genes_dx)


def score(cnt, lib, gpos, genes_up, cols, genes_dn=None):
    gi = [gpos[g] for g in genes_up if g in gpos]
    if not gi:
        return None
    s = logcpm(cnt, lib, gi, cols).mean(0)
    if genes_dn:
        gj = [gpos[g] for g in genes_dn if g in gpos]
        if not gj:
            return None
        s = s - logcpm(cnt, lib, gj, cols).mean(0)
    return s


def run_lenses(ct, genes_up, genes_dn, label):
    """the three lenses plus the null distribution and the ambient check for one gene set in one cell type."""
    rows = []
    ctrl = control_genes(mean_by_ct[ct], genes_up) if ct in mean_by_ct else []
    nsets = [list(RNG.choice(ctrl, min(len(genes_up), len(ctrl)), replace=False)) for _ in range(N_NULL)] if len(ctrl) >= 20 else []

    def one(lens, cnt, lib, gpos, cols, fit, extra):
        s = score(cnt, lib, gpos, genes_up, cols, genes_dn)
        if s is None:
            return
        r = fit(s)
        if r is None:
            return
        null = []
        for ns in nsets:
            sn = score(cnt, lib, gpos, ns, cols, genes_dn)
            rn = fit(sn) if sn is not None else None
            null.append(rn["effect"] if rn else np.nan)
        r.setdefault("model", ""); r.pop("effect_mixed", None); r.pop("p_mixed", None)
        rows.append(dict(celltype=ct, lens=lens, label=label, n_genes=sum(g in gpos for g in genes_up),
                         **r, p_emp=empirical_p(r["effect"], null), n_null=int(np.isfinite(null).sum()), **extra))

    # A: patient level, decontX, then the raw-count repeat for the ambient flag
    for src, cnt, lib, gpos, cd in (("decontX", DX, lib_dx, gpos_dx, cd_dx), ("raw", RAW, lib_raw, gpos_raw, cd_raw)):
        m = cd[(cd.celltype == ct) & (cd.n_cells >= MIN_CELLS)]
        if m.condition.nunique() < 2 or m.groupby("condition").size().min() < 3:
            continue
        cols = m.index.values
        g = (m.condition.values == "IPF").astype(int)
        one("A_disease" if src == "decontX" else "A_disease_rawcounts", cnt, lib, gpos, cols,
            lambda s: ols_group(s, g), dict(source=src))
    # B and C: core level (raw counts, the only layer the core pseudobulks hold)
    m = core[(core.celltype == ct) & (core.n_cells >= MIN_CELLS)]
    mb = m[(m.grade == "Mild") | (~m.is_ipf)]
    if len(mb) >= 2 * MIN_UNITS and mb.is_ipf.nunique() == 2 and mb.groupby("is_ipf").subject.nunique().min() >= 3:
        cols = mb.index.values
        gb = mb.is_ipf.values.astype(int)
        sub = mb.subject.values
        one("B_early", TR, lib_tr, gpos_tr, cols,
            lambda s: ols_group(pd.Series(s).groupby(sub).mean().values,
                                pd.Series(gb).groupby(sub).first().values),
            dict(source="raw"))
    mc = m[m.is_ipf]
    if len(mc) >= MIN_UNITS and mc.subject.nunique() >= 3:
        cols = mc.index.values
        x = -mc.SD.values  # higher = more fibrotic (surface density is negative-coded in book 02)
        x = (x - x.mean()) / (x.std() or 1)
        sub = mc.subject.values
        one("C_gradient", TR, lib_tr, gpos_tr, cols, lambda s: within_subject_slope(s, x, sub), dict(source="raw"))
    return rows


# ------------------------------------------------------------------------------------------------ hypothesis tests
res = []
for h in H["hypotheses"]:
    for ti, t in enumerate(h.get("tests", [])):
        if t["kind"] == "composition":
            continue
        up = t["genes"]; dn = t.get("genes_den")
        for ct in t["celltypes"]:
            for r in run_lenses(ct, up, dn, t.get("label", "")):
                res.append(dict(hypothesis_id=h["id"], area=h["area"], title=h["title"], test_i=ti,
                                kind=t["kind"], predicted=t["direction"], **r))
res = pd.DataFrame(res)
if len(res):
    for lens, idx in res.groupby("lens").groups.items():
        res.loc[idx, "padj"] = multipletests(res.loc[idx, "p"].fillna(1), method="fdr_bh")[1]
res.to_csv(OUT / "hypothesis_tests_632.csv", index=False)

# ------------------------------------------------------------------------------------------------ verdicts
ALPHA = 0.05
ver = []
for (hid, ti, ct), g in res.groupby(["hypothesis_id", "test_i", "celltype"]):
    g = g.set_index("lens")
    want = +1 if g.predicted.iloc[0] == "up" else -1
    def sig(l):
        """a lens counts only if its own p AND its empirical p against matched random gene sets are < alpha.
        A missing empirical p is NOT a pass: without a null the lens cannot decide anything."""
        if l not in g.index:
            return None
        r = g.loc[l]
        ok = (r.p < ALPHA) and np.isfinite(r.p_emp) and (r.p_emp < ALPHA)
        return np.sign(r.effect) if ok else 0
    a, b, c = sig("A_disease"), sig("B_early"), sig("C_gradient")
    hits = [s for s in (a, c) if s]
    if any(s == want for s in hits):
        verdict = "support"
    elif any(s == -want for s in hits):
        verdict = "contradict"
    else:
        verdict = "inconclusive"
    timing = ("early (already in the least fibrotic cores)" if b == want else
              "follows fibrosis" if c == want else
              "disease-wide, no gradient" if a == want else "")
    amb = ""
    if "A_disease" in g.index and "A_disease_rawcounts" in g.index:
        e_dx, e_raw = g.loc["A_disease"].effect, g.loc["A_disease_rawcounts"].effect
        if np.sign(e_dx) != np.sign(e_raw) or abs(e_dx) < 0.5 * abs(e_raw):
            amb = "ambient-sensitive: the decontX effect is smaller than or opposite to the raw-count effect"
    ver.append(dict(hypothesis_id=hid, test_i=ti, celltype=ct, title=g.title.iloc[0], area=g.area.iloc[0],
                    label=g.label.iloc[0], predicted=g.predicted.iloc[0], verdict=verdict, timing=timing,
                    ambient_flag=amb, n_genes=int(g.n_genes.iloc[0]),
                    effect_A=g.loc["A_disease"].effect if "A_disease" in g.index else np.nan,
                    p_A=g.loc["A_disease"].p if "A_disease" in g.index else np.nan,
                    effect_B=g.loc["B_early"].effect if "B_early" in g.index else np.nan,
                    p_B=g.loc["B_early"].p if "B_early" in g.index else np.nan,
                    effect_C=g.loc["C_gradient"].effect if "C_gradient" in g.index else np.nan,
                    p_C=g.loc["C_gradient"].p if "C_gradient" in g.index else np.nan,
                    padj_A=g.loc["A_disease"].padj if "A_disease" in g.index and "padj" in g.columns else np.nan,
                    padj_C=g.loc["C_gradient"].padj if "C_gradient" in g.index and "padj" in g.columns else np.nan,
                    p_emp_A=g.loc["A_disease"].p_emp if "A_disease" in g.index else np.nan,
                    p_emp_C=g.loc["C_gradient"].p_emp if "C_gradient" in g.index else np.nan,
                    model_C=g.loc["C_gradient"].get("model", "") if "C_gradient" in g.index else ""))
ver = pd.DataFrame(ver).sort_values(["area", "hypothesis_id", "celltype"])
ver.to_csv(OUT / "hypothesis_verdicts_632.csv", index=False)

# ------------------------------------------------------------------------------------------------ composition
tot = core.groupby("unit").n_cells.sum()
# a cell type absent from a core is a share of zero, not a missing value: fill the grid before testing, otherwise
# a rare population is compared only across the cores that happen to contain it
grid = pd.MultiIndex.from_product([sorted(core.celltype.unique()), sorted(core.unit.unique())], names=["celltype", "unit"])
cm = core.set_index(["celltype", "unit"]).reindex(grid).reset_index()
meta = core.drop_duplicates("unit").set_index("unit")[["subject", "SD", "grade", "is_ipf"]]
for c_ in ("subject", "SD", "grade", "is_ipf"):
    cm[c_] = meta[c_].reindex(cm.unit).values
cm["n_cells"] = cm.n_cells.fillna(0)
comp = cm.assign(share=cm.n_cells / tot.reindex(cm.unit).values)
rows = []
for ct, g in comp.groupby("celltype"):
    g = g.set_index("unit")
    y = np.log2(g.share + 1e-4)
    isipf = g.is_ipf.values.astype(int)
    r = ols_group(pd.Series(y.values).groupby(g.subject.values).mean().values,
                  pd.Series(isipf).groupby(g.subject.values).first().values)
    mb = g[(g.grade == "Mild") | (~g.is_ipf)]
    rb = (ols_group(pd.Series(np.log2(mb.share + 1e-4).values).groupby(mb.subject.values).mean().values,
                    pd.Series(mb.is_ipf.values.astype(int)).groupby(mb.subject.values).first().values)
          if mb.is_ipf.nunique() == 2 else None)
    mc = g[g.is_ipf]
    x = -mc.SD.values
    rc = within_subject_slope(np.log2(mc.share + 1e-4).values, (x - x.mean()) / (x.std() or 1), mc.subject.values) if len(mc) >= MIN_UNITS else None
    rows.append(dict(celltype=ct, mean_share_control=float(g[~g.is_ipf].share.mean()), mean_share_ipf=float(g[g.is_ipf].share.mean()),
                     effect_A=r["effect"] if r else np.nan, p_A=r["p"] if r else np.nan,
                     effect_B=rb["effect"] if rb else np.nan, p_B=rb["p"] if rb else np.nan,
                     effect_C=rc["effect"] if rc else np.nan, p_C=rc["p"] if rc else np.nan,
                     n_cores_present=int((g.n_cells > 0).sum()), n_cores=int(len(g))))
comp_res = pd.DataFrame(rows)
for c in ("A", "B", "C"):
    ok = comp_res[f"p_{c}"].notna()
    comp_res.loc[ok, f"padj_{c}"] = multipletests(comp_res.loc[ok, f"p_{c}"], method="fdr_bh")[1]
comp_res.sort_values("p_C").to_csv(OUT / "composition_tests.csv", index=False)

# ------------------------------------------------------------------------------------------------ which cell makes it
trend = pd.read_csv(IN / "trend/trend_results_long.csv")
dge = pd.read_csv(IN / "dge_decontx/dge_results_long.csv")
dge["celltype"] = dge.contrast.str.replace(r"^DGE_|_IPF_vs_.*$", "", regex=True)
look = sorted(set(H["gwas_genes"]) | set(H["biomarker_genes"]))
rows = []
for g in look:
    d = dge[dge.gene == g]
    if not len(d):
        continue
    t = trend[(trend.name == g) & (trend.analysis == "core_SD")].set_index("celltype")
    top = d.sort_values("baseMean", ascending=False).head(3)
    rows.append(dict(gene=g, kind="GWAS risk" if g in H["gwas_genes"] else "biomarker",
                     top_celltypes="; ".join(f"{r.celltype} ({r.baseMean:.0f})" for r in top.itertuples()),
                     n_celltypes_up=int(((d.padj < 0.05) & (d.logFC > 0.5)).sum()),
                     n_celltypes_down=int(((d.padj < 0.05) & (d.logFC < -0.5)).sum()),
                     gradient_celltypes="; ".join(f"{i} ({r.lfc:+.2f})" for i, r in t[t.adj_pval < 0.1].iterrows())))
pd.DataFrame(rows).to_csv(OUT / "celltype_of_gene.csv", index=False)

json.dump(dict(n_hypotheses=len(H["hypotheses"]), n_mild_donors=N_MILD_DONORS,
               n_tests=int(res.test_i.count()) if len(res) else 0,
               n_rows=len(res), n_verdicts=len(ver),
               verdicts=ver.verdict.value_counts().to_dict() if len(ver) else {},
               support_by_area=ver[ver.verdict == "support"].area.value_counts().to_dict() if len(ver) else {},
               n_ambient_flagged=int((ver.ambient_flag != "").sum()) if len(ver) else 0,
               n_cores=int(core.unit.nunique()), n_celltypes=int(core.celltype.nunique())),
          open(OUT / "summary.json", "w"), indent=1)
print(json.dumps(json.load(open(OUT / "summary.json")), indent=1))
