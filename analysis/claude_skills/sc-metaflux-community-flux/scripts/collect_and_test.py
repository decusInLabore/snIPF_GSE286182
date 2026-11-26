"""collect_and_test.py - collect METAFlux per-sample results, test conditions, interaction modes
(skill sc-metaflux-community-flux). Runs on the HPC cluster (default: Crick NEMO) as a job / notebook chapter.

    EX, PW, missing = collect(run_dir, reactions)          # reactions: DataFrame reaction, pathway (Human1 from METAFlux)
    meta = pd.read_csv(f"{run_dir}/samples.csv").set_index("sample")   # columns condition, batch, subject
    res = test_features(long_df, value="cbrt_mean", feature="exchange", meta=meta, reference="Control",
                        use_batch=True, aggregate_subject=False)
    modes = interaction_modes(EX[EX.group != "community"], meta, eps=0.001)

Model per feature: OLS  y ~ C(condition, Treatment(reference)) [+ C(batch)], BH within each family.
* The batch term is used only when use_batch is True and `batch` has >= 2 levels among the tested samples.
* aggregate_subject=True averages samples of the same `subject` first (one value per subject x condition), so
  several samples (cores, regions, time points) of one donor are not counted as independent replicates.
Sign convention: exchange flux < 0 = uptake, > 0 = release (cube-root scale).
"""
import pathlib
import numpy as np, pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests


def collect(run_dir, reactions):
    run = pathlib.Path(run_dir); samples = pd.read_csv(run / "samples.csv")
    pw = reactions.set_index("reaction").pathway; ex_rows, pw_rows, missing = [], [], []
    for s in samples["sample"]:
        f = run / "samples" / str(s) / "flux_summary.csv.gz"
        if not f.exists(): missing.append(s); continue            # report these (timeouts / failures)
        d = pd.read_csv(f)
        e = d[(d.group == "community") | d.reaction.str.startswith("internal_medium ")].copy()
        e["exchange"] = e.reaction.str.replace(r"^internal_medium ", "", regex=True)
        ex_rows.append(e[["sample", "group", "exchange", "flux_mean", "cbrt_mean", "cbrt_sd"]])
        r = d[(d.group != "community") & ~d.reaction.str.startswith("internal_medium ")].copy()
        r["pathway"] = r.reaction.map(pw)
        r = r[r.pathway.notna() & (r.pathway != "Exchange/demand reactions")]
        pw_rows.append(r.assign(abs_cbrt=r.cbrt_mean.abs()).groupby(["sample", "group", "pathway"], as_index=False)
                       .agg(mean_abs_cbrt=("abs_cbrt", "mean"), n_reactions=("abs_cbrt", "size")))
    EX, PW = pd.concat(ex_rows), pd.concat(pw_rows)
    EX.to_csv(run / "agg_exchange.csv.gz", index=False); PW.to_csv(run / "agg_pathway.csv.gz", index=False)
    print(f"collected {len(samples) - len(missing)} of {len(samples)} samples; missing: {missing}")
    return EX, PW, missing


def _test_one(y, meta, reference, use_batch=True, aggregate_subject=False):
    d = meta.assign(y=y).dropna(subset=["y", "condition"])
    if aggregate_subject:
        if "subject" not in d or (d.subject.astype(str) == "").all():
            raise ValueError("aggregate_subject=True needs a filled 'subject' column (subject_col)")
        agg = {"y": "mean"}
        if "batch" in d: agg["batch"] = "first"
        d = d.groupby(["subject", "condition"], as_index=False).agg(agg)
    if d.condition.nunique() < 2 or len(d) < 6 or d.y.std() == 0: return None
    batch = use_batch and "batch" in d and d.batch.astype(str).replace("", np.nan).nunique() >= 2
    m = smf.ols(f"y ~ C(condition, Treatment('{reference}'))" + (" + C(batch)" if batch else ""), data=d).fit()
    k = [c for c in m.params.index if c.startswith("C(condition")][0]
    g = d.groupby("condition").y.mean()
    return dict(n=len(d), batch_term=bool(batch), **{f"mean_{i}": v for i, v in g.items()},
                effect=m.params[k], t=m.tvalues[k], p=m.pvalues[k])


def test_features(long, value, feature, meta, reference="Control", by=None, padj_cut=0.05,
                  use_batch=True, aggregate_subject=False):
    """long: sample, [by], feature, value; meta: index sample, columns condition [, batch, subject].
    BH within each `by` level. n = samples (or subjects with aggregate_subject=True)."""
    out = []
    for key, sub in (long.groupby(by) if by else [(None, long)]):
        wide = sub.pivot_table(index="sample", columns=feature, values=value)
        mm = meta.loc[meta.index.intersection(wide.index)]
        rr = []
        for f in wide.columns:
            r = _test_one(wide[f], mm, reference, use_batch, aggregate_subject)
            if r: rr.append(dict(feature=f, **r))
        rr = pd.DataFrame(rr)
        if len(rr):
            rr["padj"] = multipletests(rr.p, method="fdr_bh")[1]
            if by: rr.insert(0, by, key)
            out.append(rr)
    res = pd.concat(out, ignore_index=True)
    res["direction"] = np.where(res.padj < padj_cut, np.where(res.effect > 0, "higher", "lower"), "n.s.")
    return res


def interaction_modes(cx, meta, eps=0.001):
    """cx: compartment exchange rows (sample, group, exchange, cbrt_mean); per condition mean over samples."""
    avg = (cx.merge(meta[["condition"]], left_on="sample", right_index=True)
             .groupby(["condition", "exchange", "group"]).cbrt_mean.mean().reset_index())
    def mode(v):
        up, rel = (v < -eps).sum(), (v > eps).sum()
        if up + rel < 2: return "none"
        if up >= 1 and rel >= 1: return "cooperation"
        return "competition" if up >= 2 else "release"
    modes = avg.groupby(["condition", "exchange"]).cbrt_mean.apply(lambda v: mode(v.values)).unstack("condition").fillna("none")
    return modes[(modes != "none").any(axis=1)]
