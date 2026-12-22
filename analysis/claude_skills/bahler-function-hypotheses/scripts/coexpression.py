#!/usr/bin/env python3
"""Guilt-by-association themes for scanned genes, calibrated against random genes.

Input: a cell-type-centred pseudobulk matrix (keys = cell type x donor, columns = genes; harvest.centred_pseudobulk),
so that remaining covariation is donor / disease driven, not cell identity. Per candidate gene: Pearson r against all
genes, the top `n_partners` positive partners, hypergeometric over-representation in GMT gene sets (15-500 genes,
background = genes in the matrix), BH within gene. Calibration: the same for `n_null` random genes; the fraction of
random genes with any set at padj < 0.05 says how informative an annotation is at all.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

EXCLUDE = r"^(MT-|RPL|RPS|IGH|IGK|IGL|MALAT1$|NEAT1$)"


def read_gmt(paths, universe, min_size=15, max_size=500) -> dict:
    sets = {}
    u = set(universe)
    for p in paths:
        coll = Path(p).stem
        for line in open(p):
            x = line.rstrip("\n").split("\t")
            if len(x) < 3:
                continue
            g = set(x[2:]) & u
            if min_size <= len(g) <= max_size:
                sets[f"{coll}::{x[0]}"] = g
    return sets


def _bh(p):
    p = np.asarray(p, float)
    n = len(p)
    if not n:
        return p
    o = np.argsort(p)
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1)
    return out


def zscore(M: pd.DataFrame) -> pd.DataFrame:
    return (M - M.mean()) / M.std(ddof=0).replace(0, np.nan)


def partners(Z: pd.DataFrame, gene: str, n_partners=100) -> pd.Series:
    """Z: column-z-scored matrix (zscore(M)); Pearson r = mean of products."""
    r = pd.Series(Z.values.T @ Z[gene].values / Z.shape[0], index=Z.columns).drop(gene).dropna()
    return r.sort_values(ascending=False).head(n_partners)


def ora(genes, sets: dict, universe_n: int) -> pd.DataFrame:
    g = set(genes)
    rows = []
    for name, s in sets.items():
        k = len(g & s)
        if k == 0:
            continue
        p = hypergeom.sf(k - 1, universe_n, len(s), len(g))
        rows.append(dict(gene_set=name, overlap=k, set_size=len(s), p=p, genes=",".join(sorted(g & s)[:15])))
    df = pd.DataFrame(rows)
    if len(df):
        df["padj"] = _bh(df.p.values)
    return df


def run(M: pd.DataFrame, candidates, gmt_paths, n_partners=100, n_null=200, min_mean=None, seed=632):
    """Returns (partners_top, ora_results, summary dict)."""
    keep = ~M.columns.str.match(EXCLUDE)
    M = M.loc[:, keep]
    M = M.loc[:, M.std() > 0]
    sets = read_gmt(gmt_paths, M.columns)
    Z = zscore(M).fillna(0)
    cand = [g for g in candidates if g in M.columns]
    P, O = [], []
    for g in cand:
        pr = partners(Z, g, n_partners)
        P.append(pd.DataFrame(dict(gene=g, partner=pr.index, r=pr.values, rank_partner=np.arange(1, len(pr) + 1))))
        o = ora(pr.index, sets, M.shape[1])
        if len(o):
            O.append(o.assign(gene=g))
    rng = np.random.default_rng(seed)
    pool = [x for x in M.columns if x not in set(cand)]
    null_hits = []
    for g in rng.choice(pool, size=min(n_null, len(pool)), replace=False):
        o = ora(partners(Z, g, n_partners).index, sets, M.shape[1])
        null_hits.append(bool(len(o)) and (o.padj < 0.05).any())
    PT = pd.concat(P, ignore_index=True) if P else pd.DataFrame()
    OR = pd.concat(O, ignore_index=True) if O else pd.DataFrame(columns=["gene", "gene_set", "overlap", "set_size", "p", "padj", "genes"])
    summ = dict(n_keys=int(M.shape[0]), n_genes=int(M.shape[1]), n_sets=len(sets), n_candidates=len(cand),
                frac_candidates_any_set=float(np.mean([(OR[OR.gene == g].padj < 0.05).any() for g in cand])) if cand else np.nan,
                frac_random_any_set=float(np.mean(null_hits)) if null_hits else np.nan, n_null=len(null_hits))
    return PT, OR[["gene", "gene_set", "overlap", "set_size", "p", "padj", "genes"]], summ
