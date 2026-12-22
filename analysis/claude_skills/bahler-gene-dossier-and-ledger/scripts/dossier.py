#!/usr/bin/env python3
"""Living gene dossiers, the abandoned-path ledger and the evidence-tier audit.

Dossier: one YAML per scanned gene in a folder shared across projects (params output.dossiers). It holds one evidence
block per dataset (hits, explanations with status and tier, checks run) and a revision log. Re-running a dataset
replaces its block and logs every explanation whose status changed; other datasets' blocks are untouched, so the
dossier accumulates evidence across datasets and shows how the assessment moved.

Ledger: abandoned_paths.jsonl, one JSON object per set-aside path: unresolved genes, genes not assessable at this depth
(with the minimum detectable effect), weakened explanations, dismissed observations, gated or declined steps,
rejected literature quotes. A null result is recorded with what it could have detected.

Audit: rules every report statement must meet (tier present; proposed/speculative linked to evidence; published
statements verified; check outcomes traceable to a file).
"""
from __future__ import annotations

import datetime as dt
import json
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

TIERS = ("measured", "published", "proposed", "speculative")


def mde(a, b, alpha=0.05, power=0.8) -> float:
    """Minimum detectable difference of donor means (two groups, normal approximation, pooled sd)."""
    from scipy.stats import norm
    a, b = np.asarray(a, float), np.asarray(b, float)
    if len(a) < 2 or len(b) < 2:
        return np.nan
    sd = np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))
    return float((norm.ppf(1 - alpha / 2) + norm.ppf(power)) * sd * np.sqrt(1 / len(a) + 1 / len(b)))


# ----------------------------------------------------------------------------------------------- dossiers
def update_dossiers(folder: Path, board: list[dict], dataset: str, mode: str, gene_info: pd.DataFrame) -> pd.DataFrame:
    """gene_info: one row per gene with columns gene, yeast_systematic_id, yeast_name, paralog_family, tier, n_hits,
    top_hit. Writes/updates <folder>/<gene>.yaml; returns a table of revisions made in this run."""
    folder = Path(folder); folder.mkdir(parents=True, exist_ok=True)
    today = dt.date.today().isoformat()
    by = {e["gene"]: e for e in board}
    revs = []
    for r in gene_info.itertuples():
        f = folder / f"{r.gene}.yaml"
        d = yaml.safe_load(f.read_text()) if f.exists() else dict(gene=r.gene, yeast=str(r.yeast_systematic_id),
                                                                    yeast_name=str(r.yeast_name), paralog_family=str(r.paralog_family),
                                                                    datasets={}, revisions=[])
        e = by.get(r.gene)
        block = dict(updated=today, mode=mode, detection_tier=str(r.tier), n_hits=int(r.n_hits), top_hit=str(r.top_hit),
                     on_board=e is not None,
                     explanations=[dict(id=x["id"], kind=x["kind"], status=x["status"], tier=x["tier"], text=x["text"],
                                        supports=x["supports"], contradicts=x["contradicts"]) for x in (e or {}).get("explanations", [])])
        old = d["datasets"].get(dataset, {})
        old_st = {x["id"]: x["status"] for x in old.get("explanations", [])}
        for x in block["explanations"]:
            if x["id"] in old_st and old_st[x["id"]] != x["status"]:
                d["revisions"].append(dict(date=today, dataset=dataset, explanation=x["id"], change=f"{old_st[x['id']]} -> {x['status']}"))
                revs.append(dict(gene=r.gene, explanation=x["id"], change=f"{old_st[x['id']]} -> {x['status']}"))
            elif x["id"] not in old_st and old:
                d["revisions"].append(dict(date=today, dataset=dataset, explanation=x["id"], change=f"added ({x['status']})"))
        if not old:
            d["revisions"].append(dict(date=today, dataset=dataset, explanation="", change=f"dataset added ({mode})"))
        d["datasets"][dataset] = block
        f.write_text(yaml.safe_dump(d, sort_keys=False, allow_unicode=True, width=120))
    return pd.DataFrame(revs)


def read_dossiers(folder: Path) -> pd.DataFrame:
    rows = []
    for f in sorted(Path(folder).glob("*.yaml")):
        d = yaml.safe_load(f.read_text())
        for ds, b in d.get("datasets", {}).items():
            rows.append(dict(gene=d["gene"], dataset=ds, mode=b.get("mode"), tier=b.get("detection_tier"), n_hits=b.get("n_hits"),
                             top_hit=b.get("top_hit"), favoured=", ".join(x["kind"] for x in b.get("explanations", []) if x["status"] == "favoured"),
                             weakened=", ".join(x["kind"] for x in b.get("explanations", []) if x["status"] == "weakened"),
                             n_revisions=len(d.get("revisions", []))))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------------------------- ledger
def ledger_entry(project, kind, what, reason, data_pointer="", reversible_if="", tier="measured", group="all", **extra):
    return dict(written_at=dt.datetime.now().isoformat(timespec="seconds"), project_id=project, kind=kind, group=group,
                what=str(what)[:200], reason=str(reason)[:200], data_pointer=data_pointer, reversible_if=str(reversible_if)[:200],
                tier=tier, **extra)


def write_ledger(entries: list[dict], path: Path) -> pd.DataFrame:
    """Rewrites the ledger of this run (entries carry their own ids) and returns it as a table."""
    df = pd.DataFrame(entries)
    if len(df):
        df.insert(0, "entry_id", [f"L{i + 1:04d}" for i in range(len(df))])
    with open(path, "w") as fh:
        for r in df.to_dict("records"):
            fh.write(json.dumps(r, default=str) + "\n")
    return df


# ----------------------------------------------------------------------------------------------- audit
def audit(board_table: pd.DataFrame, checks: pd.DataFrame, literature: pd.DataFrame | None,
          observations: pd.DataFrame | None) -> pd.DataFrame:
    """Rules: (1) every explanation has a tier from TIERS; (2) proposed/speculative explanations have >= 1 support link
    or >= 1 runnable check; (3) every looked-at check has a value, and every decided (supports / contradicts) check an evidence pointer; (4) 'published' statements
    are verified quotes; (5) a section more than two thirds speculative is flagged."""
    rows = []
    for r in board_table.itertuples():
        if r.tier not in TIERS:
            rows.append(dict(rule=1, item=r.explanation, problem=f"tier '{r.tier}'"))
        if r.tier in ("proposed", "speculative") and not r.supports and r.checks_total == 0:
            rows.append(dict(rule=2, item=r.explanation, problem="no support link and no check"))
    if len(checks):
        lk = checks[checks.looked_at.astype(bool)]
        ev = lk.get("evidence", pd.Series("", index=lk.index)).fillna("").astype(str)
        decided = lk.outcome.isin(["supports", "contradicts"])     # an inconclusive check has a reason, not a data pointer
        bad = lk[(lk.value.fillna("").astype(str) == "") | (decided & (ev == ""))]
        for r in bad.itertuples():
            if r.outcome != "not_testable":
                rows.append(dict(rule=3, item=r.check_id, problem="looked-at check without value, or decided check without evidence pointer"))
    if literature is not None and len(literature):
        for r in literature[~literature.verified.astype(bool)].itertuples():
            rows.append(dict(rule=4, item=r.id, problem=f"unverified quote ({r.reason}) - excluded from the report"))
    if len(board_table):
        frac = (board_table.tier == "speculative").mean()
        if frac > 2 / 3:
            rows.append(dict(rule=5, item="hypothesis board", problem=f"{frac:.0%} speculative"))
    return pd.DataFrame(rows, columns=["rule", "item", "problem"])
