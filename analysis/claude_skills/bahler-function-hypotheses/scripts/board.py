#!/usr/bin/env python3
"""Hypothesis board for a gene-list scan: competing explanations per highlighted gene, each with a prediction that can
be checked in the data already at hand. Explanations are revised as checks come in and are never deleted: a weakened
explanation stays on the board with the evidence that weakened it.

Board = list of entries (YAML), one per gene:
  gene, rank, hits (measured facts the entry explains), explanations: [
     {id, kind, text, tier, status, checks: [{check_id, check, params, predicts, looked_at, outcome, value}],
      supports: [...], contradicts: [...], history: [...]} ]

Explanation kinds (catalogue below, applicability decided by the gene's hits):
  quiescence      part of a quiescence / G0 programme (the Bähler-lab working hypothesis)
  senescence      part of a senescence programme
  disease_state   cell-intrinsic induction / repression in a disease state of the cell type
  composition     a sub-state or neighbouring cell type mixed into the label (composition, not regulation)
  ambient         ambient RNA from another cell type (snRNA-seq soup)
  identity        a stable identity marker of the cell type without a disease role
  single_donor    one donor drives the signal
  function        gene-specific function hypothesis (added from cross-species / co-expression / literature evidence;
                  may be drafted by a language model, then tier 'speculative' until a check supports it)

Status rule (code, not judgement): a check outcome is 'supports', 'contradicts' or 'inconclusive'. An explanation
with >= 1 contradicting check and no supporting check is 'weakened'. It is 'favoured' only with no contradicting check
and >= 1 supporting check that can decide it (deciding(): a 'state' check for a biological explanation, an 'artefact'
check for a technical rival); support from robustness or prior checks alone leaves it 'alive'. Otherwise 'alive'.
Rivals are kept alive deliberately: two 'favoured' explanations can coexist.
"""
from __future__ import annotations

import copy
import datetime as dt
import re
from pathlib import Path

import pandas as pd
import yaml

CATALOGUE = {
    "quiescence": "{gene} is part of a quiescence / G0 programme in {ct} (the lab's working hypothesis for conserved unstudied genes).",
    "senescence": "{gene} is part of a senescence programme in {ct}.",
    "disease_state": "{gene} is regulated cell-intrinsically in a disease state of {ct}.",
    "composition": "The {gene} signal in {ct} reflects a sub-state or neighbouring cell type mixed into the label (composition, not regulation).",
    "ambient": "The {gene} signal in {ct} is ambient RNA released from another cell type.",
    "identity": "{gene} is a stable identity marker of {ct} without a disease role.",
    "single_donor": "One donor drives the {gene} signal in {ct}.",
}

# check vocabulary: name -> (what it predicts if the explanation is true). Implemented in
# bahler-discriminating-tests/scripts/tier1_checks.py; anything outside this list is 'not runnable on existing data'.
CHECKS = {
    "g0_tertile": "higher in the G0-arrest top tertile within the cell type (log2FC > 0)",
    "cycle_not_up": "not higher in S/G2M nuclei (log2FC <= 0)",
    "senmayo_tertile": "higher in the SenMayo top tertile within the cell type",
    "disease_axis_tertile": "changes along the per-cell-type disease axis in the direction of the condition effect",
    "fine_label_persists": "the condition effect persists within the dominant fine label of the cell type",
    "transitional_up": "higher in the transitional disease state than in its parent type",
    "ambient_dge_persists": "the condition effect persists in the ambient-corrected (decontX) DGE",
    "ambient_celltype_persists": "the cell-type over-representation persists on ambient-corrected counts",
    "lodo_stable": "the effect keeps its sign when any single donor is left out, and no donor carries > 50 % of it",
    "no_condition_effect_home": "no significant condition or trend effect in its own enriched cell type",
    "coexpression_theme": "its co-expression partners are enriched for the named theme beyond the random-gene rate",
    "yeast_phenotype": "the yeast deletion shows the matching phenotype (PomBase, published)",
    "g0_adjusted": "rises with the G0-arrest score when the SenMayo score is held fixed (within-donor joint model)",
    "senmayo_adjusted": "rises with the SenMayo score when the G0-arrest score is held fixed (within-donor joint model)",
}

# explanation kind -> list of (check, outcome if the check passes: 'supports' | 'contradicts')
# Check classes. 'state' checks test a biological prediction in this dataset; 'artefact' checks test whether a technical
# rival (ambient RNA, composition, one donor) explains the hit; 'prior' checks read evidence from outside this dataset
# (yeast phenotypes, co-expression annotation). Robustness and prior support is recorded but cannot by itself favour a
# biological explanation: almost every real hit passes the artefact checks, and the prior is common in the gene list.
CHECK_CLASS = {
    "g0_tertile": "state", "cycle_not_up": "state", "senmayo_tertile": "state", "disease_axis_tertile": "state",
    "transitional_up": "state", "no_condition_effect_home": "state", "g0_adjusted": "state", "senmayo_adjusted": "state",
    "fine_label_persists": "artefact", "ambient_dge_persists": "artefact", "ambient_celltype_persists": "artefact",
    "lodo_stable": "artefact",
    "coexpression_theme": "prior", "yeast_phenotype": "prior",
    # tier 2 (bahler-discriminating-tests/scripts/tier2_checks.py): re-tests in an independent reference cohort
    "rep_condition_same_dir": "replication", "rep_no_condition_home": "replication", "rep_g0_tertile": "replication",
    "rep_senmayo_tertile": "replication", "rep_cycle_not_up": "replication",
    "rep_effect_present": "replication_artefact", "rep_fine_label_persists": "replication_artefact",
    "rep_celltype_enriched": "replication_artefact", "rep_condition_proxy": "replication_artefact",
    "rep_g0_adjusted": "replication", "rep_senmayo_adjusted": "replication",
}
ARTEFACT_KINDS = {"ambient", "composition", "single_donor"}   # explanations that ARE technical rivals


def deciding(kind: str, check: str) -> bool:
    """Can a supporting outcome of this check favour an explanation of this kind on its own?"""
    cls = CHECK_CLASS.get(check, "prior")
    return cls in ("artefact", "replication_artefact") if kind in ARTEFACT_KINDS else cls in ("state", "replication")


DESIGN = {
    "quiescence": [("g0_tertile", "supports"), ("cycle_not_up", "supports"), ("g0_adjusted", "supports"), ("yeast_phenotype", "supports")],
    "senescence": [("senmayo_tertile", "supports"), ("senmayo_adjusted", "supports")],
    "disease_state": [("fine_label_persists", "supports"), ("disease_axis_tertile", "supports"), ("lodo_stable", "supports")],
    "composition": [("fine_label_persists", "contradicts"), ("transitional_up", "supports")],
    "ambient": [("ambient_dge_persists", "contradicts"), ("ambient_celltype_persists", "contradicts")],
    "identity": [("no_condition_effect_home", "supports")],
    "single_donor": [("lodo_stable", "contradicts")],
}


def _ctx_of(hits: pd.DataFrame) -> str:
    """Primary context (cell type) of a gene: the context of its strongest significant hit."""
    if not len(hits):
        return "all cell types"
    c = str(hits.sort_values("abs_lfc", ascending=False).context.iloc[0])
    return c.split(" vs ")[0].split(": ")[0]   # 'AberrantBasaloid vs ATII' / 'ATI: AT1 vs rest' -> the cell type


def build(ranking: pd.DataFrame, evidence: pd.DataFrame, top_n: int = 15, dataset: str = "") -> list[dict]:
    """Initial board for the top_n genes with >= 1 significant hit (core ranking order). Applicability:
    every gene gets quiescence, senescence, single_donor; genes with a condition/trend/transitional hit get
    disease_state, composition, ambient; genes with a cell-type over-representation get identity and ambient."""
    ev = evidence[evidence.significant.astype(bool)].copy()
    ev["abs_lfc"] = ev.log2FC.abs()
    genes = ranking[ranking.n_hits > 0].sort_values("rank").gene.head(top_n).tolist()
    board = []
    for g in genes:
        h = ev[ev.gene == g]
        axes = set(h.axis)
        cond = h[h.axis.str.contains("IPF vs|trend|transitional|condition", case=False, regex=True)]
        cth = h[h.axis.str.contains("cell type over", case=False)]
        kinds = ["quiescence", "senescence"]
        if len(cond):
            kinds += ["disease_state", "composition", "ambient"]
        if len(cth):
            kinds += ["identity"] + ([] if "ambient" in kinds else ["ambient"])
        kinds.append("single_donor")
        ct_main = _ctx_of(cond) if len(cond) else _ctx_of(h)
        ct_home = _ctx_of(cth) if len(cth) else ct_main
        exps = []
        for i, k in enumerate(kinds):
            ct = ct_home if k in ("identity", "quiescence", "senescence") and len(cth) else ct_main
            if k == "ambient" and not len(cond):
                ct = ct_home
            design = [(c, o, {}) for c, o in DESIGN[k]]
            if k in ("quiescence", "senescence") and len(cond) and ct_main != ct:
                # also test the state prediction where the condition effect is, not only in the home cell type
                design += [(c, o, {"context": ct_main}) for c, o in DESIGN[k] if CHECK_CLASS.get(c) == "state"]
            exps.append(dict(id=f"{g}.{chr(97 + i)}", kind=k, text=CATALOGUE[k].format(gene=g, ct=ct), context=ct,
                             tier="proposed", status="alive",
                             checks=[dict(check_id=f"{g}.{chr(97 + i)}.{j + 1}", check=c, params=pr, predicts=CHECKS[c],
                                          if_passes=o, looked_at=False, outcome="", value="")
                                     for j, (c, o, pr) in enumerate(design)],
                             supports=[], contradicts=[], history=[]))
        board.append(dict(gene=g, rank=int(ranking.set_index("gene").loc[g, "rank"]), dataset=dataset,
                          hits=[f"{r.axis}: {r.context} (log2FC {r.log2FC:.2f}, FDR {r.fdr:.2g})" for r in
                                h.sort_values("abs_lfc", ascending=False).head(8).itertuples()],
                          axes=sorted(axes), explanations=exps))
    return board


def add_function_hypotheses(board: list[dict], proposals: list[dict]) -> list[dict]:
    """Add gene-specific function explanations (from cross-species / co-expression / literature evidence, possibly
    drafted by a model). Each proposal: gene, text, tier ('proposed' | 'speculative'), supports (evidence pointers,
    >= 1 required), checks: [{check, params, if_passes}] from the CHECKS vocabulary. Checks outside the vocabulary
    are kept with looked_at False and outcome 'not runnable on existing data'."""
    by = {e["gene"]: e for e in board}
    for p in proposals:
        if p["gene"] not in by or not p.get("supports"):
            continue
        e = by[p["gene"]]
        i = len(e["explanations"])
        chks = []
        for j, c in enumerate(p.get("checks", [])):
            ok = c.get("check") in CHECKS
            chks.append(dict(check_id=f"{p['gene']}.{chr(97 + i)}.{j + 1}", check=c.get("check", "free_text"),
                             params=c.get("params", {}), predicts=CHECKS.get(c.get("check"), c.get("predicts", "")),
                             if_passes=c.get("if_passes", "supports"), looked_at=False,
                             outcome="" if ok else "not runnable on existing data", value=""))
        e["explanations"].append(dict(id=f"{p['gene']}.{chr(97 + i)}", kind="function", text=p["text"],
                                      context=p.get("context", ""), tier=p.get("tier", "speculative"), status="alive",
                                      checks=chks, supports=list(p["supports"]), contradicts=[], history=[],
                                      drafted_by=p.get("drafted_by", "")))
    return board



def _resolve(pointer: str, pack_by_gene: dict) -> bool:
    """True if an evidence pointer 'pack:<gene>:<field>[:<item>]' names something present in the pack. <item> may
    itself contain colons (gene-set names such as GO_BP::...); for yeast it is '<systematic id>[:<field>]'."""
    parts = str(pointer).split(":", 3)
    if len(parts) < 3 or parts[0] != "pack" or parts[1] not in pack_by_gene:
        return False
    v = pack_by_gene[parts[1]].get(parts[2])
    if v in (None, "", [], {}):
        return False
    if len(parts) == 3:
        return True
    item = parts[3]
    if isinstance(v, list) and item.isdigit():
        return int(item) < len(v)
    if isinstance(v, list):
        for x in v:
            if isinstance(x, dict):
                if parts[2] == "yeast":
                    sid, _, fld = item.partition(":")
                    if x.get("yeast_systematic_id") == sid:
                        return not fld or x.get(fld) not in (None, "", False, [])
                elif item in [str(y) for y in x.values()]:
                    return True
            elif str(x) == item or item in str(x):
                return True
        return False
    return item.lower() in str(v).lower()


def validate_proposals(proposals: list[dict], pack: list[dict]) -> tuple[list[dict], list[dict]]:
    """Accept a drafted proposal only if its gene is on the board, every support pointer resolves in the evidence pack
    (unresolved pointers are dropped; none left -> rejected), its context is a cell type named in the gene's hits, and
    it has >= 1 check from the vocabulary. Returns (accepted, rejected) with a reason per rejected proposal."""
    by = {g["gene"]: g for g in pack}
    acc, rej = [], []
    for p in proposals or []:
        g = p.get("gene")
        why = []
        if g not in by:
            why.append("gene not on the board")
        else:
            sup = [x for x in p.get("supports", []) if _resolve(x, by)]
            bad = [x for x in p.get("supports", []) if x not in sup]
            if not sup:
                why.append("no support pointer resolves in the evidence pack")
            ctxs = {re.split(r" \(", h.split(": ", 1)[-1])[0] for h in by[g].get("hits", [])}
            if p.get("context") and p["context"] not in ctxs:
                why.append(f"context {p['context']} not among the gene's hit contexts")
            if not any(c.get("check") in CHECKS for c in p.get("checks", [])):
                why.append("no check from the vocabulary")
        if why:
            rej.append(dict(gene=g, text=p.get("text", ""), reason="; ".join(why)))
        else:
            acc.append(dict(p, supports=sup, dropped_pointers=bad))
    return acc, rej


def apply_checks(board: list[dict], results: pd.DataFrame, run_label: str) -> list[dict]:
    """Write check outcomes (columns check_id, outcome supports|contradicts|inconclusive|not_testable, value, evidence)
    into the board and re-derive every status with the rule in the module docstring. A status change is logged in the
    explanation's history with the run label and date; nothing is deleted."""
    res = results.set_index("check_id")
    today = dt.date.today().isoformat()
    for e in board:
        for x in e["explanations"]:
            for c in x["checks"]:
                if c["check_id"] in res.index:
                    r = res.loc[c["check_id"]]
                    passed = r.outcome == "pass"
                    c["looked_at"] = r.outcome != "not_testable"
                    c["value"] = str(r.value)
                    c["evidence"] = str(r.get("evidence", ""))
                    if r.outcome in ("pass", "fail"):
                        verdict = c["if_passes"] if passed else ("contradicts" if c["if_passes"] == "supports" else "supports")
                        # a failed 'contradicts'-type check (e.g. effect does NOT persist after decontX) supports the rival
                    else:
                        verdict = "inconclusive" if r.outcome == "inconclusive" else "not_testable"
                    c["outcome"] = verdict
            sup = [c["check_id"] for c in x["checks"] if c["outcome"] == "supports"]
            con = [c["check_id"] for c in x["checks"] if c["outcome"] == "contradicts"]
            decisive = [c["check_id"] for c in x["checks"] if c["outcome"] == "supports" and deciding(x["kind"], c["check"])]
            new = "favoured" if decisive and not con else ("weakened" if con and not sup else "alive")
            x["supports"] = sorted(set([s for s in x["supports"] if not str(s).startswith(e["gene"] + ".")] + sup))
            x["contradicts"] = sorted(set(con))
            if new != x["status"]:
                x["history"].append(dict(date=today, run=run_label, change=f"{x['status']} -> {new}",
                                         because=", ".join(sup + con)))
                x["status"] = new
            measured = [i for i in sup if CHECK_CLASS.get(next(c["check"] for c in x["checks"] if c["check_id"] == i), "prior") != "prior"]
            if measured and x["tier"] == "speculative":
                x["history"].append(dict(date=today, run=run_label, change="tier speculative -> proposed",
                                         because="a check on measured data supports it"))
                x["tier"] = "proposed"
    return board


def to_table(board: list[dict]) -> pd.DataFrame:
    rows = []
    for e in board:
        for x in e["explanations"]:
            rows.append(dict(gene=e["gene"], rank=e["rank"], explanation=x["id"], kind=x["kind"], status=x["status"],
                             tier=x["tier"], context=x.get("context", ""), text=x["text"],
                             deciding_support=sum(c["outcome"] == "supports" and deciding(x["kind"], c["check"]) for c in x["checks"]),
                             checks_run=sum(c["looked_at"] for c in x["checks"]), checks_total=len(x["checks"]),
                             supports=", ".join(map(str, x["supports"])), contradicts=", ".join(map(str, x["contradicts"])),
                             history="; ".join(f"{h['date']} {h['change']}" for h in x["history"])))
    return pd.DataFrame(rows)


def checks_table(board: list[dict]) -> pd.DataFrame:
    rows = []
    for e in board:
        for x in e["explanations"]:
            for c in x["checks"]:
                rows.append(dict(gene=e["gene"], explanation=x["id"], kind=x["kind"], context=x.get("context", ""), **c))
    return pd.DataFrame(rows)


def save(board: list[dict], path: Path) -> None:
    Path(path).write_text(yaml.safe_dump(board, sort_keys=False, allow_unicode=True, width=120))


def load(path: Path) -> list[dict]:
    return yaml.safe_load(Path(path).read_text())


def snapshot(board):
    return copy.deepcopy(board)
