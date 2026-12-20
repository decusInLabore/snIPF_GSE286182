#!/usr/bin/env python3
"""Build the discovery run plan from cheap statistics, and write the question to ask.

    python build_run_plan.py <discovery/input> --profile standard --output <discovery/run>
    python build_run_plan.py <discovery/input> --profile lean --yes
    python build_run_plan.py <discovery/input> --explain

Costs no tokens: every gate variable is a plain statistic.
"""
from __future__ import annotations

import argparse
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

# module -> (cost tier, estimated tokens, gated, one-line purpose)
MODULES = {
    "discovery-biologic-study-index":        ("very_low", 1000, False, "index this study for cross-project queries"),
    "discovery-biologic-category-resonance": ("very_low", 2500, False, "match your gene lists to every other Crick project's sets"),
    "discovery-biologic-signature-store":    ("low", 4000, False, "score your contrasts against every other contrast at the Crick"),
    "discovery-gtex-null-and-specificity":   ("low", 2500, False, "test whether the signature is tissue identity, sex or age"),
    "discovery-gwas-catalog-lookup":         ("very_low", 2000, False, "look up human genetic support for the genes you are about to believe in"),
    "discovery-abandoned-path-ledger":       ("very_low", 800, False, "record what was tried and set aside"),
    "discovery-observation-harvest":         ("medium_low", 12000, True, "find what this dataset shows that nobody asked about"),
    "discovery-hypothesis-board":            ("high", 18000, True, "build competing explanations, and what each one predicts"),
    "discovery-cellxgene-context":           ("low_medium", 9000, True, "find where else this cell state and programme occur"),
    "discovery-transformative-potential":    ("very_high", 60000, True, "trace what else in the field would have to be revised if this held"),
    "discovery-discriminating-test-design":  ("medium_high", 30000, True, "design the cheapest next test that separates the explanations"),
    "discovery-mechanism-model":             ("medium", 20000, True, "build an explicit causal graph the data can contradict"),
    "discovery-perturbation-sandbox":        ("low", 6000, True, "predict perturbations in silico, validated on held-out ground truth"),
}

PROFILES = {
    "lean": [],
    "standard": ["discovery-observation-harvest", "discovery-hypothesis-board"],
    "full": [m for m, (_, _, g, _) in MODULES.items() if g],
}


def gate_variables(inp: Path) -> dict:
    study = yaml.safe_load((inp / "study.yaml").read_text())
    con = pd.read_csv(inp / "contrasts.tsv", sep="\t")
    sam = pd.read_csv(inp / "samples.tsv", sep="\t")

    sig = con[con["padj"] < 0.05]
    per = sig.groupby("contrast_id").size().to_dict()
    groups_with_signal = int(sig.groupby("group").size().gt(25).sum())

    unexplained = 0.0
    unexplained_components: list[str] = []
    lat_path = inp / "latent.tsv"
    if lat_path.exists():
        lat = pd.read_csv(lat_path, sep="\t").merge(sam, on="sample_id", how="left")
        factors = [c for c in sam.columns if c.startswith("f_")]
        for cid, sub in lat.groupby("component_id"):
            best = 0.0
            for f in factors:
                codes = pd.factorize(sub[f])[0]
                if len(np.unique(codes)) < 2:
                    continue
                # one-way R^2, no model fitting needed
                grand = sub["score"].mean()
                ss_tot = float(((sub["score"] - grand) ** 2).sum()) or 1e-12
                ss_between = 0.0
                for lev in np.unique(codes):
                    vals = sub["score"][codes == lev]
                    ss_between += len(vals) * (vals.mean() - grand) ** 2
                best = max(best, float(ss_between / ss_tot))
            ve = float(sub["variance_explained"].iloc[0])
            if best < 0.3 and ve > 0.05:
                unexplained += ve
                unexplained_components.append(str(cid))

    return {
        "study_id": study.get("study_id"),
        "assay": study.get("assay"),
        "species": study.get("species"),
        "n_sig_total": int(len(sig)),
        "n_sig_per_contrast": {str(k): int(v) for k, v in per.items()},
        "n_contrasts": int(con["contrast_id"].nunique()),
        "groups_with_signal": groups_with_signal,
        "n_groups": int(con["group"].nunique()),
        "unexplained_variance": round(unexplained, 3),
        "unexplained_components": unexplained_components,
        "n_design_factors": len([c for c in sam.columns if c.startswith("f_")]),
        "n_subjects": int(sam["subject_id"].nunique()) if "subject_id" in sam else int(len(sam)),
        "disease_terms": len(study.get("disease") or []),
        "trait_terms": len(study.get("trait") or []),
        "tissue_terms": len(study.get("tissue") or []),
        "perturbation_kind": (study.get("perturbation") or {}).get("kind", "none"),
        "hypotheses_with_unresolved_rivals": 0,
    }


def worth_it(module: str, v: dict) -> tuple[bool, str]:
    """Dataset-specific reason, or the reason not to bother."""
    if module == "discovery-observation-harvest":
        if v["unexplained_variance"] > 0.05 or v["n_groups"] > 1:
            return True, (
                f"{len(v['unexplained_components'])} component(s) carry "
                f"{v['unexplained_variance']:.0%} of the variance with no design factor behind "
                f"them, across {v['n_groups']} group(s)"
            )
        return False, "no unexplained structure and a single group: little to harvest"
    if module == "discovery-hypothesis-board":
        if v["n_sig_total"] >= 50:
            return True, (
                f"{v['n_sig_total']} significant gene-level results across "
                f"{v['n_contrasts']} contrast(s), enough for rival explanations to differ"
            )
        return False, f"only {v['n_sig_total']} significant results: too little to explain"
    if module == "discovery-cellxgene-context":
        if v["assay"] in ("sc_rnaseq", "sn_rnaseq") and v["n_groups"] > 1:
            return True, f"{v['n_groups']} annotated cell types to look for elsewhere"
        return False, "bulk study with no cell-type annotation to place"
    if module == "discovery-transformative-potential":
        if v["disease_terms"] >= 1 and v["n_sig_total"] >= 200:
            return True, (
                "the study carries a disease term and enough signal for the hypotheses to be "
                "mechanistic rather than descriptive"
            )
        return False, "no disease context, or too little signal to trace consequences from"
    if module == "discovery-discriminating-test-design":
        if v["n_design_factors"] >= 2 or v["n_subjects"] >= 6:
            return True, (
                f"{v['n_design_factors']} design factors and {v['n_subjects']} subjects, so "
                "an in-silico test may already separate the explanations"
            )
        return False, "the design is too thin for an in-silico discriminating test"
    if module == "discovery-mechanism-model":
        if v["perturbation_kind"] != "none":
            return True, f"a {v['perturbation_kind']} perturbation gives the graph a direction"
        return False, "no perturbation: the graph would have no direction to test"
    if module == "discovery-perturbation-sandbox":
        if v["perturbation_kind"] in ("genetic", "chemical"):
            return True, "there is a known perturbation to validate the predictions against"
        return False, "nothing to validate predictions against: it would be unfalsifiable"
    return True, ""


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("input_dir")
    ap.add_argument("--profile", default="standard", choices=list(PROFILES))
    ap.add_argument("--output", default=None)
    ap.add_argument("--yes", action="store_true", help="accept the profile, ask nothing")
    ap.add_argument("--explain", action="store_true", help="print the variables and stop")
    args = ap.parse_args()

    inp = Path(args.input_dir)
    v = gate_variables(inp)

    if args.explain:
        print(json.dumps(v, indent=2))
        return 0

    wanted = set(PROFILES[args.profile])
    plan, question_lines, total = {}, [], 0
    for m, (tier, est, gated, purpose) in MODULES.items():
        if not gated:
            plan[m] = {"run": True, "cost": tier, "estimate_tokens": est,
                       "reason": "ungated: cost is negligible"}
            total += est
            continue
        ok, why = worth_it(m, v)
        if m in wanted and ok:
            plan[m] = {"run": True, "cost": tier, "estimate_tokens": est,
                       "reason": why, "needs_answer": not args.yes}
            total += est
            question_lines.append(f"**{m}** (~{est // 1000}k tokens) would {purpose}. "
                                  f"Worth it here because {why}.")
        else:
            plan[m] = {"run": False, "cost": tier, "estimate_tokens": est,
                       "reason": why if not ok else
                       f"not in the {args.profile} profile"}

    out = Path(args.output or inp.parent / "run")
    out.mkdir(parents=True, exist_ok=True)
    (out / "gate_variables.json").write_text(json.dumps(v, indent=2))
    (out / "run_plan.yaml").write_text(yaml.safe_dump(
        {"profile": args.profile, "estimate_tokens_total": total,
         "built_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
         "modules": plan}, sort_keys=False))
    ledger = {"built_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
              "profile": args.profile, "gates": [], "estimate_tokens_total": total}
    lpath = out / "cost_ledger.json"
    if not lpath.exists():
        lpath.write_text(json.dumps(ledger, indent=2))

    print(f"profile          : {args.profile}")
    print(f"estimated budget : ~{total // 1000}k tokens")
    print(f"running          : {sum(1 for p in plan.values() if p['run'])}/{len(plan)} modules")
    print(f"plan written     : {out / 'run_plan.yaml'}")
    if question_lines and not args.yes:
        print("\n--- ask the analyst this, once ---\n")
        head = (f"Your dataset has {v['n_sig_total']} significant results across "
                f"{v['n_contrasts']} contrast(s)")
        if v["unexplained_components"]:
            head += (f", and {len(v['unexplained_components'])} component(s) with variance "
                     "and no design factor behind them")
        print(head + ".\n")
        for line in question_lines:
            print("- " + line + "\n")
        print("Run all of these, a subset, or none? (`lean` runs only the free modules.)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
