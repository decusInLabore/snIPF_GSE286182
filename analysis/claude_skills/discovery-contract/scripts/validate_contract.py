#!/usr/bin/env python3
"""Validate a discovery/input/ folder against the discovery input contract.

Usage:
    python validate_contract.py <path to discovery/input>

Exit 0 on PASS, 1 on defects. Prints a numbered defect list.
No analysis module may run against a folder that has not passed.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd
import yaml

REQUIRED = ["study.yaml", "samples.tsv", "contrasts.tsv", "manifest.json"]
OPTIONAL = ["composition.tsv", "latent.tsv", "latent_loadings.tsv", "sets.gmt"]

CONTRAST_COLS = [
    "contrast_id", "group", "gene_id", "symbol", "human_symbol",
    "logFC", "stat", "pvalue", "padj", "base_mean",
]

STUDY_KEYS = [
    "study_id", "title", "species", "assay", "groups", "contrasts",
    "gene_id_type",
]


def main(path: str) -> int:
    root = Path(path)
    defects: list[str] = []
    notes: list[str] = []

    if not root.is_dir():
        print(f"FAIL: {root} is not a directory")
        return 1

    for name in REQUIRED:
        if not (root / name).exists():
            defects.append(f"missing required file {name}")
    if defects:
        report(defects, notes)
        return 1

    # ---- study.yaml -------------------------------------------------------
    study = yaml.safe_load((root / "study.yaml").read_text())
    for key in STUDY_KEYS:
        if key not in study or study[key] in (None, "", []):
            defects.append(f"study.yaml: {key} missing or empty")
    species = str(study.get("species", "")).lower()
    groups = set(study.get("groups") or [])
    declared = {c["id"] for c in (study.get("contrasts") or []) if "id" in c}

    for field in ("tissue", "disease", "trait"):
        vals = study.get(field) or []
        bad = [v for v in vals if isinstance(v, str) and v.startswith("UNRESOLVED")]
        if bad:
            notes.append(f"study.yaml: {field} has unresolved terms {bad}")

    # ---- contrasts.tsv ----------------------------------------------------
    con = pd.read_csv(root / "contrasts.tsv", sep="\t")
    for col in CONTRAST_COLS:
        if col not in con.columns:
            defects.append(f"contrasts.tsv: missing column {col}")
    if not defects:
        seen = set(con["contrast_id"].unique())
        if declared and seen != declared:
            defects.append(
                f"contrasts.tsv: contrast ids {sorted(seen ^ declared)} "
                "do not match study.yaml"
            )
        if groups and not set(con["group"].unique()) <= groups:
            defects.append("contrasts.tsv: group values not declared in study.yaml")

        if con["padj"].isna().any():
            defects.append("contrasts.tsv: padj contains NA (write 1 instead)")

        both = con[["logFC", "stat"]].dropna()
        if len(both):
            mismatch = ((both["logFC"] > 0) != (both["stat"] > 0)) & (
                both["logFC"] != 0
            ) & (both["stat"] != 0)
            frac = float(mismatch.mean())
            if frac > 0.001:
                defects.append(
                    f"contrasts.tsv: sign(stat) disagrees with sign(logFC) in "
                    f"{frac:.1%} of rows; the statistic must be signed"
                )

        # full ranked list, not a filtered one
        per = con.groupby("contrast_id").size()
        if per.min() < 5000:
            defects.append(
                f"contrasts.tsv: contrast '{per.idxmin()}' has only {per.min()} rows; "
                "write every tested gene, not only the significant ones"
            )
        sig_frac = (con["padj"] < 0.05).mean()
        if sig_frac > 0.9:
            defects.append(
                "contrasts.tsv: >90% of rows are significant, which means the table "
                "was filtered before it was written"
            )

        if species not in ("homo_sapiens", "human"):
            mapped = con["human_symbol"].notna() & (con["human_symbol"] != "")
            if mapped.mean() < 0.3:
                defects.append(
                    f"contrasts.tsv: only {mapped.mean():.0%} of rows carry a human "
                    "ortholog; cross-project and public-resource modules need these"
                )
            dup = con[mapped].groupby(["contrast_id", "human_symbol"]).size()
            if (dup > 1).any():
                defects.append(
                    "contrasts.tsv: one-to-many orthologs were duplicated; drop them "
                    "and record the count in manifest.json"
                )

    # ---- samples.tsv ------------------------------------------------------
    sam = pd.read_csv(root / "samples.tsv", sep="\t")
    for col in ("sample_id", "sample_name"):
        if col not in sam.columns:
            defects.append(f"samples.tsv: missing column {col}")
    if not any(c.startswith("f_") for c in sam.columns):
        defects.append("samples.tsv: no f_* design factor columns")
    if "subject_id" not in sam.columns:
        notes.append(
            "samples.tsv: no subject_id column; modules will treat samples as "
            "independent, which is wrong for repeated samples per donor"
        )

    # ---- optional ---------------------------------------------------------
    for name in OPTIONAL:
        if not (root / name).exists():
            notes.append(f"optional file {name} absent; modules using it will skip")

    if (root / "latent.tsv").exists():
        lat = pd.read_csv(root / "latent.tsv", sep="\t")
        for col in ("component_id", "sample_id", "score", "variance_explained"):
            if col not in lat.columns:
                defects.append(f"latent.tsv: missing column {col}")

    if (root / "composition.tsv").exists():
        comp = pd.read_csv(root / "composition.tsv", sep="\t")
        for col in ("sample_id", "group", "n_cells", "fraction"):
            if col not in comp.columns:
                defects.append(f"composition.tsv: missing column {col}")

    # ---- manifest ---------------------------------------------------------
    man = json.loads((root / "manifest.json").read_text())
    for key in ("adaptor", "written_at", "sources"):
        if key not in man:
            defects.append(f"manifest.json: missing key {key}")

    report(defects, notes)
    return 1 if defects else 0


def report(defects: list[str], notes: list[str]) -> None:
    for note in notes:
        print(f"note: {note}")
    if defects:
        print(f"\nFAIL: {len(defects)} defect(s)")
        for i, d in enumerate(defects, 1):
            print(f"  {i}. {d}")
    else:
        print("\nPASS: contract satisfied")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print(__doc__)
        raise SystemExit(2)
    raise SystemExit(main(sys.argv[1]))
