#!/usr/bin/env python3
"""Draft or check the author cell-type label -> Cell Ontology (CL) table used by cellxgene_convert.py.

Usage:
    # draft: one row per label of an obs column, with exact-label CL suggestions (status DRAFT)
    python celltype_to_cl.py draft --h5ad <final object> --column <obs column> --out <table.csv>
    # check: every term exists and is not obsolete; cl_label filled from CL; lists non-APPROVED rows
    python celltype_to_cl.py check --table <table.csv> [--h5ad <final object> --column <obs column>] [--write]
    # search: CL terms whose label or synonym contains all words
    python celltype_to_cl.py search alveolar macrophage

The suggestions are a starting point only. The analyst chooses the final term and sets review_status to APPROVED.
"""
from __future__ import annotations

import argparse
import re
import sys

import pandas as pd

COLS = ["author_label", "n_cells", "cell_type_ontology_term_id", "cl_label", "author_lineage", "rationale",
        "review_status"]
TOO_GENERIC = {"CL:0000255", "CL:0000257", "CL:0000548"}  # eukaryotic / Eumycetozoan / animal cell: never use


def cl_terms() -> dict:
    from cellxgene_ontology_guide.ontology_parser import OntologyParser
    return OntologyParser().cxg_schema.ontology("CL")


def norm(s: str) -> str:
    s = re.sub(r"[_\-./]+", " ", str(s).lower())
    s = re.sub(r"\b(cells|cell)\b", "", s)
    return re.sub(r"\s+", " ", s).strip()


def labels_of(h5ad: str, column: str) -> pd.Series:
    import anndata as ad
    a = ad.read_h5ad(h5ad, backed="r")  # obs only; the matrix is not loaded
    return a.obs[column].astype(str).value_counts()


def draft(args) -> int:
    counts = labels_of(args.h5ad, args.column)
    cl = cl_terms()
    lut = {}
    for k, v in cl.items():
        if v.get("deprecated") or k in TOO_GENERIC:
            continue
        for lab in [v["label"], *v.get("synonyms", [])]:
            lut.setdefault(norm(lab), k)
    rows = []
    for lab, n in counts.items():
        t = lut.get(norm(lab), "")
        rows.append({"author_label": lab, "n_cells": int(n), "cell_type_ontology_term_id": t,
                     "cl_label": cl[t]["label"] if t else "", "author_lineage": "",
                     "rationale": "exact label match (check)" if t else "", "review_status": "DRAFT"})
    df = pd.DataFrame(rows, columns=COLS)
    df.to_csv(args.out, index=False)
    print(f"{len(df)} labels, {int((df.cell_type_ontology_term_id != '').sum())} with an exact-label suggestion -> {args.out}")
    print("Fill the empty terms (use: celltype_to_cl.py search <words>), then let the analyst set APPROVED.")
    return 0


def check(args) -> int:
    df = pd.read_csv(args.table, dtype=str).fillna("")
    cl = cl_terms()
    problems = []
    for i, r in df.iterrows():
        t = r.cell_type_ontology_term_id.strip()
        if t in ("unknown", "na"):
            continue
        if t not in cl:
            problems.append(f"{r.author_label}: {t} is not a CL term of the pinned release")
        elif cl[t].get("deprecated"):
            problems.append(f"{r.author_label}: {t} is obsolete")
        elif t in TOO_GENERIC:
            problems.append(f"{r.author_label}: {t} is too generic (forbidden)")
        else:
            if r.get("cl_label", "") != cl[t]["label"]:
                if r.get("cl_label", ""):
                    problems.append(f"{r.author_label}: cl_label '{r.cl_label}' != CL '{cl[t]['label']}' (fixed with --write)")
                df.loc[i, "cl_label"] = cl[t]["label"]
    if args.h5ad:
        labs = set(labels_of(args.h5ad, args.column).index)
        miss = sorted(labs - set(df.author_label))
        if miss:
            problems.append(f"labels in the object without a row: {miss}")
    pending = df[df.review_status != "APPROVED"].author_label.tolist()
    print(f"{len(df)} rows, {df.cell_type_ontology_term_id.nunique()} distinct terms, "
          f"{len(df) - len(pending)} APPROVED, {len(pending)} not approved")
    for p in problems:
        print("PROBLEM", p)
    if args.write:
        df.to_csv(args.table, index=False)
    return 1 if problems else 0


def search(args) -> int:
    words = [w.lower() for w in args.words]
    for k, v in cl_terms().items():
        if v.get("deprecated"):
            continue
        text = " ".join([v["label"], *v.get("synonyms", [])]).lower()
        if all(w in text for w in words):
            print(f"{k}\t{v['label']}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("draft")
    d.add_argument("--h5ad", required=True)
    d.add_argument("--column", required=True)
    d.add_argument("--out", required=True)
    c = sub.add_parser("check")
    c.add_argument("--table", required=True)
    c.add_argument("--h5ad")
    c.add_argument("--column")
    c.add_argument("--write", action="store_true", help="write the table back with cl_label filled from CL")
    s = sub.add_parser("search")
    s.add_argument("words", nargs="+")
    a = ap.parse_args()
    return {"draft": draft, "check": check, "search": search}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
