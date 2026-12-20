#!/usr/bin/env python3
"""Write a synthetic discovery/input/ folder for testing the discovery modules.

    python make_demo.py /tmp/discovery_demo    --assay bulk_rnaseq
    python make_demo.py /tmp/discovery_demo_sc --assay sc_rnaseq
    python make_demo.py /tmp/broken --assay bulk_rnaseq --break sign

The data are synthetic: a two-group comparison with a planted signal, a planted
unexplained latent component, and a planted cross-tissue-looking gene set. They are
there to exercise the pipeline, never to be interpreted biologically.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

RNG = np.random.default_rng(1618)
N_GENES = 8000


def gene_names(n: int) -> list[str]:
    return [f"GENE{i:05d}" for i in range(n)]


def one_contrast(cid: str, group: str, n_sig: int) -> pd.DataFrame:
    genes = gene_names(N_GENES)
    logfc = RNG.normal(0, 0.25, N_GENES)
    hit = RNG.choice(N_GENES, n_sig, replace=False)
    logfc[hit] += RNG.normal(0, 1.6, n_sig)
    se = RNG.uniform(0.12, 0.5, N_GENES)
    stat = logfc / se
    p = 2 * (1 - 0.5 * (1 + np.tanh(np.abs(stat) / 1.4)))
    p = np.clip(p, 1e-300, 1.0)
    order = np.argsort(p)
    ranks = np.empty(N_GENES)
    ranks[order] = np.arange(1, N_GENES + 1)
    padj = np.clip(p * N_GENES / ranks, 0, 1)
    return pd.DataFrame(
        {
            "contrast_id": cid,
            "group": group,
            "gene_id": [f"ENSG{i:011d}" for i in range(N_GENES)],
            "symbol": genes,
            "human_symbol": genes,
            "logFC": np.round(logfc, 4),
            "stat": np.round(stat, 4),
            "pvalue": p,
            "padj": padj,
            "base_mean": np.round(RNG.lognormal(4, 1.4, N_GENES), 2),
            "n_cells": "",
        }
    )


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("--assay", default="bulk_rnaseq",
                    choices=["bulk_rnaseq", "sc_rnaseq"])
    ap.add_argument("--break", dest="brk", default=None,
                    choices=["sign", "filtered", "padj_na"],
                    help="plant a defect, to check the validator catches it")
    args = ap.parse_args()

    out = Path(args.outdir) / "input"
    out.mkdir(parents=True, exist_ok=True)

    single = args.assay == "sc_rnaseq"
    groups = ["Fibroblast", "Epithelial", "Immune"] if single else ["all"]

    # ---- samples ----------------------------------------------------------
    n = 12
    samples = pd.DataFrame(
        {
            "sample_id": [f"S{i:02d}" for i in range(1, n + 1)],
            "sample_name": [f"S{i:02d}_{'Treated' if i > n // 2 else 'Control'}"
                            for i in range(1, n + 1)],
            "sample_color": ["#B9E66E" if i > n // 2 else "#5B6770"
                             for i in range(1, n + 1)],
            "f_Condition": ["Treated" if i > n // 2 else "Control"
                            for i in range(1, n + 1)],
            "f_Batch": [("A" if i % 2 else "B") for i in range(1, n + 1)],
            "subject_id": [f"D{(i - 1) // 2 + 1:02d}" for i in range(1, n + 1)],
            "group_size": n // 2,
        }
    )
    samples.to_csv(out / "samples.tsv", sep="\t", index=False)

    # ---- contrasts --------------------------------------------------------
    frames, declared = [], []
    for gi, g in enumerate(groups):
        cid = f"comp_{gi + 1}"
        df = one_contrast(cid, g, n_sig=300 - 60 * gi)
        if single:
            df["n_cells"] = int(4000 / (gi + 1))
        frames.append(df)
        declared.append(
            {
                "id": cid,
                "name": f"Treated_vs_Control_{g}",
                "group": g,
                "numerator": "Treated",
                "denominator": "Control",
                "n_numerator": n // 2,
                "n_denominator": n // 2,
                "n_sig": int((df["padj"] < 0.05).sum()),
            }
        )
    con = pd.concat(frames, ignore_index=True)

    if args.brk == "sign":
        con["stat"] = con["stat"].abs()
    elif args.brk == "filtered":
        con = con[con["padj"] < 0.05]
    elif args.brk == "padj_na":
        con.loc[con.index[:50], "padj"] = np.nan
    con.to_csv(out / "contrasts.tsv", sep="\t", index=False)

    # ---- latent: one component with variance and no design factor ---------
    comps = []
    for k in range(1, 4):
        if k == 1:
            score = np.where(samples["f_Condition"] == "Treated", 1.0, -1.0)
        elif k == 2:
            score = RNG.normal(0, 1, n)            # the unexplained one
        else:
            score = np.where(samples["f_Batch"] == "A", 0.7, -0.7)
        comps.append(
            pd.DataFrame(
                {
                    "component_id": f"PC{k}" if not single else f"Factor{k}",
                    "sample_id": samples["sample_id"],
                    "score": np.round(score + RNG.normal(0, 0.15, n), 4),
                    "variance_explained": [0.41, 0.19, 0.11][k - 1],
                }
            )
        )
    pd.concat(comps).to_csv(out / "latent.tsv", sep="\t", index=False)

    load = []
    for k in range(1, 4):
        idx = RNG.choice(N_GENES, 200, replace=False)
        load.append(
            pd.DataFrame(
                {
                    "component_id": f"PC{k}" if not single else f"Factor{k}",
                    "human_symbol": [gene_names(N_GENES)[i] for i in idx],
                    "loading": np.round(RNG.normal(0, 1, 200), 4),
                }
            )
        )
    pd.concat(load).to_csv(out / "latent_loadings.tsv", sep="\t", index=False)

    # ---- composition (single-cell only) -----------------------------------
    if single:
        rows = []
        for s in samples["sample_id"]:
            frac = RNG.dirichlet([6, 4, 2])
            for g, f in zip(groups, frac):
                rows.append({"sample_id": s, "group": g,
                             "n_cells": int(f * 5000), "fraction": round(float(f), 4)})
        pd.DataFrame(rows).to_csv(out / "composition.tsv", sep="\t", index=False)

    # ---- sets -------------------------------------------------------------
    with open(out / "sets.gmt", "w") as fh:
        for gi, g in enumerate(groups):
            idx = RNG.choice(N_GENES, 80, replace=False)
            members = "\t".join(gene_names(N_GENES)[i] for i in idx)
            fh.write(f"DEMO_{g}_markers\tsynthetic demo set\t{members}\n")

    # ---- study ------------------------------------------------------------
    study = {
        "study_id": "DEMO01",
        "title": "Synthetic demo study for the discovery report",
        "lab": "Demo lab",
        "scientist": "Demo scientist",
        "analyst": "Demo analyst",
        "species": "homo_sapiens",
        "assay": args.assay,
        "platform": "synthetic",
        "tissue": ["UBERON:0002048"],
        "disease": ["MONDO:0005275"],
        "trait": ["EFO:0000768"],
        "perturbation": {"kind": "chemical", "agent": "demo compound", "target": []},
        "design_factors": ["f_Condition", "f_Batch"],
        "n_samples": int(n),
        "groups": groups,
        "contrasts": declared,
        "gene_id_type": "ensembl_gene_id",
        "ortholog_map": "none_needed_human",
        "upstream": {"report": None, "modules": ["make_demo.py"]},
    }
    (out / "study.yaml").write_text(yaml.safe_dump(study, sort_keys=False))

    # ---- manifest ---------------------------------------------------------
    checks = {}
    for f in sorted(out.iterdir()):
        checks[f.name] = hashlib.sha256(f.read_bytes()).hexdigest()[:16]
    manifest = {
        "adaptor": "make_demo.py (synthetic)",
        "written_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "sources": ["synthetic"],
        "versions": {"numpy": np.__version__, "pandas": pd.__version__},
        "orthologs_dropped": 0,
        "planted": {
            "unexplained_component": "PC2/Factor2 - variance, no design factor",
            "defect": args.brk,
        },
        "checksums": checks,
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2))

    print(f"wrote {out}")
    print(f"  assay   : {args.assay}")
    print(f"  groups  : {', '.join(groups)}")
    print(f"  defect  : {args.brk or 'none'}")
    print(f"\nnext: python validate_contract.py {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
