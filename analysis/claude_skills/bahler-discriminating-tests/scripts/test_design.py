#!/usr/bin/env python3
"""Tier-2 test proposals (data only): for each board explanation that existing data left 'alive', name public
datasets whose design could separate it from its rivals, and state what each rival predicts there.

Narrow by design: proposals are re-analyses of public expression data, listed for the analyst to choose from.
Nothing is downloaded or run here; a chosen dataset is processed later through the project's normal pipeline.

Catalogue: data/public_datasets.yaml (accession, assay, design properties). A dataset is proposed for an explanation
kind when it has the property that kind needs (PROPERTY_FOR_KIND).
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd
import yaml

# which dataset property separates an explanation from its rivals
PROPERTY_FOR_KIND = {
    "ambient": "whole_cell",            # scRNA-seq (cytoplasmic RNA, different ambient profile) vs snRNA-seq
    "composition": "fine_annotation",   # finer reference labels to re-test within sub-states
    "single_donor": "many_donors",      # more donors per condition
    "disease_state": "independent_cohort",
    "identity": "independent_cohort",
    "quiescence": "independent_cohort",
    "senescence": "independent_cohort",
    "function": "independent_cohort",
}

PREDICTS = {
    "ambient": "if ambient: the signal is absent or much weaker in whole-cell data of the same cell type; "
               "if real: present with the same direction.",
    "composition": "if composition: the effect disappears within the finer sub-state labels; "
                   "if regulation: it persists within them.",
    "single_donor": "if one donor drove it: no effect across the larger donor set; if real: same direction, similar size.",
    "disease_state": "if real: same cell type, same direction in an independent IPF cohort.",
    "identity": "if an identity marker: enriched in the same cell type, with no condition effect, in an independent cohort.",
    "quiescence": "if a quiescence-programme gene: higher in G0-arrest-high nuclei of the same cell type in an independent cohort.",
    "senescence": "if a senescence-programme gene: higher in SenMayo-high nuclei of the same cell type in an independent cohort.",
    "function": "the explanation's own prediction, re-tested in an independent cohort.",
}


def load_catalogue(path: Path) -> list[dict]:
    return yaml.safe_load(Path(path).read_text())["datasets"]


def propose(board_table: pd.DataFrame, catalogue: list[dict], exclude_accession: str = "", tested=()) -> pd.DataFrame:
    """One row per (open explanation, matching dataset). Open = status 'alive' (not settled by the checks run so far).
    `tested`: accessions already re-tested locally (tier2_checks.py on a reference object); they are not proposed again."""
    rows = []
    open_ = board_table[board_table.status == "alive"]
    for r in open_.itertuples():
        prop = PROPERTY_FOR_KIND.get(r.kind)
        for d in catalogue:
            if d["accession"] == exclude_accession or d["accession"] in set(tested) or prop not in d.get("properties", []):
                continue
            rows.append(dict(gene=r.gene, explanation=r.explanation, kind=r.kind, tier="tier 2 (public data)",
                             dataset=d["accession"], dataset_label=d["label"], assay=d["assay"], property_used=prop,
                             what_rivals_predict=PREDICTS.get(r.kind, ""), status="proposed (analyst decides)"))
    return pd.DataFrame(rows)
