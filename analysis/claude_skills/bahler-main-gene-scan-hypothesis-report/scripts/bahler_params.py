"""Parameter loading and module paths for the Bähler gene-scan hypothesis module (bracket
bahler-main-gene-scan-hypothesis-report). One yaml per project; {mode} in paths -> geosketch | full.

    from bahler_params import load, add_module_paths
    P = load(params_yaml, project_root, mode)      # P["output"]["workdir"] etc. are Paths
    add_module_paths(skills_dir)                   # makes every bahler-* library importable
"""
from __future__ import annotations

import sys
from pathlib import Path

import yaml

MODULES = ["bahler-gene-scan-core", "bahler-observation-harvest", "bahler-function-hypotheses",
           "bahler-cross-species-evidence", "bahler-discriminating-tests", "bahler-transformative-potential",
           "bahler-gene-dossier-and-ledger", "bahler-main-gene-scan-hypothesis-report"]


def _fmt(x, root: Path, mode: str):
    if isinstance(x, str) and ("/" in x or x.endswith((".gmt", ".csv", ".tsv", ".h5ad", ".yaml"))):
        s = x.replace("{mode}", mode)
        return Path(s) if Path(s).is_absolute() else Path(root) / s
    if isinstance(x, dict):
        return {k: _fmt(v, root, mode) for k, v in x.items()}
    if isinstance(x, list):
        return [_fmt(v, root, mode) for v in x]
    return x


def load(params_yaml, root, mode: str) -> dict:
    raw = yaml.safe_load(Path(params_yaml).read_text())
    P = {k: (_fmt(v, root, mode) if k not in ("columns", "dataset", "transitional_pairs", "hypotheses", "literature") else v)
         for k, v in raw.items()}
    P["mode"] = mode
    for k in ("workdir", "shared", "dossiers"):
        Path(P["output"][k]).mkdir(parents=True, exist_ok=True)
    return P


def add_module_paths(skills_dir) -> None:
    for m in MODULES:
        p = str(Path(skills_dir) / m / "scripts")
        if p not in sys.path:
            sys.path.insert(0, p)
