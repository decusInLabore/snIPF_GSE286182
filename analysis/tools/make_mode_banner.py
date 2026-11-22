#!/usr/bin/env python3
"""make_mode_banner.py - write _mode_banner.html into every book (included at the top of every page via
include-before-body): states whether the reports were made in GEOSKETCH or FULL mode, with cell numbers from the
object manifest. Run before rendering (slurm/render_books.sh)."""
import json, yaml, pandas as pd
from pathlib import Path
V2 = Path(__file__).resolve().parent.parent; ROOT = V2.parents[2]
d = yaml.safe_load((ROOT / "scripts/snIPF_GSE286182/design/SNIPF632.design.yaml").read_text())
man = pd.read_csv(ROOT / d["objects"]["dir"] / "h5ad_md5_manifest.tsv", sep="\t")
n_full = int(man[man.which == "full"].n_cells.iloc[-1]); n_sk = int(man[man.which == "geosketch"].n_cells.iloc[-1])
import os
env = os.environ.get("SNIPF632_USE_GEOSKETCH", "")      # same priority as lib/snipf632.py geosketch_mode()
use = (env == "1") if env in ("0", "1") else bool(d["objects"].get("use_geosketch", True))
mode = "geosketch" if use else "full"
if mode == "geosketch":
    title = "Analysis mode: GEOSKETCH (review run)"
    text = (f"Chapters from <i>Integration benchmark</i> onwards and the DGE, cell-cell communication, differential abundance, MOFA and METAFlux analyses use the geometric "
            f"sketch of <b>{n_sk:,}</b> of {n_full:,} cells; data loading, QC, ambient RNA / doublet removal and normalisation used all "
            f"cells. Statistics on the sketch are a technical test. Geosketch over-samples rare cell states, so cell-type proportions, Milo neighbourhood abundance the MOFA composition view and the METAFlux compartment fractions do not reflect true composition. The full-data run follows after review.")
    col = "#FAE618"
else:
    title = "Analysis mode: FULL DATA"
    text = (f"All chapters use the full object with <b>{n_full:,}</b> cells; only the two QC chapters with the scouting runs "
            f"(cell-cycle regression scan, integration method scan) document the geosketch of {n_sk:,} cells on which the settings were chosen.")
    col = "#B9E66E"
def banner(title, text, col):
    return (f'<div class="report-mode-banner" style="border-left:6px solid {col};background:#FFFDE6;padding:0.6em 1em;'
            f'margin:0 0 1em 0;font-size:0.92em;"><b>{title}.</b> {text}</div>\n')
for b in ("01_main_analysis", "02_dge_analysis"):
    (V2 / b / "_mode_banner.html").write_text(banner(title, text, col))
# METAFlux book: its own mode (run_params.json of the latest METAFlux run; geosketch until the full-data METAFlux run)
mf_full = (ROOT / "workdir/analysis/metaflux/full/run_params.json").exists() and os.environ.get("SNIPF632_METAFLUX_MODE", "") == "full"
if (V2 / "04_metaflux_analysis").exists():
    if mf_full:
        (V2 / "04_metaflux_analysis" / "_mode_banner.html").write_text(banner("Analysis mode: FULL DATA", f"METAFlux models use all {n_full:,} cells.", "#B9E66E"))
    else:
        (V2 / "04_metaflux_analysis" / "_mode_banner.html").write_text(banner("Analysis mode: GEOSKETCH (technical run)",
            f"The METAFlux models use the geometric sketch of <b>{n_sk:,}</b> of {n_full:,} cells; compartment fractions on the sketch "
            "over-represent rare cell types, so these fluxes test the pipeline. The full-data METAFlux run follows.", "#FAE618"))
print(title, n_sk, n_full, "| METAFlux full:", mf_full)
