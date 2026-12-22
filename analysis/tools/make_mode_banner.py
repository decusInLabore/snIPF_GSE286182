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
    title = "Analysis mode: GEOSKETCH (sketch pilot)"
    text = (f"Chapters from the <i>Counts source and cell-cycle regression sweep</i> onwards run on the geometric sketch of <b>{n_sk:,}</b> of {n_full:,} nuclei; data loading, QC, ambient RNA / doublet removal "
            f"and normalisation used all nuclei. Geosketch over-samples rare cell states, so cell-type proportions do not reflect true composition, and statistics on the sketch are indicative. "
            f"Selected settings are recommendations pending analyst confirmation. The full-data run follows after review.")
    col = "#FAE618"
else:
    title = "Analysis mode: FULL DATA"
    text = f"All chapters use the full object with <b>{n_full:,}</b> nuclei; the sweep chapters document the geosketch of {n_sk:,} nuclei on which the settings were chosen."
    col = "#B9E66E"
def banner(title, text, col):
    return (f'<div class="report-mode-banner" style="border-left:6px solid {col};background:#FFFDE6;padding:0.6em 1em;'
            f'margin:0 0 1em 0;font-size:0.92em;"><b>{title}.</b> {text}</div>\n')
for b in ("01_main_analysis", "02_fibrosis_progression", "03_dge_analysis", "05_metaflux_analysis", "06_has1_plin2_fibroblasts",
          "10_bahler_hypothesis_scan"):
    if (V2 / b).exists(): (V2 / b / "_mode_banner.html").write_text(banner(title, text, col))
print(title, n_sk, n_full)
