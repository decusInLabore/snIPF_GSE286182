"""Helpers for the 08_discovery book: static HTML tables (the web server runs no JavaScript) with a TSV download,
figures with numbered legends and PNG/PDF downloads (general-html-report-style, general-figure-and-sample-styles)."""
import html
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from IPython.display import HTML, Image, display

PROJ = Path("/nemo/stp/babs/working/boeings/projects/yunemvam/brintha.selvarajah/632_snRNAseq_IPF_GSE286182")
W = PROJ / "workdir/08_discovery"
WRK, INP, RUN, BIO = W / "discovery/work", W / "discovery/input", W / "discovery/run", W / "biologic"
DL = PROJ / "html_local/analysis/08_discovery/downloads"
DL.mkdir(parents=True, exist_ok=True)
NOTE = "geosketch pilot, 50,000 of 488,392 nuclei; patient-level pseudobulk"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.dpi": 150})
CRICK = {"blue": "#3D5A80", "red": "#C8102E", "grey": "#8C8C8C", "teal": "#1B998B", "yellow": "#FAE618"}


def rd(name, d=WRK):
    return pd.read_csv(d / name, sep="\t" if name.endswith(".tsv") else ",")


def table(df, label, caption, n=15, round_=3):
    """numbered static table, first n rows shown, full table as TSV download"""
    fn = f"{label}.tsv"
    df.to_csv(DL / fn, sep="\t", index=False)
    shown = df.head(n).copy()
    for c in shown.select_dtypes("float").columns:
        shown[c] = shown[c].map(lambda v: f"{v:.3g}" if abs(v) < 1e-3 and v != 0 else round(v, round_))
    more = f" Showing {min(n, len(df))} of {len(df)} rows." if len(df) > n else ""
    display(HTML(f'<p class="table-legend"><b>{html.escape(label)}.</b> {html.escape(caption)}{more} '
                 f'Download: <a href="downloads/{fn}" download>{fn}</a>.</p>'
                 + shown.to_html(index=False, classes="table table-sm table-striped", border=0, escape=True)))


def figure(fig, label, caption):
    for ext in ("png", "pdf"):
        fig.savefig(DL / f"{label}.{ext}", bbox_inches="tight")
    plt.close(fig)
    display(Image(filename=str(DL / f"{label}.png")))
    display(HTML(f'<p class="figure-legend"><b>{html.escape(label)}.</b> {html.escape(caption)} ({NOTE}). '
                 f'Download: <a href="downloads/{label}.pdf" download>pdf</a> · '
                 f'<a href="downloads/{label}.png" download>png</a>.</p>'))
