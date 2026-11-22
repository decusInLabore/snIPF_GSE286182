"""snipf632.py - shared helpers for project 632 analysis V2 (scanpy first; R via rpy2 %%R cells).

Assembled from the house skills (pasted verbatim, see the section headers):
  1. report_helpers.py          (general-html-report-style): numbering, legends, downloads, drop-downs, tables
  2. figure_style.py            (general-figure-and-sample-styles-skill): Crick palette, sample shades, theme, volcano + MA
  3. sc_base.py                 (sc-rnaseq-base-skill): design, geosketch, X_umap default, conventions, save_latest
  4. project utilities          (this project): paths, DEV mode, display wrappers
The full source is shown in chapter 01 of the main book (01_setup_design) so it appears in the report.
"""
# ============================================================== 1. report_helpers.py
"""report_helpers.py - continuous figure/table numbering, legends, download links and
drop-down menus for project 632 reports (skill general-html-report-style).
Same conventions as report_helpers.R; print the returned HTML from a cell with  #| output: asis
No JavaScript is relied on except inside the dynamic tables (itables, offline bundle embedded once per page).
"""
import base64, html, json, os, re
from pathlib import Path
import yaml

_S = {}

def _chapter_order(quarto_yml="_quarto.yml"):
    y = yaml.safe_load(Path(quarto_yml).read_text())
    files = []
    def walk(x):
        if isinstance(x, dict):
            if "file" in x: files.append(x["file"])
            for v in x.values(): walk(v)
        elif isinstance(x, list):
            for v in x: walk(v)
    walk(y.get("website", {}).get("sidebar", {}).get("contents", []))
    return [re.sub(r"\.(htm|html)$", ".qmd", f) for f in files]

def rn_init(chapter, html_out=None, quarto_yml="_quarto.yml", registry="report_numbering.json"):
    y = yaml.safe_load(Path(quarto_yml).read_text())
    html_out = Path(html_out or y["project"]["output-dir"])
    reg = json.loads(Path(registry).read_text()) if Path(registry).exists() else {}
    order = _chapter_order(quarto_yml)
    before = order[:order.index(chapter)] if chapter in order else []
    _S.update(chapter=chapter, registry=registry, nfig=0, ntab=0,
              fig0=sum(reg.get(c, {}).get("figures", 0) for c in before),
              tab0=sum(reg.get(c, {}).get("tables", 0) for c in before),
              fig_dir=html_out / "report_figures", tab_dir=html_out / "report_tables")
    _S["fig_dir"].mkdir(parents=True, exist_ok=True); _S["tab_dir"].mkdir(parents=True, exist_ok=True)
    _save()

def _save():
    p = Path(_S["registry"])
    reg = json.loads(p.read_text()) if p.exists() else {}
    reg[_S["chapter"]] = {"figures": _S["nfig"], "tables": _S["ntab"]}
    p.write_text(json.dumps(reg, indent=2))

def rn_next_fig():
    _S["nfig"] += 1; _save(); return _S["fig0"] + _S["nfig"]

def rn_next_tab():
    _S["ntab"] += 1; _save(); return _S["tab0"] + _S["ntab"]

def rn_save_fig(fig, base, dpi=150):
    """matplotlib figure -> report_figures/<base>.png + .pdf"""
    fig.savefig(_S["fig_dir"] / f"{base}.pdf", bbox_inches="tight")
    fig.savefig(_S["fig_dir"] / f"{base}.png", dpi=dpi, bbox_inches="tight")
    return base

def _img(base, alt):
    b64 = base64.b64encode((_S["fig_dir"] / f"{base}.png").read_bytes()).decode()
    return f'<img class="report-figure" src="data:image/png;base64,{b64}" alt="{html.escape(alt)}">'

def rn_fig_legend(text, base, n=None):
    n = n or rn_next_fig()
    return (f'<p class="report-legend"><b>Figure {n}:</b> {text} This figure can be downloaded '
            f'<a href="report_figures/{base}.pdf" target="_blank">here</a>.</p>')

def rn_tab_legend(text, base, n=None, ext="xlsx"):
    n = n or rn_next_tab()
    return (f'<p class="report-legend"><b>Table {n}:</b> {text} This table can be downloaded as an Excel file '
            f'<a href="report_tables/{base}.{ext}" target="_blank">here</a>.</p>')

def report_fig_path(base, ext="png"):
    """path of report_figures/<base>.<ext> (for figures written by R cells; show them with rn_figure(base, text))"""
    return str(_S["fig_dir"] / f"{base}.{ext}")

def report_tab_path(base, ext="csv"):
    """path of report_tables/<base>.<ext>"""
    return str(_S["tab_dir"] / f"{base}.{ext}")

def rn_figure(base, text):
    return _raw(f'<div class="report-figure-block">{_img(base, text)}{rn_fig_legend(text, base)}</div>')

def _menu(menu_id, labels, panels, prompt):
    """JavaScript-free drop-down: radio inputs + <details>; CSS shows the chosen panel."""
    mid = re.sub(r"[^A-Za-z0-9_]", "_", menu_id)
    ins = "".join(f'<input type="radio" class="rd-in" name="{mid}" id="{mid}_{k}"{" checked" if k == 1 else ""}>'
                  for k in range(1, len(labels) + 1))
    cur = "".join(f'<span class="rd-cur">{html.escape(l)}</span>' for l in labels)
    lst = "".join(f'<label for="{mid}_{k}">{html.escape(l)}</label>' for k, l in enumerate(labels, 1))
    pnl = "".join(f'<div class="rd-panel">{p}</div>' for p in panels)
    return _raw(f'<div class="report-dropdown">{ins}<details class="rd-menu"><summary><b>{prompt}</b>{cur}</summary>'
                f'<div class="rd-list">{lst}</div></details><div class="rd-panels">{pnl}</div></div>')

def rn_dropdown_figures(menu_id, items, prompt="Select figure:"):
    """items: list of dicts(label, base, text); each gets its own figure number, legend and pdf link"""
    panels = [_img(it["base"], it["label"]) + rn_fig_legend(it["text"], it["base"]) for it in items]
    return _menu(menu_id, [it["label"] for it in items], panels, prompt)

# ---- dynamic tables (itables, offline) ------------------------------------------------
_NOSCRIPT_HIDE = '<noscript><style>.rn-js-only{display:none !important}</style></noscript>'

def _raw(x):
    """wrap HTML in a pandoc raw block so Quarto never re-parses it as markdown"""
    return f"\n```{{=html}}\n{x}\n```\n"

def rn_tables_init():
    """Call ONCE per page (output: asis) before the first table: embeds the DataTables bundle inline.
    Hidden when JavaScript is disabled."""
    import itables
    from itables.javascript import generate_init_offline_itables_html
    init = generate_init_offline_itables_html(Path(itables.__file__).parent / "html" / "dt_bundle.js")
    return _raw(f'{_NOSCRIPT_HIDE}<div class="rn-js-only">{init}</div>')

def _dt(df, base, max_rows=200):
    from itables import to_html_datatable
    df.to_excel(_S["tab_dir"] / f"{base}.xlsx", index=False)
    show = df.head(max_rows).copy()
    for c in show.select_dtypes("float").columns:
        if (show[c].dropna() % 1 != 0).any():
            show[c] = show[c].map(lambda v: float(f"{v:.4g}"))
    noscript = (f'<noscript><p class="report-note">Interactive table not shown (JavaScript disabled). Download the '
                f'full table <a href="report_tables/{base}.xlsx" target="_blank">here</a>.</p></noscript>')
    return (_NOSCRIPT_HIDE + '<div class="rn-js-only">'
            + to_html_datatable(show, connected=False, showIndex=False, pageLength=10, scrollX=True) + '</div>' + noscript)

def rn_table(df, base, text, max_rows=200):
    """dynamic table (top max_rows rows) + numbered legend + full table as xlsx download"""
    return _raw(f'<div class="report-table-block">{_dt(df, base, max_rows)}{rn_tab_legend(text, base)}</div>')

def rn_dropdown_tables(menu_id, items, prompt="Select table:", max_rows=200):
    """items: list of dicts(label, df, base, text); each with own table number, legend and xlsx link"""
    panels = [_dt(it["df"], it["base"], max_rows) + rn_tab_legend(it["text"], it["base"]) for it in items]
    return _menu(menu_id, [it["label"] for it in items], panels, prompt)

# ============================================================== 2. figure_style.py
"""figure_style.py - figure and sample colour preferences (skill general-figure-and-sample-styles-skill).
Python side: palettes from the Crick PowerPoint template, sample shades within sample groups, the
sample colour sheet, a plotnine/matplotlib theme matching the R theme_bw house style, volcano + MA plots,
and a seaborn clustermap wrapper. Paste into a notebook setup cell or import from this folder.
"""
import colorsys, re
from pathlib import Path
import numpy as np
import pandas as pd

# ---- Crick PowerPoint template, theme "Francis Crick Institute Theme" ------------------------
CRICK = {
    "black": "#000000", "white": "#FFFFFF",
    "blue": "#3264B9",       # dk2  Crick blue
    "lightblue": "#7DD2FF",  # lt2
    "green": "#B9E66E",      # accent1
    "yellow": "#FAE618",     # accent2
    "purple": "#C669FF",     # accent3
    "bluetint": "#99B2DC",   # accent4
    "skytint": "#BEE8FF",    # accent5
    "greentint": "#DDF2B6",  # accent6
}
# base colours for sample groups / categories, in this order (distinct hues first; tints last)
GROUP_BASE = ["#3264B9", "#C669FF", "#B9E66E", "#7DD2FF", "#FAE618", "#000000"]
NS_GREY = "#BEBEBE"                      # not significant / background ("Rest")
DE_UP, DE_DOWN = "#B2182B", "#2166AC"    # standard red (up in numerator) / blue (up in reference); ColorBrewer RdBu
HEATMAP_DIVERGING = ["#3264B9", "#FFFFFF", "#C0392B"]   # row z: blue - white - red (readability exception)

def _hex2rgb(h): h = h.lstrip("#"); return tuple(int(h[i:i + 2], 16) / 255 for i in (0, 2, 4))
def _rgb2hex(r): return "#{:02X}{:02X}{:02X}".format(*[int(max(0, min(1, x)) * 255 + 0.5) for x in r])   # same rounding as R rgb()

def _adjust_lightness(hexcol, l_new):
    h, l, s = colorsys.rgb_to_hls(*_hex2rgb(hexcol))
    return _rgb2hex(colorsys.hls_to_rgb(h, l_new, s))

def group_palette(n):
    """n distinct base colours from the Crick palette; beyond 6, darker then lighter variants of the same hues."""
    out = list(GROUP_BASE[:n])
    k = 0
    while len(out) < n:
        base = GROUP_BASE[k % 5]                         # skip black for variants
        h, l, s = colorsys.rgb_to_hls(*_hex2rgb(base))
        l_new = max(0.18, l - 0.22) if (k // 5) % 2 == 0 else min(0.85, l + 0.15)
        out.append(_rgb2hex(colorsys.hls_to_rgb(h, l_new, s))); k += 1
    return out

def sample_shades(base, n):
    """n shades of one base colour (same hue/saturation, lightness spread around the base; base in the middle)."""
    if n == 1:
        return [base.upper()]
    h, l, s = colorsys.rgb_to_hls(*_hex2rgb(base))
    if base.upper() == "#000000":                       # black group: greys
        return [_rgb2hex((v, v, v)) for v in np.linspace(0.0, 0.55, n)]
    lo, hi = _shade_window(l, n)
    return [_rgb2hex(colorsys.hls_to_rgb(h, float(v), s)) for v in np.linspace(lo, hi, n)]

def _shade_window(l, n, step=0.15, max_width=0.45, l_min=0.22, l_max=0.78):
    """lightness window centred on the base: ~0.15 per extra sample, at most 0.45 wide, kept inside [0.22, 0.78]
    (shifted, not squeezed, when it hits a bound) so no shade is near-black or near-white."""
    w = min(max_width, step * (n - 1), l_max - l_min)
    lo = min(max(l - w / 2, l_min), l_max - w)
    return lo, lo + w

GROUP_COLS = ["sample_group", "sample.group", "sampleGroup", "group", "condition"]
SAMPLE_COLS = ["sampleName", "sample.name", "sample_name", "sampleID", "sample_id", "sample"]

def _find(cols, cands):
    for c in cands:
        if c in cols: return c
    return None

def sample_colors(meta, group_col=None, sample_col=None, csv=None, group_colors=None, update=True):
    """meta: DataFrame (e.g. adata.obs or a sample sheet). Returns a DataFrame
    sample_group, sampleName, groupColor, sampleColor (one row per sample).
    Every sample of a group gets a shade of the group's base colour. If `csv` exists, its colours are kept
    (stable across runs) and only new samples/groups are added; with update=True the csv is (re)written.
    Default csv location: <project>/scripts/<repo>/design/sample.name.and.group.colors.csv"""
    gcol = group_col or _find(meta.columns, GROUP_COLS)
    scol = sample_col or _find(meta.columns, SAMPLE_COLS)
    if scol is None:
        raise ValueError("no sample column found (sampleName / sample.name / ...)")
    tab = meta[[c for c in (gcol, scol) if c]].drop_duplicates().astype(str)
    tab = tab.rename(columns={scol: "sampleName", **({gcol: "sample_group"} if gcol else {})})
    if "sample_group" not in tab: tab["sample_group"] = "all"
    if tab["sampleName"].duplicated().any():
        raise ValueError("a sample belongs to more than one group: " + ", ".join(tab.loc[tab.sampleName.duplicated(), "sampleName"]))
    old = pd.read_csv(csv) if (csv and Path(csv).exists()) else pd.DataFrame(columns=["sample_group", "sampleName", "groupColor", "sampleColor"])
    # order = first appearance (stored sheet first, then the metadata); locale-independent and identical in R
    groups = list(dict.fromkeys(list(old["sample_group"].astype(str)) + list(tab["sample_group"])))
    gmap = dict(zip(old["sample_group"].astype(str), old["groupColor"]))
    free = [c for c in group_palette(len(groups) + len(gmap)) if c not in gmap.values()]
    for g in groups:
        if group_colors and g in group_colors: gmap[g] = group_colors[g]
        elif g not in gmap: gmap[g] = free.pop(0)
    rows = []
    for g in groups:
        known = old[old["sample_group"].astype(str) == g]
        kn = list(known["sampleName"].astype(str))
        names = kn + [s for s in dict.fromkeys(tab.loc[tab.sample_group == g, "sampleName"]) if s not in kn]
        if len(names) == len(known) and len(known):          # nothing new: keep stored shades
            rows += known.to_dict("records"); continue
        shades = sample_shades(gmap[g], len(names))          # new samples: recompute shades for the whole group
        rows += [dict(sample_group=g, sampleName=s, groupColor=gmap[g], sampleColor=c) for s, c in zip(names, shades)]
    out = pd.DataFrame(rows, columns=["sample_group", "sampleName", "groupColor", "sampleColor"])
    if csv and update:
        Path(csv).parent.mkdir(parents=True, exist_ok=True); out.to_csv(csv, index=False)
    return out

# ---- theme: same look as the R house theme (theme_bw based) ----------------------------------
def theme_crick(base_size=11):
    """plotnine theme matching R theme_crick(): white panel, thin grey frame, light major grid, no minor grid,
    plain left-aligned title, legend right without box."""
    from plotnine import theme_bw, theme, element_text, element_blank, element_rect, element_line
    return (theme_bw(base_size=base_size)
            + theme(panel_border=element_rect(colour="#333333", size=0.6),
                    panel_grid_major=element_line(colour="#EBEBEB", size=0.4),
                    panel_grid_minor=element_blank(),
                    plot_title=element_text(ha="left", size=base_size + 3),
                    plot_subtitle=element_text(ha="left", size=base_size),
                    axis_text=element_text(colour="#4D4D4D"),
                    legend_key=element_blank(), legend_background=element_blank(),
                    strip_background=element_rect(fill="#F2F2F2", colour="#333333")))

def set_mpl_style():
    """matplotlib/seaborn defaults matching the house style (for seaborn plots and scanpy figures)."""
    import matplotlib as mpl, seaborn as sns
    sns.set_theme(style="whitegrid", rc={
        "axes.edgecolor": "#333333", "axes.linewidth": 0.8, "grid.color": "#EBEBEB", "grid.linewidth": 0.6,
        "axes.titlelocation": "left", "axes.titlesize": 13, "axes.labelsize": 11,
        "xtick.color": "#4D4D4D", "ytick.color": "#4D4D4D", "legend.frameon": False,
        "axes.prop_cycle": mpl.cycler(color=GROUP_BASE), "savefig.dpi": 300, "savefig.bbox": "tight",
        "pdf.fonttype": 42, "ps.fonttype": 42})

# ---- differential expression: ALWAYS volcano + MA ---------------------------------------------
def _de_class(df, lfc, padj, lfc_cut, p_cut, up_label, down_label):
    sig = (df[padj] < p_cut) & (df[lfc].abs() > lfc_cut)
    return np.where(sig & (df[lfc] > 0), up_label, np.where(sig & (df[lfc] < 0), down_label, "n.s."))

def volcano_ma(df, gene="gene", lfc="log2FoldChange", padj="padj", basemean="baseMean",
               lfc_cut=1.0, p_cut=0.05, up_label="Up", down_label="Down", n_labels=20,
               title="", subtitle=None, xlab="log2 fold change"):
    """Returns (volcano, ma) plotnine plots. Top n_labels genes by |lfc| x -log10(padj) per direction are labelled."""
    from plotnine import (ggplot, aes, geom_point, geom_vline, geom_hline, geom_text, labs,
                          scale_color_manual, theme, element_blank)
    d = df[[gene, lfc, padj, basemean]].dropna(subset=[lfc]).copy()
    d["padj_"] = d[padj].fillna(1).clip(lower=1e-300)
    d["nlp"] = -np.log10(d["padj_"]); d["A"] = np.log10(d[basemean] + 1)
    d["class"] = pd.Categorical(_de_class(d.assign(**{padj: d["padj_"]}), lfc, padj, lfc_cut, p_cut, up_label, down_label),
                                ["n.s.", up_label, down_label])
    d["score"] = d[lfc].abs() * d["nlp"]
    lab = pd.concat([d[d["class"] == c].nlargest(n_labels, "score") for c in (up_label, down_label)])
    cols = {"n.s.": NS_GREY, up_label: DE_UP, down_label: DE_DOWN}
    sub = subtitle or f"padj < {p_cut} and |log2FC| > {lfc_cut}"
    adj = dict(expand_points=(1.5, 1.5), arrowprops=dict(arrowstyle="-", color="#333333", lw=0.5))
    v = (ggplot(d.sort_values("class"), aes(lfc, "nlp", color="class")) + geom_point(size=1.8, alpha=0.9, stroke=0)
         + geom_vline(xintercept=[-lfc_cut, lfc_cut], linetype="dashed", color="#666666")
         + geom_hline(yintercept=-np.log10(p_cut), linetype="dotted", color="#666666")
         + geom_text(lab, aes(lfc, "nlp", label=gene), size=7, color="black", adjust_text=adj)
         + scale_color_manual(values=cols) + labs(title=f"{title} (volcano)".strip(), subtitle=sub,
           x=xlab, y="-log10 (padj)", color="") + theme_crick() + theme(legend_title=element_blank()))
    m = (ggplot(d.sort_values("class"), aes("A", lfc, color="class")) + geom_point(size=1.8, alpha=0.9, stroke=0)
         + geom_hline(yintercept=0, color="black") + geom_hline(yintercept=[-lfc_cut, lfc_cut], linetype="dashed", color="#666666")
         + geom_text(lab, aes("A", lfc, label=gene), size=7, color="black", adjust_text=adj)
         + scale_color_manual(values=cols) + labs(title=f"{title} (MA)".strip(), subtitle=sub,
           x="log10 (mean of normalised counts + 1)", y=xlab, color="") + theme_crick() + theme(legend_title=element_blank()))
    return v, m

# ---- heatmap (python side): seaborn clustermap with sample colour bars -------------------------
def clustermap_samples(mat, col_colors=None, z_rows=True, **kw):
    """mat: genes x samples DataFrame. col_colors: Series/DataFrame of hex colours per sample
    (e.g. sampleColor and groupColor from sample_colors()). Row z-score, blue-white-red."""
    import seaborn as sns
    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list("crick_div", HEATMAP_DIVERGING)
    return sns.clustermap(mat, z_score=0 if z_rows else None, cmap=cmap, center=0, vmin=-3, vmax=3,
                          col_colors=col_colors, linewidths=0, cbar_kws={"label": "row z"}, **kw)

# ============================================================== 3. sc_base.py
"""sc_base.py - base conventions for single-cell / single-nuclei analyses (skill sc-rnaseq-base-skill).

scanpy first; Seurat only when an R method is needed (anndata -> Seurat one way only; R results come back as CSV).
Objects: <project_id>_full.h5ad and <project_id>_geosketch.h5ad always hold the LATEST state. Every analysis section
starts on the geosketch (USE_GEOSKETCH = True) and is re-run on the full object after review.
Paste into the notebook/chapter setup cell or import from this folder.
"""
import datetime, hashlib, json, os, re
from pathlib import Path
import numpy as np
import pandas as pd

HEX = re.compile(r"^#[0-9A-Fa-f]{6}([0-9A-Fa-f]{2})?$")

# ---------------------------------------------------------------------------------------------- design
def load_design(path):
    """design.yaml -> (design dict, samples DataFrame). The sample sheet path is relative to the yaml."""
    import yaml
    path = Path(path)
    d = yaml.safe_load(path.read_text())
    sheet = path.parent / d["samples_sheet"]
    samples = pd.read_csv(sheet, dtype=str) if sheet.exists() else pd.DataFrame()
    missing = [k for k, v in _walk(d) if isinstance(v, str) and v.strip().upper().startswith("ASK")]
    if missing:
        print("design: values still to be provided by the analyst ->", ", ".join(missing))
    return d, samples

def _walk(d, prefix=""):
    for k, v in d.items():
        if isinstance(v, dict):
            yield from _walk(v, f"{prefix}{k}.")
        else:
            yield f"{prefix}{k}", v

def object_paths(design, root):
    o = design["objects"]; base = Path(root) / o["dir"]
    return base / o["full"], base / o["geosketch"]

# ---------------------------------------------------------------------------------------------- input toggle
def geosketch_mode(design, use_geosketch=None):
    """Central geosketch / full-data switch for all downstream chapters.
    Priority: a chapter that passes use_geosketch=False (pre-processing: always all cells) keeps False; otherwise the
    environment variable SNIPF632_USE_GEOSKETCH (0/1, set by the Slurm job) wins, then design objects.use_geosketch
    (SNIPF632.design.yaml, default True), then the chapter value. Full-data re-run without code changes:
        sbatch --export=ALL,SNIPF632_USE_GEOSKETCH=0,... slurm/run_notebooks.sh   (or set use_geosketch: false in the yaml)"""
    if use_geosketch is False:
        return False
    env = os.environ.get("SNIPF632_USE_GEOSKETCH", "")
    if env in ("0", "1"):
        return env == "1"
    return bool(design["objects"].get("use_geosketch", True if use_geosketch is None else use_geosketch))

def load_input(design, root, use_geosketch=None, backed=None, force=None):
    """Load the latest object; geosketch or full object according to geosketch_mode().
    force='geosketch' / 'full' pins the object regardless of the switch (QC chapters that document the geosketch scans)."""
    import anndata as ad
    full, sk = object_paths(design, root)
    use = (force == "geosketch") if force in ("geosketch", "full") else geosketch_mode(design, use_geosketch)
    p = sk if use else full
    a = ad.read_h5ad(p, backed=backed)
    print(f"input: {'GEOSKETCH' if use else 'FULL'} object {p.name}: {a.n_obs:,} cells x {a.n_vars:,} genes")
    return a, use

# ---------------------------------------------------------------------------------------------- geosketch
def make_geosketch(adata, n=50000, basis="X_pca", seed=42):
    """Geometric sketch of n cells on `basis`. Returns a COPY of the subset: every obsm/layers/obs column is kept
    unchanged (no embedding is recomputed). The full object gets obs['in_geosketch']."""
    from geosketch import gs
    if adata.n_obs <= n:
        idx = np.arange(adata.n_obs)
    else:
        if basis not in adata.obsm:
            raise KeyError(f"{basis} missing - compute it on the full object first")
        idx = np.sort(np.asarray(gs(np.asarray(adata.obsm[basis]), n, replace=False, seed=seed)))
    adata.obs["in_geosketch"] = False
    adata.obs.iloc[idx, adata.obs.columns.get_loc("in_geosketch")] = True
    sk = adata[idx].copy()
    sk.uns["geosketch"] = dict(n=int(len(idx)), n_full=int(adata.n_obs), basis=basis, seed=int(seed),
                               date=datetime.date.today().isoformat())
    return sk

def sketch_from_full(full, sketch_cells):
    """Refresh the geosketch from the LATEST full object, keeping the same cells (after a full run)."""
    keep = full.obs_names.intersection(pd.Index(sketch_cells))
    sk = full[keep].copy(); sk.uns["geosketch"] = dict(full.uns.get("geosketch", {}), refreshed_from_full=True)
    return sk

# ---------------------------------------------------------------------------------------------- default UMAP
def set_default_reduction(adata, key, note=""):
    """Copy the selected best embedding to obsm['X_umap'] (the default slot) and record which one it is."""
    if key not in adata.obsm:
        raise KeyError(key)
    if key != "X_umap":
        adata.obsm["X_umap"] = np.asarray(adata.obsm[key]).copy()
    hist = json.loads(adata.uns.get("default_reduction_history", "[]"))      # JSON string: h5ad-safe
    hist.append(dict(source=key, date=datetime.date.today().isoformat(), note=note))
    adata.uns["default_reduction"] = key; adata.uns["default_reduction_history"] = json.dumps(hist)
    print(f"default reduction: obsm['X_umap'] <- obsm['{key}']")

# ---------------------------------------------------------------------------------------------- conventions
def add_sample_colors(adata, colour_csv):
    """sampleColor (and groupColor) from the project colour sheet (general-figure-and-sample-styles-skill)."""
    cols = pd.read_csv(colour_csv, dtype=str).set_index("sampleName")
    s = adata.obs["sampleName"].astype(str)
    adata.obs["sampleColor"] = s.map(cols["sampleColor"]).values
    if "groupColor" in cols: adata.obs["groupColor"] = s.map(cols["groupColor"]).values
    missing = sorted(set(s[adata.obs["sampleColor"].isna()]))
    if missing: raise ValueError(f"no colour for samples: {missing[:10]}")

def add_cluster_colors(adata, palette=None, cluster="clusterName"):
    """clusterColor per clusterName (explicit palette dict wins; otherwise a stable qualitative palette)."""
    import matplotlib as mpl
    levels = list(pd.Categorical(adata.obs[cluster]).categories)
    if palette is None:
        base = list(mpl.colormaps["tab20"].colors) + list(mpl.colormaps["tab20b"].colors) + list(mpl.colormaps["tab20c"].colors)
        palette = {c: mpl.colors.to_hex(base[i % len(base)]).upper() for i, c in enumerate(levels)}
    adata.obs["clusterColor"] = adata.obs[cluster].astype(str).map(palette).values
    adata.uns[f"{cluster}_colors"] = [palette[c] for c in levels]          # scanpy uses these directly

def check_conventions(adata, strict=True):
    """sampleName/sampleColor/clusterName/clusterColor present, hex, one colour per name; lists cta_ columns."""
    issues = []
    for name, col in (("sampleName", "sampleColor"), ("clusterName", "clusterColor")):
        if name not in adata.obs: issues.append(f"missing obs['{name}']"); continue
        if col not in adata.obs: issues.append(f"missing obs['{col}']"); continue
        bad = adata.obs[col].dropna().astype(str).map(lambda v: not HEX.match(v))
        if bad.any(): issues.append(f"{col}: non-hex values {sorted(set(adata.obs.loc[bad[bad].index, col]))[:5]}")
        per = adata.obs.groupby(name, observed=True)[col].nunique()
        if (per > 1).any(): issues.append(f"{col}: >1 colour for {list(per[per > 1].index[:5])}")
    if "X_umap" not in adata.obsm: issues.append("missing obsm['X_umap'] (default reduction)")
    cta = [c for c in adata.obs.columns if c.startswith("cta_") and not c.endswith("_color")
           and not pd.api.types.is_numeric_dtype(adata.obs[c])]      # numeric scores (_prob, _conf) need no colour column
    for c in cta:                                   # analyst rule 2026-11-22: every cta_<name> has a cta_<name>_color column
        cc = f"{c}_color"
        if cc not in adata.obs: issues.append(f"missing obs['{cc}'] for annotation {c}"); continue
        bad = adata.obs[cc].dropna().astype(str).map(lambda v: not HEX.match(v))
        if bad.any(): issues.append(f"{cc}: non-hex values")
        per = adata.obs.groupby(c, observed=True)[cc].nunique()
        if (per > 1).any(): issues.append(f"{cc}: >1 colour for {list(per[per > 1].index[:5])}")
    print(f"conventions: {'OK' if not issues else 'ISSUES'}; default reduction = {adata.uns.get('default_reduction', '?')}; "
          f"cta_ columns: {cta}")
    for i in issues: print("  -", i)
    if issues and strict: raise ValueError("; ".join(issues))
    return issues

# ---------------------------------------------------------------------------------------------- save latest
def save_latest(adata, design, root, which, notebook, manifest=None):
    """Write the LATEST object under its fixed name (which = 'full' | 'geosketch'), with md5 next to it and a row
    in <objects dir>/h5ad_md5_manifest.tsv (date, file, md5, size, cells, genes, notebook, sketch flag)."""
    full, sk = object_paths(design, root)
    p = full if which == "full" else sk
    p.parent.mkdir(parents=True, exist_ok=True)
    adata.uns["last_written_by"] = json.dumps(dict(notebook=notebook, which=which,
                                                   date=datetime.datetime.now().isoformat(timespec="seconds")))
    tmp = p.with_suffix(".h5ad.tmp")
    try:
        adata.write_h5ad(tmp); os.replace(tmp, p)              # atomic: the old latest object stays until success
    finally:
        if tmp.exists(): tmp.unlink()
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 24), b""): h.update(chunk)
    md5 = h.hexdigest(); (Path(str(p) + ".md5")).write_text(f"{md5}  {p.name}\n")
    man = Path(manifest) if manifest else p.parent / "h5ad_md5_manifest.tsv"
    new = not man.exists()
    with open(man, "a") as fh:
        if new: fh.write("date\tfile\tmd5\tsize_bytes\tn_cells\tn_genes\tnotebook\twhich\n")
        fh.write(f"{datetime.datetime.now().isoformat(timespec='seconds')}\t{p.name}\t{md5}\t{p.stat().st_size}\t"
                 f"{adata.n_obs}\t{adata.n_vars}\t{notebook}\t{which}\n")
    print(f"saved {which}: {p}  ({adata.n_obs:,} cells; md5 {md5})")
    return p, md5

# ---------------------------------------------------------------------------------------------- scanpy -> Seurat (one way)
def anndata_to_seurat_rds(adata, rds, counts_layer="counts", keep_obsm=("X_pca", "X_umap")):
    """Write a Seurat object (.rds) from an AnnData via anndata2ri + SingleCellExperiment (as in the project notebook
    template). One way only: Seurat objects are NEVER converted back to AnnData; R results return as CSV
    (export_seurat_results in sc_base.R -> import_r_results here)."""
    import anndata2ri, rpy2.robjects as ro
    a = adata.copy()
    if counts_layer in a.layers: a.layers["counts"] = a.layers[counts_layer]
    for c in a.obs.columns:                                   # categories as strings (anndata2ri limitation)
        if hasattr(a.obs[c], "cat"): a.obs[c] = a.obs[c].astype(str).astype("category")
    for c in a.var.columns:
        if hasattr(a.var[c], "cat"): a.var[c] = a.var[c].astype(str).astype("category")
    a.uns.clear(); a.obsp = {}; a.varm = {}
    for k in list(a.obsm): 
        if k not in keep_obsm: del a.obsm[k]
    anndata2ri.activate()
    try:
        sce = anndata2ri.py2rpy(a)
    finally:
        anndata2ri.deactivate()
    ro.globalenv["_sce_tmp"] = sce
    ro.r(f"""
      suppressMessages(library(Seurat))
      seu <- as.Seurat(`_sce_tmp`, counts = "counts", data = if ("X" %in% SummarizedExperiment::assayNames(`_sce_tmp`)) "X" else NULL)
      saveRDS(seu, file = "{rds}")
      rm(`_sce_tmp`); invisible(gc())
    """)
    print(f"Seurat object written: {rds} ({a.n_obs:,} cells)")

def import_r_results(adata, csv, cell_col="cell_id", prefix="", overwrite=False):
    """Bring results of an R package (exported from Seurat meta.data as CSV/TSV) into the AnnData obs by cell id."""
    sep = "\t" if str(csv).endswith((".tsv", ".txt")) else ","
    res = pd.read_csv(csv, sep=sep).set_index(cell_col)
    res.columns = [f"{prefix}{c}" for c in res.columns]
    clash = [c for c in res.columns if c in adata.obs.columns]
    if clash and not overwrite: raise ValueError(f"columns exist already (use prefix or overwrite=True): {clash}")
    n_in = adata.obs_names.isin(res.index).sum()
    for c in res.columns: adata.obs[c] = res[c].reindex(adata.obs_names).values
    print(f"imported {len(res.columns)} column(s) from {Path(csv).name}: {n_in:,}/{adata.n_obs:,} cells matched")
    if n_in < adata.n_obs: print(f"  NOTE: {adata.n_obs - n_in:,} cells without a value (NA)")
    return list(res.columns)

def import_r_embedding(adata, csv, key, cell_col="cell_id"):
    """Embedding computed in R (export_seurat_reduction) -> adata.obsm[key]; cells missing in R get NaN."""
    emb = pd.read_csv(csv).set_index(cell_col).reindex(adata.obs_names)
    adata.obsm[key] = emb.to_numpy(dtype=float)
    print(f"obsm['{key}'] <- {Path(csv).name}: {emb.shape[1]} dims, {emb.notna().all(axis=1).sum():,}/{adata.n_obs:,} cells")

# ============================================================== 4. project utilities (project 632, analysis V2)
import os, sys, json, datetime, warnings
from pathlib import Path
import numpy as np
import pandas as pd

DEV = os.environ.get("SNIPF632_DEV", "0") == "1"        # small test subset (Slurm smoke tests); never for reports

def project_root(start=None, marker=".project_structure.json"):
    p = Path(start or Path.cwd()).resolve()
    for q in [p, *p.parents]:
        if (q / marker).exists():
            return q
    raise FileNotFoundError(f"{marker} not found above {p}")

ROOT = project_root()
DATA, WORK, HTML, ENVS = ROOT / "data", ROOT / "workdir", ROOT / "html_local", ROOT / "envs"
REPO = ROOT / "scripts" / "snIPF_GSE286182"
DESIGN_YAML = REPO / "design" / "SNIPF632.design.yaml"
V2WORK = WORK / ("analysis_dev" if DEV else "analysis")       # intermediate files of this analysis
V2WORK.mkdir(parents=True, exist_ok=True)

def load_ipf_design():
    """design dict + sample sheet (included samples only). In DEV mode objects go to workdir/analysis_dev."""
    d, s = load_design(DESIGN_YAML)
    s = s[s["include"].astype(str).str.lower() == "true"].reset_index(drop=True)
    if DEV:
        d["objects"]["dir"] = str((V2WORK / "anndata").relative_to(ROOT))
        d["objects"]["geosketch_n"] = 3000
    return d, s

def setup_chapter(chapter):
    """call once at the top of every chapter notebook (cwd = book folder)"""
    import matplotlib
    matplotlib.use("Agg")
    patch_scanpy_neighbors()          # pynndescent 0.7 / scanpy 1.11 compatibility
    patch_umap_contiguous()           # umap-learn 0.6 / scanpy 1.11 compatibility
    rn_init(chapter)
    set_mpl_style()
    warnings.filterwarnings("ignore", category=FutureWarning)
    import logging
    logging.getLogger("fontTools").setLevel(logging.WARNING)   # PDF font subsetting would flood the notebook output
    d, s = load_ipf_design()
    print(f"chapter {chapter} | project root {ROOT} | DEV={DEV} | {len(s)} included samples | "
          f"{datetime.datetime.now().isoformat(timespec='seconds')}")
    return d, s

def show(x):
    """display helper output (raw HTML blocks) as markdown so Quarto renders it from the stored notebook output"""
    from IPython.display import display, Markdown
    display(Markdown(x))

def fig_show(fig, base, text, dpi=150):
    """matplotlib/seaborn figure -> png + pdf, numbered legend with pdf link; closes the figure"""
    import matplotlib.pyplot as plt
    rn_save_fig(fig, base, dpi=dpi); plt.close(fig)
    show(rn_figure(base, text))

def gg_save(p, base, width=7, height=5, dpi=150):
    """plotnine plot -> png + pdf in report_figures/"""
    p.save(_S["fig_dir"] / f"{base}.pdf", width=width, height=height, verbose=False)
    p.save(_S["fig_dir"] / f"{base}.png", width=width, height=height, dpi=dpi, verbose=False)
    return base

def gg_show(p, base, text, width=7, height=5):
    gg_save(p, base, width, height); show(rn_figure(base, text))

def table_show(df, base, text, init=False):
    if init: show(rn_tables_init())
    show(rn_table(df.reset_index(drop=True), base, text))

def safe(s):
    import re
    return re.sub(r"[^A-Za-z0-9]+", "_", str(s)).strip("_")

def categorical_colors(levels, palette=None):
    """dict level -> hex; Crick GROUP_BASE first, then tab20 family for many categories"""
    import matplotlib as mpl
    levels = list(levels)
    if palette: return {l: palette[l] for l in levels}
    if len(levels) <= len(GROUP_BASE):
        cols = GROUP_BASE[:len(levels)]
    else:
        base = list(mpl.colormaps["tab20"].colors) + list(mpl.colormaps["tab20b"].colors) + list(mpl.colormaps["tab20c"].colors)
        cols = [mpl.colors.to_hex(base[i % len(base)]).upper() for i in range(len(levels))]
    return dict(zip(levels, cols))

def embedding_plot(adata, basis, color, title, subtitle="", palette=None, size=None, legend=True, ax=None):
    """scatter of an embedding coloured by an obs column (categorical: palette dict; numeric: viridis)"""
    import matplotlib.pyplot as plt
    xy = np.asarray(adata.obsm[basis])[:, :2]
    own = ax is None
    if own: fig, ax = plt.subplots(figsize=(7.5, 6))
    size = size or max(0.5, min(8, 60000 / adata.n_obs))
    v = adata.obs[color]
    order = np.random.default_rng(0).permutation(adata.n_obs)
    if isinstance(v.dtype, pd.CategoricalDtype) or v.dtype == object or v.dtype == bool:
        v = v.astype(str); levels = sorted(v.unique())
        pal = palette or categorical_colors(levels)
        ax.scatter(xy[order, 0], xy[order, 1], c=v.iloc[order].map(pal).fillna("#BEBEBE"), s=size, linewidths=0, rasterized=True)
        if legend and len(levels) <= 60:
            from matplotlib.lines import Line2D
            h = [Line2D([0], [0], marker="o", ls="", color=pal.get(l, "#BEBEBE"), label=l, markersize=5) for l in levels]
            ax.legend(handles=h, loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False, fontsize=7,
                      ncol=1 if len(levels) <= 25 else 2)
    else:
        sc_ = ax.scatter(xy[order, 0], xy[order, 1], c=np.asarray(v)[order], s=size, cmap="viridis", linewidths=0, rasterized=True)
        plt.colorbar(sc_, ax=ax, fraction=0.04)
    ax.set_xticks([]); ax.set_yticks([]); ax.grid(False)
    ax.set_xlabel(f"{basis.replace('X_', '').upper()} 1"); ax.set_ylabel(f"{basis.replace('X_', '').upper()} 2")
    ax.set_title(title + (f"\n{subtitle}" if subtitle else ""), loc="left", fontsize=11)
    return (fig if own else ax)

def object_note(adata, use_geosketch):
    return (f"geosketch, {adata.n_obs:,} nuclei" if use_geosketch else f"full object, {adata.n_obs:,} nuclei")

def add_cta_colors(adata, col, palette=None):
    """cta_<name>_color column (+ uns['<col>_colors'] in category order) for an annotation column. palette: dict level -> hex;
    levels without a colour get colours from the tab20 family that are not used by the palette. Returns the full palette."""
    import matplotlib as mpl
    v = adata.obs[col]
    if not isinstance(v.dtype, pd.CategoricalDtype): v = pd.Categorical(v.astype(str)); adata.obs[col] = v
    levels = list(adata.obs[col].cat.categories)
    pal = dict(palette or {})
    base = [mpl.colors.to_hex(c).upper() for c in list(mpl.colormaps["tab20"].colors) + list(mpl.colormaps["tab20b"].colors) + list(mpl.colormaps["tab20c"].colors)]
    free = [c for c in base if c not in {x.upper() for x in pal.values()}]
    for i, l in enumerate([l for l in levels if l not in pal]): pal[l] = free[i % len(free)]
    adata.obs[f"{col}_color"] = adata.obs[col].astype(str).map(pal).values
    adata.uns[f"{col}_colors"] = [pal[l] for l in levels]
    return pal

def env_record():
    import subprocess
    print(subprocess.run([sys.executable, "-m", "pip", "freeze"], capture_output=True, text=True).stdout)

def _contiguous_fss(orig):
    def fss(X, n_neighbors, random_state, metric, metric_kwds={}, knn_indices=None, knn_dists=None, *a, **k):
        if knn_indices is not None: knn_indices = np.ascontiguousarray(knn_indices)
        if knn_dists is not None: knn_dists = np.ascontiguousarray(knn_dists, dtype=np.float32)
        return orig(X, n_neighbors, random_state, metric, metric_kwds, knn_indices, knn_dists, *a, **k)
    fss._snipf632_patched = True
    return fss

def patch_umap_contiguous():
    """umap-learn 0.6 compiles fuzzy_simplicial_set with C-contiguous kNN arrays; scanpy 1.11 and scib-metrics 0.5.6
    pass non-contiguous slices. Make them contiguous (values unchanged). Patches umap itself and scib's imported name."""
    import umap.umap_ as _uu
    if not getattr(_uu.fuzzy_simplicial_set, "_snipf632_patched", False):
        _uu.fuzzy_simplicial_set = _contiguous_fss(_uu.fuzzy_simplicial_set)

def patch_scib_umap():
    """call after importing scib_metrics: also patch the name scib-metrics imported from umap"""
    patch_umap_contiguous()
    import scib_metrics.nearest_neighbors._dataclass as _dc
    if not getattr(_dc.fuzzy_simplicial_set, "_snipf632_patched", False):
        _dc.fuzzy_simplicial_set = _contiguous_fss(_dc.fuzzy_simplicial_set)

def patch_pertpy_statsmodels():
    """pertpy 0.10 imports multipletests from statsmodels.sandbox.stats.multicomp, removed in statsmodels 0.15:
    re-export it there before `import pertpy` (no change of installed packages)."""
    import statsmodels.sandbox.stats.multicomp as _mc
    from statsmodels.stats.multitest import multipletests
    if not hasattr(_mc, "multipletests"):
        _mc.multipletests = multipletests

def patch_scanpy_neighbors():
    """pynndescent >= 0.7 returns scipy csr_array kNN graphs; scanpy 1.11 neighbours expects csr_matrix (.getnnz).
    Convert before scanpy reads the graph (type conversion only; values unchanged)."""
    import scipy.sparse as _sp, scanpy.neighbors as _nb
    orig = getattr(_nb, "_gid_orig", _nb._get_indices_distances_from_sparse_matrix)
    def gid(d, n_neighbors):
        if isinstance(d, _sp.sparray): d = _sp.csr_matrix(d)
        return orig(d, n_neighbors)
    _nb._gid_orig = orig; _nb._get_indices_distances_from_sparse_matrix = gid

# ---------------------------------------------------------------------------------------------- BioLOGIC website
def biologic_dge_columns(dge_dir, project_id, site_url="https://biologic.crick.ac.uk", max_len=63):
    """Column names of the DGE results in the BioLOGIC gene table <project_id>_sc_rna_seq_table and the matching
    2D-scatterplot URLs (skill sc-create-biologic-website). ONE function for the website upload (03_biologic) and the
    report links (02_dge_analysis/03_dge_volcano_ma), so both always agree.
      contrast_<i>_logFC_<name>  log2 fold change          (volcano x, MA y)
      contrast_<i>_padj_<name>   adjusted p value
      contrast_<i>_lg10p_<name>  -log10(padj)              (volcano y)
      add_MA_cts_MA_Avg_<name>   mean log expression       (MA x)
    i = position among the tested contrasts (status ok) in contrasts.csv order. Names longer than max_len (MySQL limit
    64) drop the repeated cell type of the reference group (DGE_<ct>_IPF_vs_Control), then are truncated."""
    dge_dir = Path(dge_dir)
    con = pd.read_csv(dge_dir / "contrasts.csv")
    info = pd.read_csv(dge_dir / "dge_contrast_info.csv")
    con = con[con.contrast.isin(info.loc[info.status == "ok", "contrast"])].reset_index(drop=True)
    rows = []
    for i, r in enumerate(con.itertuples(index=False), 1):
        pre = max(len(f"contrast_{i}_lg10p_"), len("add_MA_cts_MA_Avg_"))
        name = re.sub(r"[^A-Za-z0-9_]", "_", r.contrast)
        if pre + len(name) > max_len:
            (ca, da), (cb, db) = r.group_a.split("|"), r.group_b.split("|")
            if ca == cb:
                name = re.sub(r"[^A-Za-z0-9_]", "_", f"DGE_{ca}_{da}_vs_{db}")
        name = name[: max_len - pre]
        d = dict(contrast=r.contrast, index=i, celltype=r.group_a.split("|")[0], db_name=name,
                 logFC=f"contrast_{i}_logFC_{name}", padj=f"contrast_{i}_padj_{name}",
                 lg10p=f"contrast_{i}_lg10p_{name}", ma=f"add_MA_cts_MA_Avg_{name}")
        base = f"{site_url.rstrip('/')}/{project_id}/scatterplot"
        d["volcano_url"] = f"{base}?x_axis={d['logFC']}&y_axis={d['lg10p']}"
        d["ma_url"] = f"{base}?x_axis={d['ma']}&y_axis={d['logFC']}"
        rows.append(d)
    out = pd.DataFrame(rows)
    cols = out[["logFC", "padj", "lg10p", "ma"]].values.ravel()
    assert len(set(cols)) == len(cols) and max(map(len, cols)) <= max_len, "BioLOGIC DGE column names not unique / too long"
    return out

def biologic_link(url, text="here"):
    """HTML link to an interactive BioLOGIC plot (for figure legends)"""
    return f'<a href="{html.escape(url)}" target="_blank">{html.escape(text)}</a>'
