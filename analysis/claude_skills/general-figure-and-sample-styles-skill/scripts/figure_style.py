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
