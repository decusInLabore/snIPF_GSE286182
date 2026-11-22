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
