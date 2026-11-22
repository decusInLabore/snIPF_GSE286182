#!/usr/bin/env python3
"""plain_page.py - write a self-contained HTML page in the project 632 house style WITHOUT Quarto
(skill general-html-report-style). Crick logo with the bioLOGIC lockup underneath, black + green rules,
authors / repository / partner strip in the footer. All CSS and images are inline; no JavaScript.

Python:
    from plain_page import write_plain_page
    write_plain_page("FeatureView", body_html, "html_local/FeatureView.html",
                     nav=[("Overview", None), ("Main analysis", "Main_Analysis.html")],
                     subtitle="Gateway to the interactive viewers")
CLI:
    python plain_page.py --title "My page" --body body.html --out html_local/page.html
Figures/tables inside body_html: use the report_helpers legend / drop-down functions (same CSS classes).
"""
import argparse, base64, datetime, html, pathlib, re

HERE = pathlib.Path(__file__).resolve().parent
SKILL = HERE.parent
REPO_V2 = SKILL.parent.parent            # .../analysis

def _uri(path, mime):
    return f"data:{mime};base64," + base64.b64encode(pathlib.Path(path).read_bytes()).decode()

def _authors(authors_yml=None):
    """[(name, email)] from analysis/report_authors.yml (simple parser; no yaml dependency)."""
    p = pathlib.Path(authors_yml) if authors_yml else REPO_V2 / "report_authors.yml"
    if not p.exists():
        raise FileNotFoundError(f"{p} missing - ask the user for author(s) and email(s) first (skill section 0)")
    names = re.findall(r"-\s*name:\s*(.+)", p.read_text())
    emails = re.findall(r"email:\s*(.+)", p.read_text())
    names = [n.strip().strip('"') for n in names if "Francis Crick" not in n and "Bioinformatics" not in n]
    return list(zip(names, [e.strip().strip('"') for e in emails]))

def write_plain_page(title, body_html, out, nav=None, subtitle=None, authors_yml=None, date=None):
    """nav: list of (text, href) - href None makes a section label. Returns the output path."""
    auth = _authors(authors_yml)
    a_footer = ", ".join(f'{html.escape(n)} (<a href="mailto:{e}">{html.escape(e)}</a>)' for n, e in auth)
    a_meta = "".join(f'<div><span class="pp-label">Author</span><br>{html.escape(n)} · '
                     f'<a href="mailto:{e}">{html.escape(e)}</a></div>' for n, e in auth)
    date = date or datetime.date.today().strftime("%d %B %Y")
    meta = (f'<div>{html.escape(subtitle)}</div>' if subtitle else "") + a_meta + \
           f'<div><span class="pp-label">Date</span><br>{date}</div>'
    navh = "".join(f'<div class="pp-section">{html.escape(t)}</div>' if h is None
                   else f'<a href="{h}">{html.escape(t)}</a>' for t, h in (nav or []))
    A = SKILL / "assets"
    page = (SKILL / "templates" / "plain_page.html.template").read_text()
    for k, v in {"@@CSS@@": (HERE / "snipf632.plain.style.css").read_text(),
                 "@@FAVICON@@": _uri(A / "logo.ico", "image/x-icon"),
                 "@@CRICK_LOGO@@": _uri(A / "crick_logo.png", "image/png"),
                 "@@BIOLOGIC@@": _uri(A / "biologic_lockup_horizontal.svg", "image/svg+xml"),
                 "@@PARTNERS@@": _uri(A / "crick_partners.png", "image/png"),
                 "@@NAV@@": navh, "@@META@@": meta, "@@AUTHORS@@": a_footer,
                 "@@BODY@@": body_html, "@@TITLE@@": html.escape(title)}.items():
        page = page.replace(k, v)
    out = pathlib.Path(out); out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(page)
    return out

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--title", required=True); ap.add_argument("--body", required=True, help="file with body HTML")
    ap.add_argument("--out", required=True); ap.add_argument("--subtitle"); ap.add_argument("--authors")
    a = ap.parse_args()
    print(write_plain_page(a.title, pathlib.Path(a.body).read_text(), a.out, subtitle=a.subtitle, authors_yml=a.authors))
