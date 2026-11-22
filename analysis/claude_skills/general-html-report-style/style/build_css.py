#!/usr/bin/env python3
"""Build snipf632.report.style.css from the template: embeds the bioLOGIC lockup and the
Crick partner strip as data URIs (no file is fetched at view time).
Usage:  python build_css.py            (run from anywhere; paths are relative to this file)
        python build_css.py --install <report_dir>   (also copy the 4 design files into a Quarto book folder)
"""
import base64, pathlib, shutil, sys
HERE = pathlib.Path(__file__).resolve().parent
SKILL = HERE.parent
A = SKILL / "assets"
def uri(f, mime):
    return f"data:{mime};base64," + base64.b64encode((A / f).read_bytes()).decode()
css = (HERE / "snipf632.report.style.css.tmpl").read_text()
css = css.replace("@@PROJECT_MARK@@", uri("biologic_lockup_horizontal.svg", "image/svg+xml"))
css = css.replace("@@PARTNERS@@", uri("crick_partners.png", "image/png"))
DD_MAX = 200   # number of items a drop-down menu can hold; raise and rebuild if needed
sel = ".report-dropdown > input.rd-in:nth-of-type({k}):checked ~ "
rules = []
for k in range(1, DD_MAX + 1):
    rules.append(sel.format(k=k) + f".rd-panels > .rd-panel:nth-of-type({k}) {{ display: block; }}")
    rules.append(sel.format(k=k) + f"details .rd-cur:nth-of-type({k}) {{ display: inline; }}")
    rules.append(sel.format(k=k) + f"details .rd-list > label:nth-of-type({k}) {{ background-color: var(--report-accent); font-weight: 700; }}")
css = css.replace("@@DROPDOWN_RULES@@", "\n".join(rules)).replace("@@DD_MAX@@", str(DD_MAX))
assert "@@" not in css
plain = (HERE / "snipf632.plain.style.css.tmpl").read_text().replace("@@DROPDOWN_RULES@@", "\n".join(rules)).replace("@@DD_MAX@@", str(DD_MAX))
assert "@@" not in plain
(HERE / "snipf632.plain.style.css").write_text(plain)
print("written", HERE / "snipf632.plain.style.css")
(HERE / "snipf632.report.style.css").write_text(css)
print("written", HERE / "snipf632.report.style.css")
if len(sys.argv) == 3 and sys.argv[1] == "--install":
    dest = pathlib.Path(sys.argv[2]); dest.mkdir(parents=True, exist_ok=True)
    for f in [HERE / "snipf632.report.style.css", HERE / "snipf632.theme.scss", A / "crick_logo.png", A / "logo.ico"]:
        shutil.copy2(f, dest / f.name)
    print("installed design files into", dest)
