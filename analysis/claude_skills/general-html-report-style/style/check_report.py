#!/usr/bin/env python3
"""check_report.py - post-render check for project 632 HTML reports (skill general-html-report-style).

Usage:  python check_report.py <html_dir> [--main Main_Analysis.html] [--quarto <book_dir>/_quarto.yml] [--json out.json]
        <html_dir> = rendered output folder (e.g. html_local/<book>/) or a folder with plain pages.
Exit code 0 = all checks passed, 1 = at least one FAIL. WARN lines do not fail the check.

Checks
  1 external loads  : <script src>, <link href>, <img/source/embed/iframe src>, CSS url()/@import that are not data: URIs
                      and point to http(s)/protocol-relative URLs or to *_files/ / site_libs/ (JavaScript must not be needed
                      from separate files; inline JS inside dynamic tables is allowed)
  2 broken links    : every relative href/src (not #anchor, mailto:, http(s):, data:) must exist on disk
  3 numbering       : "Figure N:" / "Table N:" legends across all pages, in sidebar order, run 1..n without gaps/duplicates;
                      each legend has the prefix in bold and a download link; download targets are unique
  4 file endings    : book main page .html, every chapter .htm (index.html redirect stubs allowed); sidebar links agree
  5 JS-free layout  : no panel-tabset / <select onchange> / onclick-only content; code blocks folded (<details class="code-fold">)
"""
import argparse, json, re, sys
from pathlib import Path
from urllib.parse import unquote, urlparse

LEG = re.compile(r'<p class="report-legend">(.*?)</p>', re.S)
NUM = re.compile(r'(<b>|<strong>)?\s*(Figure|Table)\s+(\d+):\s*(</b>|</strong>)?')

class Result:
    def __init__(self): self.rows = []
    def add(self, level, check, page, msg): self.rows.append(dict(level=level, check=check, page=page, msg=msg))
    @property
    def failed(self): return any(r["level"] == "FAIL" for r in self.rows)

def pages_of(d):
    return sorted([p for p in d.glob("*.htm")] + [p for p in d.glob("*.html")])

def is_stub(text):
    return 'http-equiv="refresh"' in text and len(text) < 2000

def sidebar_order(main_text):
    hrefs = re.findall(r'<a[^>]*class="[^"]*sidebar-link[^"]*"[^>]*href="([^"#]+)"', main_text)
    hrefs += re.findall(r'<a[^>]*href="([^"#]+)"[^>]*class="[^"]*sidebar-link', main_text)
    seen, out = set(), []
    for h in hrefs:
        h = Path(unquote(h)).name
        if h not in seen: seen.add(h); out.append(h)
    return out

def strip_inline_js(t):
    # remove <script>...</script> bodies (inline JS is allowed) so their text is not scanned as markup
    return re.sub(r"<script\b(?![^>]*\bsrc=)[^>]*>.*?</script>", "<script></script>", t, flags=re.S)

def check_external(res, page, t):
    for tag, attr in [("script", "src"), ("img", "src"), ("source", "src"), ("embed", "src"), ("iframe", "src")]:
        for v in re.findall(rf'<{tag}\b[^>]*\b{attr}="([^"]*)"', t, re.I):
            if v.startswith("data:"): continue
            if re.match(r"(https?:)?//", v) or "_files/" in v or "site_libs/" in v or tag == "script":
                res.add("FAIL" if tag != "iframe" else "WARN", "external", page, f"<{tag} {attr}={v[:90]}>")
    for v in re.findall(r'<link\b[^>]*\bhref="([^"]*)"', t, re.I):
        if v.startswith("data:"): continue
        if re.match(r"(https?:)?//", v) or "_files/" in v or "site_libs/" in v or v.endswith((".css", ".js")):
            res.add("FAIL", "external", page, f"<link href={v[:90]}>")
    for v in re.findall(r'url\(\s*["\']?((?:https?:)?//[^)"\']+)', t):
        res.add("FAIL", "external", page, f"css url({v[:90]})")
    for v in re.findall(r'@import\s+(?:url\()?["\']?([^"\');]+)', t):
        if not v.startswith("data:"): res.add("FAIL", "external", page, f"@import {v[:90]}")

def check_links(res, d, page, t):
    for v in re.findall(r'<a\b[^>]*\bhref="([^"]*)"', t, re.I):
        if not v or v.startswith(("#", "mailto:", "data:", "javascript:")) or urlparse(v).scheme in ("http", "https"):
            continue
        target = (d / unquote(v.split("#")[0].split("?")[0])).resolve()
        if not target.exists():
            res.add("FAIL", "links", page, f"broken link: {v}")

def check_legends(res, page, t, seen_targets, numbers):
    for leg in LEG.findall(t):
        m = NUM.search(leg)
        if not m:
            res.add("WARN", "numbering", page, f"legend without Figure/Table number: {re.sub('<[^>]+>', '', leg)[:70]}")
            continue
        kind, n = m.group(2), int(m.group(3))
        numbers[kind].append((n, page))
        if not (m.group(1) and m.group(4)):
            res.add("FAIL", "numbering", page, f"{kind} {n}: prefix not bold")
        links = re.findall(r'<a\b[^>]*href="([^"]+)"[^>]*>\s*here\s*</a>', leg)
        if not links:
            res.add("FAIL", "numbering", page, f"{kind} {n}: no 'here' download link")
        for l in links:
            want = (".pdf",) if kind == "Figure" else (".xlsx", ".csv")
            if not l.lower().endswith(want):
                res.add("WARN", "numbering", page, f"{kind} {n}: download link is not {'/'.join(want)}: {l}")
            if l in seen_targets:
                res.add("FAIL", "numbering", page, f"{kind} {n}: download link reused (also {seen_targets[l]}): {l}")
            seen_targets[l] = f"{kind} {n} on {page}"
        if 'target="_blank"' not in leg:
            res.add("WARN", "numbering", page, f"{kind} {n}: link does not open in a new tab")

def check_sequence(res, numbers, unit):
    for kind, lst in numbers.items():
        ns = [n for n, _ in lst]
        if not ns: continue
        exp = list(range(1, len(ns) + 1))
        if ns != exp:
            dup = sorted({n for n in ns if ns.count(n) > 1})
            miss = sorted(set(range(1, max(ns) + 1)) - set(ns))
            order = "" if ns == sorted(ns) else " (out of order)"
            res.add("FAIL", "numbering", unit, f"{kind}s: found {ns[:40]}{'...' if len(ns) > 40 else ''}; "
                    f"gaps {miss[:20]}, duplicates {dup[:20]}{order}")
        else:
            res.add("OK", "numbering", unit, f"{kind}s 1..{len(ns)} continuous")

def check_js_free(res, page, t):
    if "panel-tabset" in t: res.add("FAIL", "js-free", page, "panel-tabset needs JavaScript; use the CSS drop-down")
    if re.search(r"<select[^>]*onchange=", t): res.add("FAIL", "js-free", page, "<select onchange> drop-down needs JavaScript")
    if re.search(r'class="[^"]*collapse(?! show)[^"]*"[^>]*id="quarto-sidebar-section', t):
        res.add("WARN", "js-free", page, "collapsed sidebar section (set sidebar collapse-level: 99)")
    n_fold = len(re.findall(r'<details class="code-fold"', t))
    n_open = len(re.findall(r'<details class="code-fold" open', t))
    n_cells = len(re.findall(r'<div class="cell"', t))
    if n_open: res.add("FAIL", "code", page, f"{n_open} code block(s) not folded")
    if n_cells and n_fold == 0: res.add("WARN", "code", page, "code cells present but no folded code (code-fold: true?)")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("html_dir"); ap.add_argument("--main"); ap.add_argument("--quarto"); ap.add_argument("--json")
    a = ap.parse_args()
    d = Path(a.html_dir).resolve(); res = Result()
    pages = pages_of(d)
    if not pages: print(f"no .html/.htm pages in {d}"); sys.exit(1)
    texts = {p.name: p.read_text(errors="replace") for p in pages}
    real = {n: t for n, t in texts.items() if not is_stub(t)}

    # ---- 4 endings + page order
    htmls = [n for n in real if n.endswith(".html")]
    main_page = a.main or (htmls[0] if len(htmls) == 1 else None)
    if a.quarto:
        import yaml
        y = yaml.safe_load(Path(a.quarto).read_text())
        files = []
        def walk(x):
            if isinstance(x, dict):
                if "file" in x: files.append(x["file"])
                for v in x.values(): walk(v)
            elif isinstance(x, list):
                for v in x: walk(v)
        walk(y.get("website", {}).get("sidebar", {}).get("contents", []))
        order = []
        for f in files:
            stem = Path(f).stem
            hit = [n for n in real if Path(n).stem == stem]
            if not hit: res.add("FAIL", "endings", f, "page in _quarto.yml sidebar not rendered"); continue
            order.append(hit[0])
        main_page = main_page or (order[0] if order else None)
    else:
        order = sidebar_order(real[main_page]) if main_page in real else []
        order = [n for n in order if n in real]
    is_book = bool(order) and len(order) > 1
    if is_book:
        for n in order:
            if n == main_page:
                if not n.endswith(".html"): res.add("FAIL", "endings", n, "main page must end in .html")
            elif not n.endswith(".htm"):
                res.add("FAIL", "endings", n, "chapter must end in .htm")
        extra_html = [n for n in htmls if n != main_page and n in order]
        for n in extra_html: res.add("FAIL", "endings", n, "second .html page in a book (chapters use .htm)")
        if not any(r["check"] == "endings" for r in res.rows):
            res.add("OK", "endings", "*", f"main {main_page}; {len(order) - 1} chapter(s) .htm")
        loose = [n for n in real if n not in order]
        for n in loose: res.add("WARN", "endings", n, "page not in the book sidebar; checked as a stand-alone page")
    else:
        loose = sorted(real); order = []
        res.add("OK", "endings", "*", f"{len(loose)} stand-alone page(s); no book sidebar found")

    # ---- 1, 2, 3, 5 per page; numbering runs across the book, and per page for stand-alone pages
    seen_targets = {}
    units = ([("book", order)] if order else []) + [(n, [n]) for n in loose]
    for unit, members in units:
        numbers = {"Figure": [], "Table": []}
        for n in members:
            t = real[n]; ts = strip_inline_js(t)
            check_external(res, n, ts); check_links(res, d, n, ts); check_js_free(res, n, ts)
            check_legends(res, n, ts, seen_targets, numbers)
        check_sequence(res, numbers, unit)
    for c in ("external", "links", "js-free", "code"):
        if not any(r["check"] == c for r in res.rows): res.add("OK", c, "*", "no problems")

    for r in sorted(res.rows, key=lambda r: ("FAIL", "WARN", "OK").index(r["level"])):
        print(f'{r["level"]:4}  {r["check"]:9}  {r["page"]:40}  {r["msg"]}')
    print(f'\n{"FAILED" if res.failed else "PASSED"}: {len(real)} page(s) in {d}')
    if a.json: Path(a.json).write_text(json.dumps(res.rows, indent=1))
    sys.exit(1 if res.failed else 0)

if __name__ == "__main__":
    main()
