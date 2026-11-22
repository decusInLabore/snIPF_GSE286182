"""web_deploy.py - publish rendered reports on a BioLOGIC website (skill sc-create-biologic-website). Self-contained:
pandas (+ pdftoppm from poppler or PyMuPDF for slides; LibreOffice `soffice` for .pptx -> pdf if available).

Server rules (FrancisCrickInstitute/biologic, src/core/Classes/Router.php, PageController.php):
  * <web_data_dir>/<project_id>/html/*.html at TOP LEVEL -> one navigation tab per file (tab = file name, [A-Za-z0-9_-]);
    .htm files are pages without a tab (book chapters). html in sub-folders is never a tab.
  * <web_data_dir>/<project_id>/slides/* (next to html/) -> "Slideshow" tab; images are shown in file-name order,
    so use zero-padded names (slide_01.jpg ...).
  * served as <site_url>/mdata/<project_id>/html/<file>; only JavaScript embedded in the page works.

    import web_deploy as wd
    pages, stubs, book_of = wd.collect(report_dirs, extra_pages)
    chk = wd.check_pages(pages, root)                   # FAIL = external scripts / CDN / *_files / site_libs
    res = wd.publish(pages, stubs, book_of, report_dirs, web_dir, prefixes, backup_stamp)
    wd.verify(web_dir)
    wd.slides_from_presentation(pptx_or_pdf, slides_dir)
"""
import os, re, shutil, subprocess, datetime
from pathlib import Path
from urllib.parse import urlsplit, unquote
import pandas as pd

ATTR = re.compile(r"""(\b(?:href|src)\s*=\s*)(["'])(.*?)\2""", re.I | re.S)
def is_external(u): return bool(re.match(r"^(https?:)?//", u, re.I))
def _skip(u): return (not u) or u.startswith(("#", "data:", "mailto:", "javascript:")) or is_external(u) or bool(re.match(r"^[a-z]+:", u, re.I))

def redirect_target(p):
    m = re.search(r"http-equiv=[\"']refresh[\"'][^>]*URL='?([^'\">]+)", Path(p).read_text(errors="replace"), re.I)
    return m.group(1) if m else None

def collect(report_dirs, extra_pages=()):
    """report_dirs: {key: folder of a rendered report/book}; extra_pages: single top-level pages (e.g. FeatureView.html)"""
    pages, stubs, book_of = [], [], {}
    for k, d in report_dirs.items():
        for p in sorted(Path(d).glob("*.htm*")):
            (stubs if redirect_target(p) else pages).append(p); book_of[p.resolve()] = k
    for p in map(Path, extra_pages):
        if p.exists(): pages.append(p); book_of[p.resolve()] = None
    return pages, stubs, book_of

def check_pages(pages, root=None):
    rows = []
    for p in pages:
        t = Path(p).read_text(errors="replace")
        loads = (re.findall(r"<(?:script|img|source|embed)[^>]*\bsrc\s*=\s*[\"']([^\"']+)[\"']", t, re.I)
                 + re.findall(r"<link[^>]*\bhref\s*=\s*[\"']([^\"']+)[\"']", t, re.I)
                 + re.findall(r"url\(\s*[\"']?((?!data:)[^\"')]+)", t) + re.findall(r"@import\s+[\"']([^\"']+)", t))
        bad = sorted(set(u for u in loads if not u.startswith("data:") and
                         (is_external(u) or re.search(r"(?:_files|site_libs)/", u) or u.endswith(".js"))))
        rows.append(dict(file=str(p if root is None else Path(p).relative_to(root)), size_MB=round(Path(p).stat().st_size / 1e6, 2),
                         status="OK" if not bad else "FAIL", details="; ".join(bad)[:400]))
    return pd.DataFrame(rows)

def publish(pages, stubs, book_of, report_dirs, web_dir, prefixes=None, backup_stamp=None, tabs_expected=None):
    """Flatten: every page to the top level of web_dir (clashing names get '<prefix>_'), linked files to
    web_dir/<key>/..., links rewritten. An existing web_dir is moved once to html_bak_<stamp>."""
    web_dir = Path(web_dir); stamp = backup_stamp or datetime.date.today().strftime("%Y%m%d")
    prefixes = prefixes or {k: re.sub(r"[^A-Za-z0-9]", "", k)[:8].upper() for k in report_dirs}
    names = pd.Series([p.name for p in pages]); clash = set(names[names.duplicated(keep=False)])
    flat = {p.resolve(): (f"{prefixes[book_of[p.resolve()]]}_{p.name}" if p.name in clash else p.name) for p in pages}
    assert len(set(flat.values())) == len(flat), "flat names not unique"
    main = {}
    for k, d in report_dirs.items():
        d = Path(d); idx = d / "index.html"; tgt = redirect_target(idx) if idx.exists() else None
        main[k] = (d / tgt).resolve() if tgt else sorted(d.glob("*.html"))[0].resolve()
        if idx.exists(): flat.setdefault(idx.resolve(), flat[main[k]])
    tabs = sorted({n for n in flat.values() if n.endswith(".html")})
    if tabs_expected is not None and set(tabs) != set(tabs_expected):
        raise ValueError(f"top-level .html (tabs) {tabs} != expected {tabs_expected}: rename chapters to .htm")
    assets, unresolved = {}, []
    def rewrite(page, text):
        k = book_of[page.resolve()]
        def sub(m):
            pre, q, url = m.groups()
            if _skip(url): return m.group(0)
            parts = urlsplit(url)
            if not parts.path: return m.group(0)
            tgt = (page.parent / unquote(parts.path)).resolve()
            if tgt.is_dir(): tgt = main.get(k, tgt)
            suf = (("?" + parts.query) if parts.query else "") + (("#" + parts.fragment) if parts.fragment else "")
            if tgt in flat: new = flat[tgt]
            elif tgt.is_file():
                owner = next((kk for kk, d in report_dirs.items() if Path(d).resolve() in tgt.parents), None)
                if owner is None: unresolved.append((page.name, url, "outside the report folders")); return m.group(0)
                new = f"{owner}/{tgt.relative_to(Path(report_dirs[owner]).resolve())}"; assets[tgt] = new
            else: unresolved.append((page.name, url, "target missing")); return m.group(0)
            return f"{pre}{q}{new}{suf}{q}"
        return ATTR.sub(sub, text)
    bak = web_dir.parent / f"html_bak_{stamp}"
    if web_dir.exists() and not bak.exists():
        shutil.move(str(web_dir), str(bak)); print("previous web folder kept as", bak)
    web_dir.mkdir(parents=True, exist_ok=True)
    for d in (web_dir.parent, web_dir): os.chmod(d, 0o2775)
    for p in pages: (web_dir / flat[p.resolve()]).write_text(rewrite(p, p.read_text(errors="replace")))
    for s, rel in assets.items():
        dst = web_dir / rel; dst.parent.mkdir(parents=True, exist_ok=True); shutil.copy2(s, dst)
    print(f"pages: {len(pages)}; linked files: {len(assets)}; tabs: {tabs}; unresolved links: {len(set(unresolved))}")
    return dict(flat=flat, assets=assets, tabs=tabs, unresolved=pd.DataFrame(unresolved, columns=["page", "link", "issue"]).drop_duplicates())

def verify(web_dir):
    web_dir = Path(web_dir); broken = []
    sub = [p for p in web_dir.rglob("*") if p.suffix in (".html", ".htm") and p.parent != web_dir]
    for p in web_dir.glob("*.htm*"):
        for m in ATTR.finditer(p.read_text(errors="replace")):
            u = m.group(3)
            if _skip(u): continue
            path = unquote(urlsplit(u).path)
            if path and not (web_dir / path).exists(): broken.append((p.name, u))
    print(f"html in sub-folders: {len(sub)} | top-level pages: {len(list(web_dir.glob('*.htm*')))} | broken links: {len(set(broken))}")
    return pd.DataFrame(broken, columns=["page", "link"]).drop_duplicates()

def find_presentations(project_folder):
    d = Path(project_folder) / "presentations"
    return sorted(p for p in d.glob("*") if p.suffix.lower() in (".pptx", ".ppt", ".pdf")) if d.exists() else []

def slides_from_presentation(src, slides_dir, dpi=110, prefix="slide_"):
    """.pptx/.ppt -> pdf (LibreOffice soffice, if installed) -> one JPG per slide, zero-padded (slide_01.jpg, ...),
    in slides_dir (= <web_data_dir>/<project_id>/slides, next to html/). Without soffice: export the presentation
    as PDF in PowerPoint and pass the PDF."""
    src, slides_dir = Path(src), Path(slides_dir); slides_dir.mkdir(parents=True, exist_ok=True)
    pdf = src
    if src.suffix.lower() in (".pptx", ".ppt"):
        soffice = shutil.which("soffice") or shutil.which("libreoffice")
        if not soffice:
            raise RuntimeError("LibreOffice (soffice) not found: export the presentation as PDF and pass the PDF")
        tmp = slides_dir.parent / "_slides_tmp"; tmp.mkdir(exist_ok=True)
        subprocess.run([soffice, "--headless", "--convert-to", "pdf", "--outdir", str(tmp), str(src)], check=True)
        pdf = tmp / (src.stem + ".pdf")
    for old in slides_dir.glob(f"{prefix}*.jpg"): old.unlink()
    if shutil.which("pdftoppm"):                       # poppler (Crick: ml poppler)
        subprocess.run(["pdftoppm", "-jpeg", "-r", str(dpi), str(pdf), str(slides_dir / "tmp")], check=True)
        imgs = sorted(slides_dir.glob("tmp-*.jpg"), key=lambda p: int(re.search(r"-(\d+)\.jpg$", p.name).group(1)))
    else:                                              # PyMuPDF
        import fitz
        doc = fitz.open(pdf); imgs = []
        for i, page in enumerate(doc, 1):
            f = slides_dir / f"tmp-{i}.jpg"; page.get_pixmap(dpi=dpi).save(f); imgs.append(f)
    w = max(2, len(str(len(imgs))))
    out = []
    for i, f in enumerate(imgs, 1):
        dst = slides_dir / f"{prefix}{i:0{w}d}.jpg"; f.rename(dst); out.append(dst)
    print(f"{len(out)} slides written to {slides_dir}")
    return out
