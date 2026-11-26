# title: BioLOGIC website files (flattened copy of the reports)
# %% [markdown]
# # BioLOGIC website files (flattened copy of the reports) - geosketch, 50,000 nuclei
#
# Copies the rendered reports to the BioLOGIC web-server folder of the **new** project **`GSE286182`**
# (`bioLOGIC_external/data/GSE286182/html/`, served as `https://biologic.crick.ac.uk/mdata/GSE286182/html/...`). Nothing existed
# under this id (an existing folder would be kept once as `html_bak_<stamp>`). Template: project 690, module 11, notebook 05;
# skill `sc-create-biologic-website`. Geosketch pilot (50,000 of 488,392 nuclei), pilot choices pending analyst confirmation.
#
# Rules of the BioLOGIC server (code: github.com/FrancisCrickInstitute/biologic, `src/core/Classes/Router.php`):
#
# * every **top-level `.html`** file of `mdata/<project_id>/html/` becomes a **navigation tab** (tab name = file name);
#   chapters are `.htm` and get no tab. Tabs here: `Main_Analysis`, `Fibrosis_Progression`, `DGE_Analysis`, `METAFlux_Analysis`, `Bahler_Gene_Scan`, `FeatureView`
#   (the main page of the fibrosis book, `Main_Progression.html`, is published as `Fibrosis_Progression.html`).
# * all `.html` / `.htm` files are written to the **top level** of `html/`; a file name used in more than one book gets a
#   short book prefix; figures, tables and other linked files stay in a per-book asset folder (`html/<book>/...`).
# * pages may only use JavaScript embedded in the page (no external scripts, CDN styles, `*_files/`, `site_libs/`).
# * a slideshow appears when `mdata/<project_id>/slides/` holds images (`slide_01.jpg`, ... next to `html/`); this project
#   has no `presentations/` folder, so no slides are published.
#
# Run after the books are rendered and notebook 01 has written `html_local/FeatureView.html`:
# `sbatch --export=ALL,BOOK=04_biologic,NOTEBOOKS=03_biologic_web_deploy --cpus-per-task=2 --mem=16G --time=02:00:00 slurm/run_notebooks.sh`

# %%
import shutil, html as _html
from urllib.parse import urlsplit, unquote
design, samples = load_ipf_design()
BIO = design["biologic"]; W = BIO["website"]; PROJECT_ID = BIO["project_id"]; STAMP = str(BIO.get("web_backup_stamp", BIO["backup_stamp"]))
WEB_PROJECT = Path(BIO["web_data_dir"]) / PROJECT_ID
WEB = WEB_PROJECT / "html"; WEB_BAK = WEB_PROJECT / f"html_bak_{STAMP}"
WEB_URL = f"{BIO['site_url']}/mdata/{PROJECT_ID}/html/"
BOOKS = {b: HTML / "analysis" / b for b in W["report_books"]}       # book key -> rendered book folder
TABS = dict(W["report_books"])                                          # book -> tab (top-level .html) name
EXTRA = [HTML / "analysis" / "04_biologic" / W["featureview_html"]]     # single top-level pages
PREFIX = {"01_main_analysis": "MAIN", "02_fibrosis_progression": "FIB", "03_dge_analysis": "DGE", "05_metaflux_analysis": "MF", "07_bahler_gene_scan": "BGS"}   # used only for clashing file names
CHECK = V2WORK / "biologic" / "web_check"; CHECK.mkdir(parents=True, exist_ok=True)
for b, p in BOOKS.items(): print(b, p.exists(), len(list(p.glob("*.htm*"))), "pages")
print([str(p.relative_to(HTML)) for p in EXTRA if p.exists()])

# %% [markdown]
# ## 1 · JavaScript / external-resource check of the pages to publish

# %%
ATTR = re.compile(r"""(\b(?:href|src)\s*=\s*)(["'])(.*?)\2""", re.I | re.S)
def is_external(u): return bool(re.match(r"^(https?:)?//", u, re.I))
def redirect_target(p):
    m = re.search(r"http-equiv=[\"']refresh[\"'][^>]*URL='?([^'\">]+)", p.read_text(errors="replace"), re.I)
    return m.group(1) if m else None
def check_file(p):
    t = p.read_text(errors="replace")
    loads = (re.findall(r"<(?:script|img|source|embed)[^>]*\bsrc\s*=\s*[\"']([^\"']+)[\"']", t, re.I)
             + re.findall(r"<link[^>]*\bhref\s*=\s*[\"']([^\"']+)[\"']", t, re.I)
             + re.findall(r"url\(\s*[\"']?((?!data:)[^\"')]+)", t) + re.findall(r"@import\s+[\"']([^\"']+)", t))
    loads = [u for u in loads if not u.startswith("data:")]
    bad = sorted(set(u for u in loads if is_external(u) or re.search(r"(?:_files|site_libs)/", u) or u.endswith(".js")))
    return dict(file=str(p.relative_to(HTML)), size_MB=round(p.stat().st_size / 1e6, 2),
                iframes=";".join(re.findall(r"<iframe[^>]*src\s*=\s*[\"']([^\"']+)", t, re.I)),
                status="OK" if not bad else "FAIL", details="; ".join(bad)[:400])
pages, stubs, book_of = [], [], {}
for b, d in BOOKS.items():
    for p in sorted(d.glob("*.htm*")):
        (stubs if redirect_target(p) else pages).append(p); book_of[p.resolve()] = b
for p in EXTRA:
    if p.exists(): pages.append(p); book_of[p.resolve()] = None
chk = pd.DataFrame([check_file(p) for p in pages]); chk.to_csv(CHECK / "js_check.csv", index=False)
assert not (WEB_PROJECT / "slides").exists() and not W["slides"], "no slides expected"
print(f"{len(pages)} pages, {len(stubs)} redirect stubs; status:", chk.status.value_counts().to_dict())
print(chk[chk.status != "OK"].to_string(index=False) if (chk.status != "OK").any() else "all pages OK")

# %% [markdown]
# ## 2 · Flat names and link rewriting

# %%
names = pd.Series([p.name for p in pages]); clash = set(names[names.duplicated(keep=False)])
flat = {}
for p in pages:
    b = book_of[p.resolve()]
    flat[p.resolve()] = f"{PREFIX[b]}_{p.name}" if (b and p.name in clash) else p.name
main_page = {}
for b, d in BOOKS.items():
    idx = d / "index.html"; tgt = redirect_target(idx) if idx.exists() else None
    main_page[b] = (d / tgt).resolve() if tgt else sorted(d.glob("*.html"))[0].resolve()
    flat[main_page[b]] = TABS[b] + ".html"                      # tab name = published file name (e.g. Main_Progression -> Fibrosis_Progression)
    if idx.exists(): flat.setdefault(idx.resolve(), flat[main_page[b]])
assert len(set(v for k, v in flat.items() if k.name != "index.html")) == len([k for k in flat if k.name != "index.html"]), "name clash"
assert not any(n.startswith("_") for n in flat.values()), "helper page at top level"

top_html = sorted(n for n in flat.values() if n.endswith(".html"))
print("top-level .html (= website tabs):", top_html)
assert set(top_html) == {t + ".html" for t in TABS.values()} | {W["featureview_html"]}, top_html

assets, unresolved = {}, []
def rewrite(page, text):
    base = page.parent; b = book_of[page.resolve()]
    def sub(m):
        pre, q, url = m.group(1), m.group(2), m.group(3)
        if not url or url.startswith(("#", "data:", "mailto:", "javascript:")) or is_external(url) or re.match(r"^[a-z]+:", url, re.I):
            return m.group(0)
        parts = urlsplit(url)
        if not parts.path: return m.group(0)
        tgt = (base / unquote(parts.path)).resolve()
        if tgt.is_dir():
            tgt = main_page.get(b) or tgt
        suffix = (("?" + parts.query) if parts.query else "") + (("#" + parts.fragment) if parts.fragment else "")
        if tgt in flat:
            new = flat[tgt]
        elif tgt.is_file():
            owner = next((k for k, d in BOOKS.items() if d.resolve() in tgt.parents), None)
            if owner is None: unresolved.append((page.name, url, "outside the books")); return m.group(0)
            new = f"{owner}/{tgt.relative_to(BOOKS[owner].resolve())}"; assets[tgt] = new
        else:
            unresolved.append((page.name, url, "target missing")); return m.group(0)
        return f"{pre}{q}{new}{suffix}{q}"
    return ATTR.sub(sub, text)

# %% [markdown]
# ## 3 · Replace the old web folder and copy

# %%
if WEB.exists() and not WEB_BAK.exists():
    shutil.move(str(WEB), str(WEB_BAK)); print("old web folder moved to", WEB_BAK)
WEB.mkdir(parents=True, exist_ok=True)
for d in (WEB_PROJECT.parent / PROJECT_ID, WEB): os.chmod(d, 0o2775)
for p in pages:
    (WEB / flat[p.resolve()]).write_text(rewrite(p, p.read_text(errors="replace")))
for src, rel in assets.items():
    dst = WEB / rel; dst.parent.mkdir(parents=True, exist_ok=True); shutil.copy2(src, dst)
for d in [WEB_PROJECT, WEB] + [q for q in WEB.rglob("*") if q.is_dir()]: os.chmod(d, 0o2775)   # folders readable by the web server user
for q in WEB.rglob("*"):
    if q.is_file(): os.chmod(q, 0o664)
print(f"pages written: {len(pages)}; linked files copied: {len(assets)} ({sum(s.stat().st_size for s in assets) / 1e6:.0f} MB)")
pd.DataFrame(unresolved, columns=["page", "link", "issue"]).drop_duplicates().to_csv(CHECK / "links_unresolved.csv", index=False)
print("links unresolved already in html_local:", len(set(unresolved)))
stale = sorted(set(p.name for p in WEB.glob("*.htm*")) - set(flat.values()))
print("files in html/ not from this deploy (earlier runs):", stale)

# %% [markdown]
# ## 4 · Verify the web copy

# %%
sub_html = [p for p in WEB.rglob("*") if p.suffix in (".html", ".htm") and p.parent != WEB]
broken = []
for p in WEB.glob("*.htm*"):
    for m in ATTR.finditer(p.read_text(errors="replace")):
        url = m.group(3)
        if not url or url.startswith(("#", "data:", "mailto:", "javascript:")) or is_external(url) or re.match(r"^[a-z]+:", url, re.I): continue
        path = unquote(urlsplit(url).path)
        if path and not (WEB / path).exists(): broken.append((p.name, url))
pd.DataFrame(broken, columns=["page", "link"]).drop_duplicates().to_csv(CHECK / "web_broken_links.csv", index=False)
print("html in sub-folders:", len(sub_html), "| top-level pages:", len(list(WEB.glob("*.htm*"))), "| broken relative links:", len(set(broken)))
print("tabs:", sorted(p.stem for p in WEB.glob("*.html")))
for t in sorted(p.name for p in WEB.glob("*.html")): print(WEB_URL + t)
slides = WEB_PROJECT / "slides"
print("slides folder:", slides.exists(), "(design biologic.website.slides =", W["slides"], ")")
assert len(sub_html) == 0 and len(set(broken)) == 0, (len(sub_html), sorted(set(broken))[:5])
print("top-level files:"); [print("  ", p.name, round(p.stat().st_size / 1e6, 2), "MB") for p in sorted(WEB.glob("*.htm*"))]
print("mode of web folders:", oct(WEB.stat().st_mode & 0o7777), oct(WEB_PROJECT.stat().st_mode & 0o7777))
