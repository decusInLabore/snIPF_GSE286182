# title: BioLOGIC website tab Bahler_Hypothesis_Scan (web copy and settings record)
# %% [markdown]
# # BioLOGIC website tab `Bahler_Hypothesis_Scan` - geosketch pilot, 50,000 nuclei
#
# Publishes the book **10_bahler_hypothesis_scan** ("Bähler hypothesis scan") as a new tab of the BioLOGIC project **`GSE286182`**
# (analyst approval 2026-12-22) and records the tab in the website settings row (`operational.settings` id 406, experiment 412).
# Same rules and checks as notebook `05_biologic_deploy_HAS1_PLIN2`, restricted to this one book (same steps as `06_biologic_deploy_discovery`):
#
# | step | action |
# |---|---|
# | 1 | external-resource check of the book pages (no `<script src>`, CDN, `site_libs/`) |
# | 2 | backup: the whole web folder `html/` is **copied** to `html_bak_<stamp>` (the other tabs stay in place) |
# | 3 | flat copy: the main page `Bahler_Hypothesis_Scan.html` stays the tab file; chapters stay `.htm`; names that clash with another book's page get the prefix `BHS_`; figures / tables / downloads go to `html/10_bahler_hypothesis_scan/`; links rewritten; folders 2775, files 664 |
# | 4 | verify: 0 html in sub-folders, 0 broken relative links in the whole web folder |
# | 5 | settings 406: back up the row, **merge** the tab into the existing `website_tabs` key in ONE transaction (string-level insertion; all other keys byte-identical), read back; append ids / backup / undo SQL to `operational_db_changes.md` |
#
# This deploy is **additive**: no other tab is re-published; the earlier tab `Bahler_Gene_Scan` (book 07) stays as the baseline. In particular `DGE_Analysis` keeps the **raw-count** version of book 03
# (analyst decision 2026-12-21: the decontX version of book 03 is for reference only and is not published).
#
# Run after the book is rendered and `check_report.py` PASSED:
# `sbatch --export=ALL,BOOK=04_biologic,NOTEBOOKS=07_biologic_deploy_bahler_hypothesis --cpus-per-task=2 --mem=16G --time=02:00:00 slurm/run_notebooks.sh`

# %%
import shutil, json, datetime
from urllib.parse import urlsplit, unquote
design, samples = load_ipf_design()
BIO = design["biologic"]; W = BIO["website"]; PROJECT_ID = BIO["project_id"]
BOOK, TAB, PFX = "10_bahler_hypothesis_scan", "Bahler_Hypothesis_Scan", "BHS"
MAIN = "Bahler_Hypothesis_Scan.html"
SETTINGS_ID, EXPERIMENT_ID = 406, 412
STAMP = datetime.datetime.now().strftime("%Y%m%d_%H%M")
WEB_PROJECT = Path(BIO["web_data_dir"]) / PROJECT_ID; WEB = WEB_PROJECT / "html"; WEB_BAK = WEB_PROJECT / f"html_bak_{STAMP}"
WEB_URL = f"{BIO['site_url']}/mdata/{PROJECT_ID}/html/"
SRC = HTML / "analysis" / BOOK
OTHER = {b: HTML / "analysis" / b for b in list(W["report_books"]) + ["06_has1_plin2_fibroblasts", "08_discovery"] if b != BOOK}
CHECK = V2WORK / "biologic" / "web_check_bahler_hypothesis"; CHECK.mkdir(parents=True, exist_ok=True)
BAK = V2WORK / "biologic" / f"backup_{STAMP}"; BAK.mkdir(parents=True, exist_ok=True)
assert WEB.exists() and (SRC / MAIN).exists(), "web folder or rendered book missing"
print(f"book {SRC} ({len(list(SRC.glob('*.htm*')))} pages) -> {WEB} as tab {TAB}; backup {WEB_BAK.name}")

# %% [markdown]
# ## 1 · External-resource check of the pages to publish

# %%
ATTR = re.compile(r"""(\b(?:href|src)\s*=\s*)(["'])(.*?)\2""", re.I | re.S)
def is_external(u): return bool(re.match(r"^(https?:)?//", u, re.I))
def is_js_expr(u):
    """src/href written by embedded JavaScript (e.g. src="${e}", '+Jt.escape(this.src)+'): not a link to a file."""
    return bool(re.search(r"\$\{|'\s*\+|\+\s*'|\\n", u))
def redirect_target(p):
    m = re.search(r"http-equiv=[\"']refresh[\"'][^>]*URL='?([^'\">]+)", p.read_text(errors="replace"), re.I)
    return m.group(1) if m else None
def check_file(p):
    t = p.read_text(errors="replace")
    loads = (re.findall(r"<(?:script|img|source|embed)[^>]*\bsrc\s*=\s*[\"']([^\"']+)[\"']", t, re.I)
             + re.findall(r"<link[^>]*\bhref\s*=\s*[\"']([^\"']+)[\"']", t, re.I)
             + re.findall(r"url\(\s*[\"']?((?!data:)[^\"')]+)", t) + re.findall(r"@import\s+[\"']([^\"']+)", t))
    bad = sorted(set(u for u in loads if not u.startswith("data:") and (is_external(u) or re.search(r"(?:_files|site_libs)/", u) or u.endswith(".js"))))
    return dict(file=p.name, size_MB=round(p.stat().st_size / 1e6, 2), status="OK" if not bad else "FAIL", details="; ".join(bad)[:400])
pages = [p for p in sorted(SRC.glob("*.htm*")) if not redirect_target(p) and not p.name.startswith("_")]
chk = pd.DataFrame([check_file(p) for p in pages]); chk.to_csv(CHECK / "js_check.csv", index=False)
print(f"{len(pages)} pages; status:", chk.status.value_counts().to_dict())
assert (chk.status == "OK").all(), chk[chk.status != "OK"].to_string()

# %% [markdown]
# ## 2 · Flat names and link rewriting
# Clash set = page names of the other published books (`html_local`) and top-level files already in `html/` that this deploy did not write before
# (manifest `html/10_bahler_hypothesis_scan/deploy_manifest.csv`).

# %%
MANIFEST = WEB / BOOK / "deploy_manifest.csv"
mine_before = set(pd.read_csv(MANIFEST).published) if MANIFEST.exists() else set()
taken = {p.name for d in OTHER.values() if d.exists() for p in d.glob("*.htm*")} | ({p.name for p in WEB.glob("*.htm*")} - mine_before)
flat = {}
for p in pages:
    flat[p.resolve()] = f"{TAB}.html" if p.name == MAIN else (f"{PFX}_{p.name}" if p.name in taken else p.name)
idx = SRC / "index.html"
if idx.exists(): flat.setdefault(idx.resolve(), f"{TAB}.html")
assert len(set(flat.values())) == len(flat) - (1 if idx.exists() else 0), "name clash inside the book"
assert not (set(v for k, v in flat.items() if k != idx.resolve()) & taken), "flat name still clashes"
assert [v for v in flat.values() if v.endswith(".html")] and all(v == f"{TAB}.html" for v in flat.values() if v.endswith(".html")), "only the main page may be .html (one tab)"
assets, unresolved = {}, []
def rewrite(page, text):
    base = page.parent
    def sub(m):
        pre, q, url = m.group(1), m.group(2), m.group(3)
        if not url or url.startswith(("#", "data:", "mailto:", "javascript:")) or is_external(url) or is_js_expr(url) or re.match(r"^[a-z]+:", url, re.I):
            return m.group(0)
        parts = urlsplit(url)
        if not parts.path: return m.group(0)
        tgt = (base / unquote(parts.path)).resolve()
        if tgt.is_dir(): tgt = (SRC / MAIN).resolve()
        suffix = (("?" + parts.query) if parts.query else "") + (("#" + parts.fragment) if parts.fragment else "")
        if tgt in flat: new = flat[tgt]
        elif tgt.is_file() and SRC.resolve() in tgt.parents:
            new = f"{BOOK}/{tgt.relative_to(SRC.resolve())}"; assets[tgt] = new
        else:
            unresolved.append((page.name, url)); return m.group(0)
        return f"{pre}{q}{new}{suffix}{q}"
    return ATTR.sub(sub, text)
print(pd.Series({p.name: flat[p.resolve()] for p in pages}).to_string())

# %% [markdown]
# ## 3 · Backup of the web folder and flat copy

# %%
today = [d for d in sorted(WEB_PROJECT.glob(f"html_bak_{datetime.date.today():%Y%m%d}_*")) if d.is_dir()]
if today:
    WEB_BAK = today[0]; print("backup of today reused (the web folder was already copied before the first attempt):", WEB_BAK.name)
else:
    shutil.copytree(WEB, WEB_BAK, symlinks=True); os.chmod(WEB_BAK, 0o2775)
n_bak = sum(1 for _ in WEB_BAK.rglob("*") if _.is_file()); n_web = sum(1 for _ in WEB.rglob("*") if _.is_file())
assert n_bak >= n_web - (len(list(SRC.glob("*.htm*"))) + sum(1 for _ in SRC.rglob("*") if _.is_file())), (n_bak, n_web)
print(f"backup {WEB_BAK} ({n_bak} files, {sum(f.stat().st_size for f in WEB_BAK.rglob('*') if f.is_file()) / 1e6:.0f} MB)")
for p in pages:
    (WEB / flat[p.resolve()]).write_text(rewrite(p, p.read_text(errors="replace")))
for src_, rel in assets.items():
    dst = WEB / rel; dst.parent.mkdir(parents=True, exist_ok=True); shutil.copy2(src_, dst)
stale = sorted(mine_before - set(flat.values()))
for n in stale:                                                       # pages of an earlier deploy of THIS book that no longer exist
    (WEB / n).unlink(missing_ok=True)
pd.DataFrame({"source": [p.name for p in pages], "published": [flat[p.resolve()] for p in pages]}).to_csv(MANIFEST, index=False)
for d in [WEB_PROJECT, WEB, WEB / BOOK] + [q for q in (WEB / BOOK).rglob("*") if q.is_dir()]: os.chmod(d, 0o2775)
for q in [WEB / flat[p.resolve()] for p in pages] + [q for q in (WEB / BOOK).rglob("*") if q.is_file()]: os.chmod(q, 0o664)
print(f"pages written: {len(pages)}; linked files copied: {len(assets)} ({sum(s.stat().st_size for s in assets) / 1e6:.0f} MB); stale pages of earlier deploy removed: {stale}")
print("links unresolved:", len(set(unresolved)), sorted(set(unresolved))[:5])
assert not unresolved

# %% [markdown]
# ## 4 · Verify the whole web folder

# %%
sub_html = [p for p in WEB.rglob("*") if p.suffix in (".html", ".htm") and p.parent != WEB]
broken = []
for p in WEB.glob("*.htm*"):
    for m in ATTR.finditer(p.read_text(errors="replace")):
        url = m.group(3)
        if not url or url.startswith(("#", "data:", "mailto:", "javascript:")) or is_external(url) or is_js_expr(url) or re.match(r"^[a-z]+:", url, re.I): continue
        path = unquote(urlsplit(url).path)
        if path and not (WEB / path).exists(): broken.append((p.name, url))
pd.DataFrame(broken, columns=["page", "link"]).drop_duplicates().to_csv(CHECK / "web_broken_links.csv", index=False)
modes = {oct(d.stat().st_mode & 0o7777) for d in [WEB_PROJECT, WEB, WEB / BOOK] + [q for q in (WEB / BOOK).rglob("*") if q.is_dir()]}
print("html in sub-folders:", len(sub_html), "| top-level pages:", len(list(WEB.glob("*.htm*"))), "| broken relative links:", len(set(broken)), "| folder modes:", modes)
print("tabs:", sorted(p.stem for p in WEB.glob("*.html")))
print("new tab URL:", WEB_URL + f"{TAB}.html")
assert len(sub_html) == 0 and len(set(broken)) == 0 and modes == {"0o2775"}, (len(sub_html), sorted(set(broken))[:5], modes)
assert (WEB / f"{TAB}.html").exists()
WEB_RESULT = dict(stamp=STAMP, backup=str(WEB_BAK), pages=len(pages), assets=len(assets), sub_html=len(sub_html), broken=len(set(broken)),
                  tabs=sorted(p.stem for p in WEB.glob("*.html")))
(CHECK / "deploy_result.json").write_text(json.dumps(WEB_RESULT, indent=1))

# %% [markdown]
# ## 5 · Settings row 406: record the new tab (merge into `website_tabs`, one transaction, read back)
#
# The key `website_tabs` already exists (added by the `HAS1_PLIN2_Fibroblasts` deploy; also holds `Discovery_Report`), so the new entry is inserted at string level directly
# after `"website_tabs":{`; every other byte of `experiment_settings` stays unchanged. The read-back asserts that all other keys and the existing
# tab entry are identical. Idempotent: if the entry already holds the same value, nothing is written. Credentials are read inside R only.

# %%
TAB_ENTRY = json.dumps({TAB: {"file": f"{TAB}.html", "book": BOOK, "book_main_page": MAIN, "added": datetime.date.today().isoformat(),
                              "note": "Bähler hypothesis scan (bahler-* skill modules, after van der Schaar 2026); BioLOGIC builds tabs from the top-level .html files of mdata/GSE286182/html"}},
                       separators=(",", ":"))
DB_HOST, DB_PORT, DB_USER, PW_FILE = BIO["db_host"], int(BIO["db_port"]), BIO["db_user"], BIO["db_password_file"]
BAK_S = str(BAK); SID, EID = SETTINGS_ID, EXPERIMENT_ID; TAB_NAME = TAB

# %%
%%R -i PROJECT_ID,TAB_ENTRY,TAB_NAME,DB_HOST,DB_PORT,DB_USER,PW_FILE,BAK_S,SID,EID
suppressMessages({library(DBI); library(RMySQL); library(jsonlite)})
pw <- as.vector(read.delim(PW_FILE, header = FALSE, sep = "\t", stringsAsFactors = FALSE)[1, 1])
con <- dbConnect(RMySQL::MySQL(), user = DB_USER, password = pw, host = DB_HOST, port = as.integer(DB_PORT), dbname = "operational"); rm(pw)
dbExecute(con, "SET NAMES utf8")
q <- function(x) as.character(dbQuoteString(con, x))
## preconditions
ex <- dbGetQuery(con, sprintf("SELECT id, experiment_code FROM experiments WHERE id = %d", as.integer(EID))); stopifnot(nrow(ex) == 1, ex$experiment_code == PROJECT_ID)
row0 <- dbGetQuery(con, sprintf("SELECT * FROM settings WHERE id = %d", as.integer(SID))); stopifnot(nrow(row0) == 1, row0$experiment_code == PROJECT_ID)
n_code <- dbGetQuery(con, sprintf("SELECT COUNT(*) n FROM settings WHERE experiment_code = %s", q(PROJECT_ID)))$n; stopifnot(n_code == 1)
old <- row0$experiment_settings; j0 <- fromJSON(old, simplifyVector = FALSE)
entry <- fromJSON(TAB_ENTRY, simplifyVector = FALSE)
## backup (before any write)
BAK_FILE <- file.path(BAK_S, "settings_406_before_Bahler_Hypothesis_Scan_tab.json")
writeLines(toJSON(list(date = format(Sys.time()), table = "settings", id = as.integer(SID), experiment_code = row0$experiment_code,
                       created_at = as.character(row0$created_at), updated_at = as.character(row0$updated_at), experiment_settings = old),
                  auto_unbox = TRUE, pretty = TRUE), BAK_FILE)
cat("backup written:", BAK_FILE, "| settings length", nchar(old), "| website_tabs present:", !is.null(j0$website_tabs), "\n")
have <- j0$website_tabs[[TAB_NAME]]
same_key <- !is.null(have) && identical(have[c("file", "book", "book_main_page")], entry[[1]][c("file", "book", "book_main_page")])
CHANGED <- FALSE
if (same_key) {
  cat("website_tabs already records", TAB_NAME, "- no write\n")
} else {
  stopifnot(!is.null(j0$website_tabs), is.null(have))      # merge into the existing key; an existing entry is never overwritten here
  anchor <- '"website_tabs":{'
  stopifnot(length(gregexpr(anchor, old, fixed = TRUE)[[1]]) == 1, gregexpr(anchor, old, fixed = TRUE)[[1]][1] > 0)
  inner <- sub('^\\{', '', sub('\\}$', '', TAB_ENTRY))     # "Bahler_Hypothesis_Scan":{...}
  new <- sub(anchor, paste0(anchor, inner, ","), old, fixed = TRUE)
  stopifnot(nchar(new) == nchar(old) + nchar(inner) + 1)
  j_new <- fromJSON(new, simplifyVector = FALSE)           # parses, and nothing but website_tabs changed
  stopifnot(identical(j_new[setdiff(names(j_new), "website_tabs")], j0[setdiff(names(j0), "website_tabs")]),
            identical(j_new$website_tabs[names(j0$website_tabs)], j0$website_tabs))
  dbBegin(con)
  res <- tryCatch({
    n <- dbExecute(con, sprintf("UPDATE settings SET experiment_settings = %s, updated_at = NOW() WHERE id = %d AND experiment_code = %s", q(new), as.integer(SID), q(PROJECT_ID)))
    stopifnot(n == 1); dbCommit(con); TRUE
  }, error = function(e) { dbRollback(con); message("rolled back: ", conditionMessage(e)); FALSE })
  stopifnot(res); CHANGED <- TRUE
}
## read back
rb <- dbGetQuery(con, sprintf("SELECT id, experiment_code, LENGTH(experiment_settings) n, updated_at FROM settings WHERE id = %d", as.integer(SID))); print(rb)
j1 <- fromJSON(dbGetQuery(con, sprintf("SELECT experiment_settings FROM settings WHERE id = %d", as.integer(SID)))$experiment_settings, simplifyVector = FALSE)
stopifnot(identical(j1[setdiff(names(j1), "website_tabs")], j0[setdiff(names(j0), "website_tabs")]),
          identical(j1$website_tabs[names(j0$website_tabs)], j0$website_tabs),
          !is.null(j1$website_tabs[[TAB_NAME]]))
cat("read back: all other keys identical; website_tabs =", paste(names(j1$website_tabs), collapse = ", "), "\n")
n_other <- dbGetQuery(con, sprintf("SELECT COUNT(*) n FROM settings WHERE experiment_code = %s", q(PROJECT_ID)))$n; stopifnot(n_other == 1)
dbDisconnect(con)
UPDATED_AT <- as.character(rb$updated_at)

# %% [markdown]
# ## 6 · Change record (`operational_db_changes.md`, appended)

# %%
import rpy2.robjects as ro
changed = bool(ro.r("CHANGED")[0]); upd = str(ro.r("UPDATED_AT")[0])
md = f"""

## {datetime.datetime.now().isoformat(timespec='seconds')} - website tab `{TAB}` (book `{BOOK}`, geosketch pilot)

Notebook `04_biologic/07_biologic_deploy_bahler_hypothesis.ipynb` (analyst approval 2026-12-22: publish the Bähler hypothesis scan).

| item | value |
|---|---|
| web folder | `{WEB}`: main page `{TAB}.html` (source `{MAIN}`), {len(pages)} pages, {len(assets)} linked files in `html/{BOOK}/`; 0 html in sub-folders, 0 broken links; folders 2775 |
| web backup | `{WEB_BAK}` (copy of `html/` before this deploy) |
| `settings` | id {SID} (experiment {EID}, code `{PROJECT_ID}`): entry `{TAB}` {'merged into' if changed else 'already present in'} `website_tabs`; `updated_at` {upd}; all other keys and the existing tab entry byte-identical (string-level insertion, read back) |
| settings backup | `workdir/analysis/biologic/backup_{STAMP}/settings_406_before_Bahler_Hypothesis_Scan_tab.json` (full row before the write) |
| not changed | the other website tabs (`DGE_Analysis` keeps the raw-count book 03, `Bahler_Gene_Scan` keeps book 07), experiments 412, reports 521, permissions 7574, all other tables |

Undo:
1. Settings (restore the backed-up JSON; run in R / MySQL as the admin account):
   ```sql
   UPDATE settings SET experiment_settings = '<experiment_settings from settings_406_before_Bahler_Hypothesis_Scan_tab.json>' WHERE id = {SID} AND experiment_code = '{PROJECT_ID}';
   ```
   (equivalently: remove the `"{TAB}":{{...}},` entry from the `website_tabs` object).
2. Web: delete `html/{TAB}.html`, the pages listed in `html/{BOOK}/deploy_manifest.csv` and the folder `html/{BOOK}/`, or restore `{WEB_BAK.name}`.
"""
if changed or "website tab `" + TAB + "`" not in (Path.cwd() / "operational_db_changes.md").read_text():
    with open(Path.cwd() / "operational_db_changes.md", "a") as fh: fh.write(md)
    print(md)
else:
    print("operational_db_changes.md already records this tab; nothing appended")
