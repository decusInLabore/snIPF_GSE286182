#!/usr/bin/env python3
"""rename_skill_modules.py - rename the project-578 skill modules (2026-11-21): snipf632-* -> general-*, other non-sc-
modules get the general- prefix. Moves analysis/claude_skills/<old> -> <new> (git mv) and replaces every reference in
tracked text files of the repository, in executed notebooks (in place, so outputs are kept) and in <project>/envs/*.md.
Usage: python tools/rename_skill_modules.py [--dry-run]"""
import json, re, subprocess, sys
from pathlib import Path
RENAME = {"snipf632-project-conventions": "snipf632-project-conventions",
          "snipf632-html-report-style": "general-html-report-style",
          "reproducible-analysis-environment": "general-reproducible-analysis-environment",
          "hpc-connection-skill": "general-hpc-connection-skill",
          "setup-folder-structure-and-project-directory": "general-setup-folder-structure-and-project-directory",
          "figure-and-sample-styles-skill": "general-figure-and-sample-styles-skill",
          "nf-metro-dokumentation-skill": "general-nf-metro-dokumentation-skill"}
PAT = re.compile(r"(?<![\w-])(" + "|".join(map(re.escape, RENAME)) + r")(?![\w-])")
V2 = Path(__file__).resolve().parent.parent; REPO = V2.parent; PROJECT = REPO.parents[1]
DRY = "--dry-run" in sys.argv
git = lambda *a: subprocess.run(["git", "-C", str(REPO), *a], capture_output=True, text=True, check=True).stdout
# 1. folders
for old, new in RENAME.items():
    src, dst = V2 / "claude_skills" / old, V2 / "claude_skills" / new
    if src.exists() and not dst.exists():
        print("git mv", src.relative_to(REPO), "->", dst.name)
        if not DRY: git("mv", str(src.relative_to(REPO)), str(dst.relative_to(REPO)))
# 2. references in tracked text files (+ envs docs outside the repo)
files = [REPO / f for f in git("ls-files").splitlines()] + sorted((PROJECT / "envs").glob("*.md"))
n_files = n_refs = 0
for f in files:
    if not f.is_file() or f.suffix.lower() in {".png", ".jpg", ".ico", ".pdf", ".h5ad", ".rds", ".gz", ".xlsx"}: continue
    try: s = f.read_text()
    except (UnicodeDecodeError, OSError): continue
    k = len(PAT.findall(s))
    if not k: continue
    n_files += 1; n_refs += k; print(f"{k:4d}  {f.relative_to(PROJECT)}")
    if DRY: continue
    if f.suffix == ".ipynb":     # replace inside cell sources and outputs, keep JSON structure (executed outputs kept)
        nb = json.loads(s)
        def walk(x):
            if isinstance(x, str): return PAT.sub(lambda m: RENAME[m.group(1)], x)
            if isinstance(x, list): return [walk(i) for i in x]
            if isinstance(x, dict): return {k_: walk(v) for k_, v in x.items()}
            return x
        f.write_text(json.dumps(walk(nb), indent=1, ensure_ascii=False) + "\n")
    else:
        f.write_text(PAT.sub(lambda m: RENAME[m.group(1)], s))
print(f"{'would update' if DRY else 'updated'} {n_refs} references in {n_files} files")
