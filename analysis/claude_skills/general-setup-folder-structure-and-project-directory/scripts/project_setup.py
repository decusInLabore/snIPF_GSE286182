#!/usr/bin/env python3
"""project_setup.py - folder structure of an analysis project
(skill general-setup-folder-structure-and-project-directory). Standard library only.

  python project_setup.py check  <project_dir>                  # report; read-only
  python project_setup.py create <project_dir> [--dry-run] [--create-root]
  python project_setup.py add    <project_dir> presentations|GEO-upload|article-draft
  python project_setup.py root   [start_dir]                    # print the project root found above start_dir

Default folders: envs, workdir, html_local, data, scripts.
Optional folders (never created by `create`): presentations, GEO-upload, article-draft.
A marker file .project_structure.json in the project root records the set-up; the project root is the
nearest folder above the working directory that contains this marker.
Existing folders and files are never moved, renamed or deleted.
"""
import argparse, datetime, getpass, json, os, sys
from pathlib import Path

MARKER = ".project_structure.json"
DEFAULT = {
    "envs": "information about analysis environments (container definitions, lock files, per-user env files)",
    "workdir": "scratch directory for analyses (intermediate and large working files)",
    "html_local": "HTML reports plus every file they link to; copied to the web server as is",
    "data": "large data files, in sub-folders where appropriate",
    "scripts": "analysis code: one or more GitHub repositories as sub-folders; no large files",
}
OPTIONAL = {
    "presentations": "PowerPoint presentations (created when the first deck is made)",
    "GEO-upload": "GEO data transfers (created on request)",
    "article-draft": "article drafts (created on request)",
}
LARGE_MB = 50          # GitHub warns at 50 MB and rejects files > 100 MB

def find_root(start=None):
    p = Path(start or Path.cwd()).resolve()
    for q in [p, *p.parents]:
        if (q / MARKER).exists():
            return q
    return None

def large_files(scripts_dir, limit_mb=LARGE_MB):
    out = []
    for dirpath, dirnames, filenames in os.walk(scripts_dir):
        dirnames[:] = [d for d in dirnames if d != ".git"]
        for f in filenames:
            fp = Path(dirpath) / f
            try:
                s = fp.stat().st_size
            except OSError:
                continue
            if s > limit_mb * 1024**2:
                out.append((fp, s))
    return sorted(out, key=lambda x: -x[1])

def git_repos(scripts_dir):
    return sorted(p.parent.name for p in Path(scripts_dir).glob("*/.git"))

def check(root):
    root = Path(root).resolve()
    if not root.is_dir():
        print(f"MISSING  project folder {root}"); return 2
    print(f"project folder: {root}")
    print(f"marker {MARKER}: {'present' if (root / MARKER).exists() else 'absent (structure not set up by this skill yet)'}")
    missing = []
    for d, why in DEFAULT.items():
        ok = (root / d).is_dir(); missing += [] if ok else [d]
        print(f"  {'ok     ' if ok else 'MISSING'}  {d:14} {why}")
    for d, why in OPTIONAL.items():
        print(f"  {'ok     ' if (root / d).is_dir() else 'absent '}  {d:14} (optional) {why}")
    other = sorted(p.name for p in root.iterdir() if p.is_dir() and p.name not in DEFAULT and p.name not in OPTIONAL
                   and not p.name.startswith("."))
    if other:
        print(f"  other folders (left untouched): {', '.join(other)}")
    if (root / "scripts").is_dir():
        repos = git_repos(root / "scripts")
        print(f"  git repositories in scripts/: {', '.join(repos) if repos else 'none'}")
        big = large_files(root / "scripts")
        for fp, s in big[:20]:
            print(f"  LARGE    {fp.relative_to(root)}  {s / 1024**2:.1f} MB  (move to data/ or workdir/)")
        if not big:
            print(f"  scripts/: no files > {LARGE_MB} MB")
        missing += [f"large:{fp}" for fp, _ in big]
    return 1 if missing else 0

def write_marker(root, created):
    m = root / MARKER
    rec = json.loads(m.read_text()) if m.exists() else {"project_folder_name": root.name, "history": []}
    rec["default_folders"] = list(DEFAULT); rec["optional_folders"] = list(OPTIONAL)
    rec["history"].append({"date": datetime.datetime.now().isoformat(timespec="seconds"),
                           "user": getpass.getuser(), "created": created})
    m.write_text(json.dumps(rec, indent=2) + "\n")

def create(root, dry=False, create_root=False):
    root = Path(root).resolve()
    if not root.is_dir():
        if not create_root:
            print(f"project folder {root} does not exist - ask the user, then re-run with --create-root"); return 2
        print(f"{'would create' if dry else 'creating'} project folder {root}")
        if not dry: root.mkdir(parents=True)
    todo = [d for d in DEFAULT if not (root / d).is_dir()]
    for d in todo:
        print(f"{'would create' if dry else 'created'}: {root / d}")
        if not dry: (root / d).mkdir(mode=0o2775)
    if not todo: print("all default folders present")
    if not dry:
        write_marker(root, todo)
        print(f"marker written: {root / MARKER}")
    return 0

def add(root, name):
    root = Path(root).resolve()
    if name not in OPTIONAL:
        print(f"unknown optional folder {name}; choose from {', '.join(OPTIONAL)}"); return 2
    p = root / name
    if p.is_dir(): print(f"exists: {p}"); return 0
    p.mkdir(mode=0o2775); write_marker(root, [name]); print(f"created: {p}"); return 0

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("check"); c.add_argument("project_dir")
    k = sub.add_parser("create"); k.add_argument("project_dir"); k.add_argument("--dry-run", action="store_true")
    k.add_argument("--create-root", action="store_true")
    a = sub.add_parser("add"); a.add_argument("project_dir"); a.add_argument("name")
    r = sub.add_parser("root"); r.add_argument("start_dir", nargs="?")
    x = ap.parse_args()
    if x.cmd == "check": sys.exit(check(x.project_dir))
    if x.cmd == "create": sys.exit(create(x.project_dir, x.dry_run, x.create_root))
    if x.cmd == "add": sys.exit(add(x.project_dir, x.name))
    if x.cmd == "root":
        r = find_root(x.start_dir); print(r if r else "no project root (.project_structure.json) above this folder"); sys.exit(0 if r else 1)
