#!/usr/bin/env python3
"""clawbio_skill_check.py <skill_dir> [--base HEAD]
Checks a reformatted SKILL.md against the ClawBio format (clawbio_skill_format.md):
front matter, required sections in order, author/organisation, no emoji, and CONTENT PRESERVATION against the
version in git (--base, default HEAD): every non-empty line of the old body must still be present."""
import re, subprocess, sys, unicodedata
from pathlib import Path
import yaml

ORDER = ["Trigger", "Why This Exists", "Core Capabilities", "Scope", "Input Formats", "Workflow", "CLI Reference",
         "Demo", "Algorithm / Methodology", "Example Queries", "Example Output", "Output Structure", "Dependencies",
         "Gotchas", "Safety", "Agent Boundary", "Integration with Bio Orchestrator", "Maintenance", "Citations"]
EMOJI = re.compile("[\U0001F300-\U0001FAFF\U00002600-\U000027BF\U0001F000-\U0001F2FF\U0001F900-\U0001F9FF\u2B50\u2B55\uFE0F]")

def split(text):
    if not text.startswith("---"): return None, text
    fm, body = text[3:].split("\n---\n", 1)
    return fm, body

def norm(line):
    s = line.strip()
    s = re.sub(r"^#+\s*", "", s)                       # heading level may change
    s = re.sub(r"\s+", " ", s)
    return s

def main():
    d = Path(sys.argv[1]).resolve(); base = sys.argv[sys.argv.index("--base") + 1] if "--base" in sys.argv else "HEAD"
    p = d / "SKILL.md"; new = p.read_text(); errs = []
    fm, body = split(new)
    try:
        m = yaml.safe_load(fm)
    except Exception as e:
        print(f"FAIL {d.name}: front matter not valid YAML: {e}"); sys.exit(1)
    repo = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=d, capture_output=True, text=True).stdout.strip()
    rel = p.resolve().relative_to(Path(repo).resolve())
    old = subprocess.run(["git", "show", f"{base}:{rel}"], cwd=repo, capture_output=True, text=True).stdout
    ofm, obody = split(old); om = yaml.safe_load(ofm) if ofm else {}
    if m.get("name") != om.get("name"): errs.append(f"name changed: {om.get('name')} -> {m.get('name')}")
    if m.get("name") != d.name: errs.append("name differs from folder name")
    if (m.get("description") or "").strip() != (om.get("description") or "").strip(): errs.append("description changed")
    if len(m.get("description") or "") > 1024: errs.append("description > 1024 characters")
    if re.search(r"<[A-Za-z/][^>]*>", m.get("description") or ""): errs.append("XML-like tag in description")
    if m.get("license") != "MIT": errs.append("license must be MIT")
    md = m.get("metadata") or {}
    for k, v in [("author", "Stefan Boeing, PhD"), ("email", "stefan.boeing@crick.ac.uk"), ("organization", "The Francis Crick Institute")]:
        if md.get(k) != v: errs.append(f"metadata.{k} != {v!r}")
    for k in ("version", "domain", "tags"):
        if not md.get(k): errs.append(f"metadata.{k} missing")
    if not ((md.get("openclaw") or {}).get("trigger_keywords")): errs.append("metadata.openclaw.trigger_keywords missing")
    if re.search(r":\s*\[\s*\]", fm): errs.append("flow sequence [] in front matter")
    heads = re.findall(r"^## (.+?)\s*$", body, re.M)
    pos = []
    for s in ORDER:
        if s not in heads: errs.append(f"missing section: ## {s}")
        else: pos.append(heads.index(s))
    if pos != sorted(pos): errs.append("sections not in ClawBio order")
    extra = [h for h in heads if h not in ORDER]
    if extra: errs.append(f"top-level sections outside the ClawBio list (demote to ###): {extra}")
    if not re.search(r"^# \S", body, re.M): errs.append("missing '# Title'")
    if EMOJI.search(new): errs.append("emoji found")
    if "Stefan Boeing, PhD (stefan.boeing@crick.ac.uk), The Francis Crick Institute" not in body: errs.append("maintainer line missing")
    newn = {norm(l) for l in body.splitlines() if l.strip()}
    newtxt = "\n".join(norm(l) for l in body.splitlines())
    lost = [l for l in (obody or "").splitlines() if l.strip() and norm(l) not in newn and norm(l) not in newtxt]
    if lost: errs.append(f"{len(lost)} original line(s) missing, e.g. {lost[:3]}")
    print(f"{'OK  ' if not errs else 'FAIL'} {d.name}: {len(body.splitlines())} body lines, {len(heads)} sections")
    for e in errs: print("   -", e)
    sys.exit(1 if errs else 0)

if __name__ == "__main__":
    main()
