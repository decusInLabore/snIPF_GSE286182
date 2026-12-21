#!/usr/bin/env python3
"""publish_presentation.py - copy the exported slides and the presentation files to the bioLOGIC web folder
(skill bulkRNAseq-publish-powerpoint-presentation-on-biologic).

    python publish_presentation.py --settings design/<id>.analysis.settings.json \
        --pptx presentations/<id>.result.summary.pptx [--slides presentations/slides] [--pdf <deck>.pdf] [--dry-run]

Web folder layout (web root = parent of biologic.website.web_folder, i.e. next to html/):
    <web root>/html/                   report books (web_deploy.py of bulkRNAseq-main-build-biologic-website)
    <web root>/slides/                 001_slide_1.jpg, 002_slide_2.jpg, ...  -> shown by the Slideshow button
    <web root>/report_presentations/   <id>.result.summary.pptx (+ .pdf)      -> download links in the Report text
An existing slides/ folder is renamed slides_bak_<stamp> (never deleted); files in report_presentations/ with the
same name are replaced after the old copy is renamed <name>.bak_<stamp>. Folders 2775, files 664.
Writes a manifest (JSON) next to the deck and prints the public URLs.
"""
import argparse, hashlib, json, os, re, shutil, sys, time
from pathlib import Path

SLIDE_RE = re.compile(r"^(\d{3})_slide_(\d+)\.jpg$")


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def check_slides(folder: Path):
    files = sorted(os.listdir(folder))
    bad = [f for f in files if not SLIDE_RE.match(f)]
    nums = [int(SLIDE_RE.match(f).group(1)) for f in files if SLIDE_RE.match(f)]
    ok = not bad and nums == list(range(1, len(nums) + 1)) and all(
        int(SLIDE_RE.match(f).group(1)) == int(SLIDE_RE.match(f).group(2)) for f in files if SLIDE_RE.match(f))
    return ok, files, bad


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--settings", required=True); ap.add_argument("--pptx", required=True)
    ap.add_argument("--slides"); ap.add_argument("--pdf"); ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    st = json.load(open(a.settings))
    if st.get("biologic", {}).get("enabled") is not True:   # bioLOGIC is optional
        print("biologic.enabled is not true in the settings record - nothing published (deck stays with html_local/)")
        return
    w = st["biologic"]["website"]
    pid = w.get("experiment_code") or st.get("project_id")
    web_root = Path(w["web_folder"]).parent
    site = w.get("site_url", "https://biologic.crick.ac.uk").rstrip("/")
    pptx = Path(a.pptx); slides = Path(a.slides) if a.slides else pptx.parent / "slides"
    pdf = Path(a.pdf) if a.pdf else pptx.with_suffix(".pdf")
    ok, files, bad = check_slides(slides)
    if not ok:
        sys.exit(f"slides folder {slides} is not a clean 001_slide_1.jpg ... sequence (unexpected: {bad[:5]})")
    stamp = time.strftime("%Y%m%d_%H%M%S")
    plan = [("slides", slides, web_root / "slides"), ("pptx", pptx, web_root / "report_presentations" / pptx.name)]
    if pdf.exists():
        plan.append(("pdf", pdf, web_root / "report_presentations" / pdf.name))
    for kind, src, dst in plan:
        print(f"{'would copy' if a.dry_run else 'copy'} {kind}: {src} -> {dst}")
    if a.dry_run:
        return
    for kind, src, dst in plan:
        dst.parent.mkdir(parents=True, exist_ok=True); os.chmod(dst.parent, 0o2775)
        if kind == "slides":
            if dst.exists():
                dst.rename(dst.with_name(f"slides_bak_{stamp}"))
            tmp = dst.with_name("slides.incoming"); shutil.copytree(src, tmp); tmp.rename(dst)
            os.chmod(dst, 0o2775)
            for f in dst.iterdir(): os.chmod(f, 0o664)
        else:
            if dst.exists():
                dst.rename(dst.with_name(f"{dst.name}.bak_{stamp}"))
            shutil.copy2(src, dst); os.chmod(dst, 0o664)
    # verify
    ok2, web_files, _ = check_slides(web_root / "slides")
    same = ok2 and web_files == files and all(sha256(slides / f) == sha256(web_root / "slides" / f) for f in files)
    pptx_same = sha256(pptx) == sha256(web_root / "report_presentations" / pptx.name)
    base = f"{site}/mdata/{pid}"
    man = dict(project_id=pid, published=stamp, web_root=str(web_root), n_slides=len(files),
               slides_first=files[0], slides_last=files[-1], slides_identical=same, pptx_identical=pptx_same,
               pptx_sha256=sha256(pptx),
               urls=dict(about=f"{site}/{pid}/about", report=f"{site}/{pid}/report",
                         pptx=f"{base}/report_presentations/{pptx.name}",
                         pdf=f"{base}/report_presentations/{pdf.name}" if pdf.exists() else None,
                         first_slide=f"{base}/slides/{files[0]}"))
    (pptx.parent / f"{pptx.stem}.publish_manifest.json").write_text(json.dumps(man, indent=1))
    print(json.dumps(man, indent=1))
    if not (same and pptx_same):
        sys.exit("verification failed")


if __name__ == "__main__":
    main()
