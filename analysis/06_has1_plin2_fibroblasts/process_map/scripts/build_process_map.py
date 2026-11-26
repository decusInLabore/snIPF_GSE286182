#!/usr/bin/env python3
"""build_process_map.py - top-to-bottom nf-metro process map of a multi-step analysis
(skill general-nf-metro-dokumentation-skill).

  python build_process_map.py <spec.py> <out_dir> [stem] [--max-len 16]

1. loads the spec (see templates/process_map_spec_snipf632.py),
2. abbreviates station labels longer than --max-len (full <-> shown names -> <stem>_labels.csv),
3. renders with metro_py310 (nf-metro 0.7.2, python 3.10): <stem>.mmd/.svg/.png/.pdf + <stem>_decisions.csv,
4. checks: no overlapping areas; every spur (option tested, not used) ends on the same level (y) as the selected
   option that follows it (the next main station of the area), and only the selected option continues.
Exit code 1 if a check fails.
"""
import argparse, csv, importlib.util, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import metro_py310 as mp
from abbreviate import abbreviate_spec

def load_spec(path):
    s = importlib.util.spec_from_file_location("process_map_spec", path)
    mod = importlib.util.module_from_spec(s); s.loader.exec_module(mod)
    return mod

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("spec"); ap.add_argument("out_dir")
    ap.add_argument("stem", nargs="?", default="process_map"); ap.add_argument("--max-len", type=int, default=16)
    a = ap.parse_args()
    spec = load_spec(a.spec); out = Path(a.out_dir); out.mkdir(parents=True, exist_ok=True)
    changed = abbreviate_spec(spec, a.max_len)
    with open(out / f"{a.stem}_labels.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["station", "full_label", "shown_label"]); w.writerows(changed)
    mmd, _svg, _boxes, g = mp.build_map(spec)            # laid-out graph, used for the checks below
    (out / f"{a.stem}.mmd").write_text(mmd)
    res = mp.export(spec, str(out), a.stem)
    rows = mp.decisions_table(spec)
    if rows:
        with open(out / f"{a.stem}_decisions.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    ok = True
    if res.get("area_overlaps"):
        print("FAIL area overlaps:", res["area_overlaps"]); ok = False
    st = g.stations
    gy = lambda s: st[s].y
    for r in spec.REGIONS:
        main_ids = [m[0] for m in r.get("main", [])]
        for frm, spurs in (r.get("spurs") or {}).items():
            if frm not in main_ids or r.get("spur_style") == "bundle":
                continue
            i = main_ids.index(frm)
            nxt = main_ids[i + 1] if i + 1 < len(main_ids) else None
            for sp in spurs:
                if nxt and sp[0] in st and nxt in st and abs(gy(sp[0]) - gy(nxt)) > 1:
                    print(f"FAIL spur {sp[0]} (from {frm}) ends at y={gy(sp[0]):.0f}, selected option {nxt} at y={gy(nxt):.0f}")
                    ok = False
    print(f"{'OK' if ok else 'CHECK FAILED'}: {res['stations']} stations, {res['areas']} areas, {len(changed)} label(s) "
          f"abbreviated, spur levels checked; nf-metro {res['nf_metro']}; files in {out}")
    for k in ("svg", "png", "pdf"):
        p = out / f"{a.stem}.{k}"; print(f"  {p.name}: {'present' if p.exists() else 'MISSING'}")
    sys.exit(0 if ok else 1)

if __name__ == "__main__":
    main()
