"""Render a top-to-bottom process map from a spec module.
Usage: python render_map.py <spec.py> <out_dir> [stem]   -> <out_dir>/<stem>.{mmd,svg,png,pdf} + decisions csv"""
import csv, importlib.util, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import metro_py310 as M

spec_path, out_dir = Path(sys.argv[1]), Path(sys.argv[2])
stem = sys.argv[3] if len(sys.argv) > 3 else "process_map"
sp = importlib.util.spec_from_file_location("process_map_spec", spec_path)
S = importlib.util.module_from_spec(sp); sp.loader.exec_module(S)
out_dir.mkdir(parents=True, exist_ok=True)
info = M.export(S, str(out_dir), stem)
rows = M.decisions_table(S)
if rows:
    with open(out_dir / f"{stem}_decisions.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print(info)
