"""Render a simple left-to-right metro map from a plain nf-metro .mmd file (one section, no area boxes).
Usage: python render_lr.py <map.mmd> <out_stem> [--align st1,st2=ref ...] [--width 720] [--keep-section]
  --align a,b=ref   put stations a and b on the same row (y) as station ref, e.g. keep a line level after a merge"""
import argparse, re
from pathlib import Path
from nf_metro.parser.mermaid import parse_metro_mermaid
from nf_metro.layout.engine import compute_layout
from nf_metro.render.svg import render_svg
from nf_metro.themes import THEMES

ap = argparse.ArgumentParser()
ap.add_argument("mmd"); ap.add_argument("out_stem")
ap.add_argument("--align", action="append", default=[])
ap.add_argument("--width", type=float, default=720)
ap.add_argument("--x-spacing", type=float, default=120); ap.add_argument("--y-spacing", type=float, default=60)
ap.add_argument("--keep-section", action="store_true")
a = ap.parse_args()
g = parse_metro_mermaid(Path(a.mmd).read_text())
compute_layout(g, x_spacing=a.x_spacing, y_spacing=a.y_spacing)
for spec in a.align:                       # station coordinates may be changed after layout; edges are re-routed
    ids, ref = spec.split("=")
    for sid in ids.split(","):
        g.stations[sid].y = g.stations[ref].y
svg = render_svg(g, THEMES["light"])
if not a.keep_section:                     # single section: drop the numbered section box
    svg = re.sub(r'<rect[^>]*class="nf-metro-section-box"[^>]*/>', "", svg)
    svg = re.sub(r'<circle[^>]*nf-metro-section-num-circle[^>]*/>', "", svg)
    svg = re.sub(r'<text[^>]*data-section-id="[^"]*"[^>]*>.*?</text>', "", svg, flags=re.S)
m = re.search(r'<svg[^>]*width="([\d.]+)"[^>]*height="([\d.]+)"[^>]*viewBox="([-\d. ]+)"', svg)
if m:                                      # widen the canvas so a long title is not clipped
    vb = [float(v) for v in m[3].split()]; nw = max(vb[2], a.width)
    svg = svg.replace(m[0], m[0].replace(f'width="{m[1]}"', f'width="{nw:.0f}"')
                      .replace(m[3], f"{vb[0]:g} {vb[1]:g} {nw:.0f} {vb[3]:g}"), 1)
out = Path(a.out_stem); out.parent.mkdir(parents=True, exist_ok=True)
out.with_suffix(".svg").write_text(svg)
try:
    import cairosvg
    cairosvg.svg2png(url=str(out.with_suffix(".svg")), write_to=str(out.with_suffix(".png")), scale=3)
    cairosvg.svg2pdf(url=str(out.with_suffix(".svg")), write_to=str(out.with_suffix(".pdf")))
except ImportError:
    print("cairosvg not installed: svg only")
print({k: (round(v.x), round(v.y)) for k, v in g.stations.items()})
