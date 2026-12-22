"""Process map with nf-metro 0.7.2 used as a Python library (no Nextflow, no nf-metro container).

nf-metro >= 1.0 needs Python >= 3.11; 0.7.2 is the newest release that installs on the analysis container's
Python 3.10 venv. Its layout engine treats top-to-bottom (TB) sections as connectors between left-to-right rows and
does not route chains of TB sections cleanly, so this module draws the whole map as ONE TB section and adds the
areas (one per analysis stage) as overlay boxes computed from the laid-out station and label coordinates:

    spec  -> build_mmd()  -> nf_metro parse_metro_mermaid + compute_layout   (nf-metro)
          -> tidy()       straighten each area's selected path, push side-by-side areas apart,
                          align connector / trunk helper stations (render_svg re-routes from the coordinates)
          -> render()     nf_metro render_svg, section box removed, area boxes + titles inserted
          -> export()     .mmd, .svg, .png, .pdf

Spec (a module or dict, see analyses/00_process_map/metro_py310/process_map_spec.py):
    TITLE, LINES [(id, label, hex, style|None)], FILES [(kind, station, icon, caption)],
    REGIONS [dict(id, title, line, main=[(id, label)], spurs={from: [(id, label, line)]},
                  extra=[(id, label)], extra_edges=[(a, b, line)], extra_x={id: (station, dx)},
                  anchor=station, straighten=bool, below=area id (area continues straight below that area; below_dx=px shifts it sideways),
                  decisions=[dict(step, selected, tested, basis)])],
    LINKS [(a, b, line[, n])]  n = int (hidden stations), "auto" (until b's level), "=station" (until that level),
                               "elbow" (two hidden stations: down from a, truly horizontal, down into b),
                               "straight" (hidden stations straight below a, keeps rows aligned with elbows/bundles),
                               "bundle" (all bundle links from a share ONE invisible junction below a, then run as a
                               parallel horizontal bundle and peel off downwards into their targets)
    TRUNK_OFFSET {target: dx}, LAYOUT {x_spacing, y_spacing},
    SPLITS {hidden station: (reference station, dx, dy)} - invisible branching stations placed next to their targets,
    BUNDLE {depart: "diagonal" (45 degrees into a junction below the source) | "horizontal" (lanes leave the
            source sideways at its own height), pitch: lane distance in px}
"""
import re
import shutil
import subprocess
from pathlib import Path

import nf_metro
from nf_metro.layout.engine import compute_layout
from nf_metro.parser.mermaid import parse_metro_mermaid
import nf_metro.render.svg as _nfm_svg
from nf_metro.render.svg import render_svg
from nf_metro.themes import THEMES

# per-(station, line) lateral offsets forced at bundle junctions (set by tidy, applied while rendering)
OFFSET_OVERRIDES = {}
BUNDLE_JUNCTIONS = {}   # source station -> (junction station, lines); edges source -> junction are drawn at 45 degrees
BUNDLE_HORIZONTAL = {}  # source station -> dict(lines, ys, x0): bundle leaves the station horizontally
# keep nf-metro's own function across importlib.reload (a reload must not wrap the wrapper)
_compute_offsets = getattr(_nfm_svg, "_nfm_original_offsets", _nfm_svg.compute_station_offsets)
_nfm_svg._nfm_original_offsets = _compute_offsets


def _offsets_with_overrides(graph, *a, **kw):
    off = _compute_offsets(graph, *a, **kw)
    off.update({k: v for k, v in OFFSET_OVERRIDES.items() if k[0] in graph.stations})
    return off


_nfm_svg.compute_station_offsets = _offsets_with_overrides

CHAR_W = 8.4          # px per character of a 14 px bold station label (light theme)
SECTION_ID = "map"


def _get(spec, key, default=None):
    return spec.get(key, default) if isinstance(spec, dict) else getattr(spec, key, default)


def region_ids(r):
    """All stations that belong to an area (selected path, spurs, extra stations)."""
    return ([s for s, _ in r["main"]] + [s for sp in r.get("spurs", {}).values() for s, _, _ in sp]
            + [s for s, _ in r.get("extra", [])])


# ---------------------------------------------------------------------------------------------------------------
# 1. mermaid source
# ---------------------------------------------------------------------------------------------------------------
def _mmd(title, lines, files, regions, links, spacers):
    last_ids = {r["main"][-1][0] for r in regions}
    first_ids = {r["main"][0][0] for r in regions}
    out = [f"%%metro title: {title}"]
    for lid, lab, col, sty in lines:
        out.append(f"%%metro line: {lid} | {lab} | {col}" + (f" | {sty}" if sty else ""))
    out += ["%%metro legend: bl", "%%metro compact_offsets: true"]
    for kind, sid, icon, cap in files:
        out.append(f"%%metro {kind}: {sid} | {icon} | {cap}")
    out += ["", "graph LR", f"    subgraph {SECTION_ID} [ ]", "        %%metro direction: TB"]
    edges, chains = [], {}
    for r in regions:
        out += [f"        {sid}[{lab or ' '}]" for sid, lab in r["main"] + r.get("extra", [])]
        ids = [s for s, _ in r["main"]]
        edges += [(a, b, r["line"]) for a, b in zip(ids, ids[1:])] + list(r.get("extra_edges", []))
        for frm, sp in r.get("spurs", {}).items():
            for sid, lab, lid in sp:
                out.append(f"        {sid}[{lab}]")
            if r.get("spur_style") == "bundle":
                # frm -> virtual junction on the selected path -> one horizontal lane per option -> down to the option
                nxt = ids[ids.index(frm) + 1]
                junction = f"_sj_{frm}"
                items = []
                for k, (sid, _, lid) in enumerate(sp):
                    hidden = [f"_sl_{frm}_{k}", f"_sc_{frm}_{k}", f"_se_{frm}_{k}"]
                    chain = [frm, junction] + hidden + [sid]
                    edges += [(x, y, lid) for x, y in zip(chain, chain[1:])]
                    items.append(dict(dst=sid, line=lid, ids=hidden))
                chains[f"spur_{frm}"] = dict(src=frm, nxt=nxt, junction=junction, items=items, kind="spur_bundle",
                                             trunk=False, dst=nxt, ids=[])
            else:
                edges += [(frm, sid, lid) for sid, _, lid in sp]
    for k, lk in enumerate(links):
        a, b, lid = lk[:3]
        kind = lk[3] if len(lk) > 3 and lk[3] in ("elbow", "straight", "bundle") else \
            ("trunk" if len(lk) > 3 else "connector")
        if kind == "bundle":                                  # src -> shared junction -> own lane -> lane end -> dst
            junction = f"_bj_{a}"
            hidden = [f"_bl{k}", f"_bv{k}", f"_bh{k}"]          # lane start, corner, lane end
            chain = [a, junction] + hidden + [b]
            edges += [(x, y, lid) for x, y in zip(chain, chain[1:])]
            chains[k] = dict(src=a, dst=b, ids=hidden, junction=junction, kind=kind, trunk=False, line=lid)
            continue
        n = 4 if kind == "straight" and any(len(x) > 3 and x[3] == "bundle" for x in links) else \
            (2 if kind in ("elbow", "straight") else (lk[3] if len(lk) > 3 else
                                                       (spacers if (a in last_ids and b in first_ids) else 0)))
        if n:
            hidden = [f"_sp{k}_{j}" for j in range(n)]       # ids starting with "_" are hidden stations
            chain = [a] + hidden + [b]
            edges += [(x, y, lid) for x, y in zip(chain, chain[1:])]
            chains[k] = dict(src=a, dst=b, ids=hidden, kind=kind, trunk=kind == "trunk", line=lid)
        else:
            edges.append((a, b, lid))
    out += [f"        {a} -->|{lid}| {b}" for a, b, lid in edges] + ["    end"]
    return "\n".join(out) + "\n", chains


def _resolve_links(title, lines, files, regions, links, spacers, layout_kw):
    """Replace 'auto' / '=station' hidden-station counts by the layer gap found in a draft layout."""
    auto = [lk for lk in links if len(lk) > 3 and isinstance(lk[3], str) and lk[3] not in ("elbow", "straight", "bundle")]
    if not auto:
        return list(links)
    fixed = [lk for lk in links if lk not in auto]
    g = layout(_mmd(title, lines, files, regions, fixed, spacers)[0], **layout_kw)
    out = list(fixed)
    for a, b, lid, how in auto:
        ref, back = (how[1:], 0) if how.startswith("=") else (b, 0)
        if "-" in ref and ref.rsplit("-", 1)[1].isdigit():                   # "=station-k": k levels above that station
            ref, back = ref.rsplit("-", 1)[0], int(ref.rsplit("-", 1)[1])
        if ref in g.stations:
            target = g.stations[ref].layer
        else:
            preds = [lk[0] for lk in fixed if lk[1] == b]
            target = max(g.stations[p].layer for p in preds) + 1 if preds else g.stations[a].layer + 1
        out.append((a, b, lid, max(target - back - g.stations[a].layer - 1, 0)))
    return out


def build_mmd(spec, spacers=1):
    """Mermaid + %%metro source of the map and the hidden-station chains used for connectors and trunks."""
    title, lines, files = _get(spec, "TITLE"), _get(spec, "LINES"), _get(spec, "FILES", [])
    regions, kw = _get(spec, "REGIONS"), _get(spec, "LAYOUT", {})
    links = _resolve_links(title, lines, files, regions, _get(spec, "LINKS", []), spacers, kw)
    return _mmd(title, lines, files, regions, links, spacers)


# ---------------------------------------------------------------------------------------------------------------
# 2. layout + tidy
# ---------------------------------------------------------------------------------------------------------------
def layout(mmd, **kw):
    g = parse_metro_mermaid(mmd, max_station_columns=30)
    compute_layout(g, **kw)
    return g


def _label_extents(svg):
    """{station_id: (x0, x1, y)} of the rendered station labels."""
    out = {}
    pat = (r'<text x="([\d.]+)" y="([\d.]+)"[^>]*text-anchor="(\w+)"[^>]*data-station-id="(\w+)"'
           r'[^>]*class="nf-metro-station-label">([^<]*)</text>')
    for m in re.finditer(pat, svg):
        x, y, anchor, sid, txt = float(m[1]), float(m[2]), m[3], m[4], m[5]
        w = len(txt) * CHAR_W
        out[sid] = {"end": (x - w, x), "middle": (x - w / 2, x + w / 2)}.get(anchor, (x, x + w)) + (y,)
    return out


def area_boxes(g, svg, regions, pad=14, head=34, r_st=10, vgap=10, icon_w=60, icon_h=40):
    """One box per area around its stations and labels; stacked areas that touch are split at the midpoint."""
    lab, boxes = _label_extents(svg), []
    for i, r in enumerate(regions, 1):
        xs0, xs1, ys, term = [], [], [], False
        for sid in region_ids(r):
            st = g.stations[sid]
            if sid in lab:
                xs0.append(lab[sid][0]); xs1.append(lab[sid][1])
            term |= st.is_terminus
            xs0.append(st.x - r_st); xs1.append(st.x + r_st + (icon_w if st.is_terminus else 0)); ys.append(st.y)
        x0 = min(xs0) - pad
        x1 = max(max(xs1) + pad, x0 + 40 + len(r["title"]) * 8.8)
        boxes.append(dict(n=i, id=r["id"], title=r["title"], x0=x0, x1=x1,
                          y0=min(ys) - pad - head, y1=max(ys) + pad + (icon_h if term else 8)))
    for j, b in enumerate(boxes):
        for a in boxes[:j]:
            yov = min(a["y1"], b["y1"]) - max(a["y0"], b["y0"])
            if 0 < yov <= 0.5 * min(a["y1"] - a["y0"], b["y1"] - b["y0"]) and a["x0"] < b["x1"] and b["x0"] < a["x1"]:
                top, bot = (a, b) if a["y0"] < b["y0"] else (b, a)
                mid = (top["y1"] + bot["y0"]) / 2
                top["y1"], bot["y0"] = mid - vgap / 2, mid + vgap / 2
    return boxes


def overlaps(boxes):
    return [(a["title"], b["title"]) for a in boxes for b in boxes
            if a["n"] < b["n"] and a["x0"] < b["x1"] and b["x0"] < a["x1"] and a["y0"] < b["y1"] and b["y0"] < a["y1"]]


def tidy(g, regions, chains, theme="light", gap=24, rounds=4, trunk_offset=None, min_spur=130.0, bundle=None,
         splits=None, station_offsets=None):
    """Straighten each area's selected path, push side-by-side areas apart, align connector/trunk stations.
    Only station x coordinates change; nf-metro re-routes every edge from them in render_svg."""
    for r in regions:
        main = [s for s, _ in r["main"] if not g.stations[s].is_terminus]
        if r.get("straighten", True) and main:
            x = g.stations[r["anchor"]].x if r.get("anchor") else g.stations[main[0]].x
            for s in main:
                g.stations[s].x = x
            for s, _ in r["main"]:                 # file icons at the end of the selected path sit on its line too
                if g.stations[s].is_terminus and s != r["main"][0][0]:
                    g.stations[s].x = x
        for sid, (ref, dx) in r.get("extra_x", {}).items():   # extra stations placed relative to a station
            g.stations[sid].x = g.stations[ref].x + dx
        # tested-but-unused spurs always branch to the right of the selected path (mirror if laid out on the left)
        for frm, sp in r.get("spurs", {}).items():
            # options one track apart to the right of the selected path, in their laid-out order
            x0 = g.stations[frm].x
            for k, (sid, _, _) in enumerate(sorted(sp, key=lambda t: g.stations[t[0]].x)):
                g.stations[sid].x = x0 + min_spur * (k + 1)
            # [general-nf-metro-dokumentation-skill] spur end points sit on the SAME LEVEL as the selected option
            # (the next station of the selected path); only the selected option continues downwards
            sel = selected_after(frm, regions)
            if sel and sel in g.stations and r.get("spur_style") != "bundle":
                y_sel = g.stations[sel].y
                for sid, _, _ in sp:
                    g.stations[sid].y = y_sel
    OFFSET_OVERRIDES.clear(); BUNDLE_JUNCTIONS.clear(); BUNDLE_HORIZONTAL.clear()
    OFFSET_OVERRIDES.update(station_offsets or {})      # spec STATION_OFFSETS {(station, line): px}
    _spur_bundles(g, chains, pitch=(bundle or {}).get("pitch", 7.0), spacing=min_spur)  # before areas are boxed
    rows = {}
    for j, r in enumerate(regions):
        if "row" in r:
            rows.setdefault(r["row"], []).append(j)
    if rows:                                   # areas with the same "row" are placed left to right in list order
        boxes = area_boxes(g, render_svg(g, THEMES[theme]), regions)
        for idx in rows.values():
            x = boxes[idx[0]]["x1"] + gap
            for j in idx[1:]:
                dx = x - boxes[j]["x0"]
                for s in region_ids(regions[j]):
                    g.stations[s].x += dx
                x = boxes[j]["x1"] + dx + gap
    _follow(g, regions)
    for _ in range(rounds):
        boxes, moved = area_boxes(g, render_svg(g, THEMES[theme]), regions), False
        for j, b in enumerate(boxes):
            for a in boxes[:j]:
                yov = min(a["y1"], b["y1"]) - max(a["y0"], b["y0"])
                if yov > 0.5 * min(a["y1"] - a["y0"], b["y1"] - b["y0"]) and a["x0"] < b["x1"] and b["x0"] < a["x1"]:
                    dx = a["x1"] + gap - b["x0"]
                    for s in region_ids(regions[j]):
                        g.stations[s].x += dx
                    b["x0"] += dx; b["x1"] += dx; moved = True
        if not moved:
            break
    _follow(g, regions)
    trunk_offset = trunk_offset or {}
    for sid, how in (splits or {}).items():                # invisible branching / joining stations
        if isinstance(how, dict):                          # x from one station, y from another (+ offsets)
            g.stations[sid].x = g.stations[how["x"]].x + how.get("dx", 0.0)
            g.stations[sid].y = g.stations[how["y"]].y + how.get("dy", 0.0)
        else:                                              # (ref, dx, dy): offset from one station
            ref, dx, dy = how
            g.stations[sid].x, g.stations[sid].y = g.stations[ref].x + dx, g.stations[ref].y + dy
    _elbows(g, chains)
    _bundles(g, chains, **(bundle or {}))
    for c in chains.values():
        if c["kind"] in ("elbow", "straight", "bundle", "spur_bundle"):
            continue
        xb = g.stations[c["dst"]].x
        if not c["trunk"]:                       # area-to-area connector: drop vertically into the target
            for s in c["ids"]:
                g.stations[s].x = xb
        elif c["dst"] in trunk_offset:           # long trunk: own column beside the target, bend in at the end
            dx = trunk_offset[c["dst"]]
            for s in c["ids"][:-1]:
                g.stations[s].x = xb + dx
            g.stations[c["ids"][-1]].x = xb + dx / 2
    return g


def _follow(g, regions):
    """Areas with below="<area id>" sit straight below that area: their selected path continues in its column."""
    by_id = {r["id"]: r for r in regions}
    for r in regions:
        if r.get("below") in by_id:
            ref = [s for s, _ in by_id[r["below"]]["main"] if not g.stations[s].is_terminus][-1]
            mine = [s for s, _ in r["main"] if not g.stations[s].is_terminus][0]
            dx = g.stations[ref].x + r.get("below_dx", 0.0) - g.stations[mine].x
            for s in region_ids(r):
                g.stations[s].x += dx


def _elbows(g, chains, dx=10.0, frac=(0.25, 0.75)):
    """Elbow connectors: invisible station 1 below the source, invisible station 2 above the target at the SAME y,
    so the stretch between them is truly horizontal. Several elbows from one source run as parallel lines
    (dx apart); the branch to the farthest target turns first (highest), so the branches never cross."""
    by_src = {}
    for c in chains.values():
        if c["kind"] == "straight":
            for s in c["ids"]:
                g.stations[s].x = g.stations[c["src"]].x
        elif c["kind"] == "elbow":
            by_src.setdefault(c["src"], []).append(c)
    for src, cs in by_src.items():
        S = g.stations[src]
        cs.sort(key=lambda c: -abs(g.stations[c["dst"]].x - S.x))           # farthest first
        y_top = S.y + (g.stations[cs[0]["ids"][1]].y - S.y) * frac[0]
        y_bot = S.y + (g.stations[cs[0]["ids"][1]].y - S.y) * frac[1]
        n = len(cs)
        for i, c in enumerate(cs):
            a, b = g.stations[c["ids"][0]], g.stations[c["ids"][1]]
            side = 1 if g.stations[c["dst"]].x >= S.x else -1
            y = y_top if n == 1 else y_top + (y_bot - y_top) * i / (n - 1)
            a.x, a.y = S.x + side * dx * (n - i), y
            b.x, b.y = g.stations[c["dst"]].x, y


def _bundles(g, chains, pitch=7.0, dx_junction=28.0, lane_gap=12.0, corner_frac=0.35, depart="diagonal"):
    """Bundles: every line of the bundle leaves the source through ONE shared invisible junction, fans into parallel
    lanes (pitch px apart) that run down, turn and run truly horizontally, and peel off downwards above their targets.
    The lines leave the source at 45 degrees towards the junction. The line to the farthest target takes the outer
    lane (right when vertical = top when horizontal), the nearest the inner lane, so the lines never cross."""
    by_src = {}
    src_lines_straight = {c["line"] for c in chains.values() if c["kind"] == "straight"}
    for c in chains.values():
        if c["kind"] == "bundle":
            by_src.setdefault(c["src"], []).append(c)
    for src, cs in by_src.items():
        S, J = g.stations[src], g.stations[cs[0]["junction"]]
        if depart == "horizontal":
            _bundle_horizontal(g, src, cs, pitch)
            continue
        BUNDLE_JUNCTIONS[src] = (cs[0]["junction"], {c["line"] for c in cs})
        gap = min(g.stations[c["dst"]].y for c in cs) - S.y
        # the bundle leaves the source at 45 degrees: the junction is as far below the source as it is to the right
        J.x, J.y = S.x + dx_junction, S.y + dx_junction
        cs.sort(key=lambda c: -abs(g.stations[c["dst"]].x - S.x))           # farthest target first = outer lane
        n, y0 = len(cs), S.y + gap * corner_frac
        for i, c in enumerate(cs):
            # lane order already at the junction and at the source (nf-metro draws TB lines at x - offset)
            OFFSET_OVERRIDES[(cs[0]["junction"], c["line"])] = -(n - 1 - i) * pitch
            if c["line"] not in src_lines_straight:
                OFFSET_OVERRIDES[(src, c["line"])] = -(n - 1 - i) * pitch
            lane, corner, end = (g.stations[x] for x in c["ids"])
            x_i = J.x + (n - 1 - i) * pitch                                    # vertical lane
            y_i = y0 + i * pitch                                               # horizontal lane
            lane.x, lane.y = x_i, J.y + lane_gap
            corner.x, corner.y = x_i, y_i
            end.x, end.y = g.stations[c["dst"]].x, y_i


def _spur_bundles(g, chains, pitch=7.0, frac=0.35, x_start=7.0, spacing=130.0):
    """Tested-but-unused options as a bundle: the dotted lines branch off the selected path at an invisible
    junction just AFTER the source station, run as parallel horizontal lanes (farthest option on top) and drop
    into their stations, which stay level with the selected next station."""
    for c in chains.values():
        if c["kind"] != "spur_bundle":
            continue
        S, N = g.stations[c["src"]], g.stations[c["nxt"]]
        # options side by side to the right of the selected path, in their laid-out order, one track apart
        for k, it in enumerate(sorted(c["items"], key=lambda it: g.stations[it["dst"]].x)):
            g.stations[it["dst"]].x = S.x + spacing * (k + 1)
        items = sorted(c["items"], key=lambda it: -abs(g.stations[it["dst"]].x - S.x))
        n = len(items)
        yj = S.y + (N.y - S.y) * frac
        J = g.stations[c["junction"]]
        J.x, J.y = S.x, yj
        ys = [yj + (i - (n - 1) / 2) * pitch for i in range(n)]
        for it, y in zip(items, ys):
            D = g.stations[it["dst"]]
            D.y = N.y                                                         # level with the selected option
            lane, corner, end = (g.stations[x] for x in it["ids"])
            lane.x, lane.y = S.x, y
            corner.x, corner.y = S.x + x_start, y
            end.x, end.y = D.x, y
            for sid in (c["src"], c["junction"], *it["ids"], it["dst"]):
                OFFSET_OVERRIDES[(sid, it["line"])] = 0.0
        BUNDLE_HORIZONTAL[c["junction"]] = dict(lines={it["line"] for it in items}, ys=ys, x0=S.x,
                                                x1=S.x + x_start, y_from=S.y, pill=False)


def _bundle_horizontal(g, src, cs, pitch, x_start=7.0):
    """Bundle that leaves the source station sideways: one horizontal lane per line at the station's own height
    (farthest target on top), each turning down above its target. The helper stations between the source and the
    lane start collapse onto the station; their stubs are removed when rendering and the station becomes an
    interchange pill spanning the lanes."""
    S = g.stations[src]
    cs.sort(key=lambda c: -abs(g.stations[c["dst"]].x - S.x))           # farthest target first = top lane
    n = len(cs)
    ys = [S.y + (i - (n - 1) / 2) * pitch for i in range(n)]
    J = g.stations[cs[0]["junction"]]
    J.x, J.y = S.x, S.y
    for c, y in zip(cs, ys):
        lane, corner, end = (g.stations[x] for x in c["ids"])
        lane.x, lane.y = S.x, y
        corner.x, corner.y = S.x + x_start, y
        end.x, end.y = g.stations[c["dst"]].x, y
        for sid in (src, cs[0]["junction"], *c["ids"]):
            OFFSET_OVERRIDES[(sid, c["line"])] = 0.0
    BUNDLE_HORIZONTAL[src] = dict(lines={c["line"] for c in cs}, ys=ys, x0=S.x, x1=S.x + x_start)


def _horizontal_departures(svg, g, r=6.0):
    """Remove the zero-length stubs between the source and the lane starts and draw the source as a vertical
    interchange pill covering all lanes (and the straight-on line through it)."""
    for src, b in BUNDLE_HORIZONTAL.items():
        y_lo, y_hi = min(b["ys"]), max(b["ys"])
        y_top = min(y_lo, b.get("y_from", y_lo))
        def drop(m):
            pts = [(float(x), float(y)) for x, y in re.findall(r"(-?[\d.]+),(-?[\d.]+)", m[1])]
            inside = all(b["x0"] - 1 <= x <= b["x1"] + 1 and y_top - 1 <= y <= y_hi + 1 for x, y in pts)
            return "" if inside else m[0]
        for lid in b["lines"]:
            svg = re.sub(rf'<path d="([^"]+)"[^>]*data-line-id="{lid}"[^>]*/>', drop, svg)
        if not b.get("pill", True):
            continue
        x = g.stations[src].x
        svg = re.sub(rf'<rect x="[-\d.]+" y="[-\d.]+" width="[\d.]+" height="[\d.]+" rx="[\d.]+" ry="[\d.]+"'
                     rf'([^>]*data-station-id="{src}")',
                     lambda m: (f'<rect x="{x - r:.4f}" y="{y_lo - r:.4f}" width="{2 * r:.4f}" '
                                f'height="{y_hi - y_lo + 2 * r:.4f}" rx="{r}" ry="{r}"{m[1]}'), svg)
    return svg


# ---------------------------------------------------------------------------------------------------------------
# 3. render
# ---------------------------------------------------------------------------------------------------------------
def _strip_section(svg):
    svg = re.sub(r'<rect[^>]*class="nf-metro-section-box"[^>]*/>', "", svg)
    svg = re.sub(r'<circle[^>]*nf-metro-section-num-circle[^>]*/>', "", svg)
    return re.sub(rf'<text[^>]*data-section-id="{SECTION_ID}"[^>]*>.*?</text>', "", svg, flags=re.S)


def _ensure_width(svg, width):
    m = re.search(r'<svg[^>]*width="([\d.]+)"[^>]*height="([\d.]+)"[^>]*viewBox="([-\d. ]+)"', svg)
    if not m:
        return svg
    vb = [float(v) for v in m[3].split()]
    if width <= vb[0] + vb[2]:
        return svg
    nw = width - vb[0]
    new = m[0].replace(f'width="{m[1]}"', f'width="{nw:.0f}"').replace(m[3], f"{vb[0]:g} {vb[1]:g} {nw:.0f} {vb[3]:g}")
    return svg.replace(m[0], new, 1)


def _mirror_pills(svg, g):
    """In TB sections nf-metro draws a line at x - offset but sizes the station pill from x + offset. For stations with
    forced offsets (bundle sources) re-place the pill so it spans the lines as drawn."""
    off = _offsets_with_overrides(g)
    for sid in {k[0] for k in OFFSET_OVERRIDES}:
        if sid not in g.stations or g.stations[sid].is_hidden:
            continue
        st = g.stations[sid]
        xs = [st.x - off.get((sid, lid), 0.0) for lid in g.station_lines(sid)]
        def fix(m, x0=min(xs), x1=max(xs)):
            r = float(m[5]) / 2                                   # pill height = 2 r
            return f'{m[1]}{x0 - r:.4f}{m[3]}{x1 - x0 + 2 * r:.4f}{m[4]}{m[5]}{m[6]}'
        svg = re.sub(rf'(<rect x=")([-\d.]+)("[^>]*width=")[\d.]+("[^>]*height=")([\d.]+)("[^>]*data-station-id="{sid}")',
                     fix, svg)
    return svg


def _diagonal_departures(svg, g):
    """nf-metro rounds the short source -> junction edge into a curve-diagonal-curve; draw it as one straight
    45-degree segment instead (the junction is as far right of the source as it is below it)."""
    for src, (jid, lines) in BUNDLE_JUNCTIONS.items():
        if src not in g.stations or jid not in g.stations:
            continue
        y0, y1 = g.stations[src].y, g.stations[jid].y
        def fix(m):
            pts = re.findall(r"(-?[\d.]+),(-?[\d.]+)", m[2])
            (xa, ya), (xb, yb) = (float(v) for v in pts[0]), (float(v) for v in pts[-1])
            if abs(ya - y0) > 0.5 or abs(yb - y1) > 0.5:
                return m[0]
            return f'{m[1]}M{xa:.4f},{ya:.4f} L{xb:.4f},{yb:.4f}{m[3]}'
        for lid in lines:
            svg = re.sub(rf'(<path d=")([^"]+)("[^>]*data-line-id="{lid}"[^>]*/>)', fix, svg)
    return svg


def render(g, regions, theme="light", area_fill="#ededed", area_stroke="#d9d9d9", title_color="#555555"):
    """nf-metro SVG with the single section box replaced by one numbered box per area (drawn behind the lines)."""
    svg = _diagonal_departures(_mirror_pills(_strip_section(render_svg(g, THEMES[theme])), g), g)
    svg = _horizontal_departures(svg, g)
    boxes = area_boxes(g, svg, regions)
    font = "Helvetica, Arial, sans-serif"
    parts = []
    for b in boxes:
        x0, y0, w, h = b["x0"], b["y0"], b["x1"] - b["x0"], b["y1"] - b["y0"]
        cx, cy = x0 + 16, y0 + 17
        parts.append(
            f'<rect x="{x0:.1f}" y="{y0:.1f}" width="{w:.1f}" height="{h:.1f}" rx="10" ry="10" fill="{area_fill}" '
            f'stroke="{area_stroke}" stroke-width="1" class="sc-area" data-area="{b["id"]}"/>'
            f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="10" fill="#333333"/>'
            f'<text x="{cx:.1f}" y="{cy:.1f}" font-size="12" fill="#ffffff" font-weight="bold" text-anchor="middle" '
            f'dominant-baseline="central" font-family="{font}">{b["n"]}</text>'
            f'<text x="{cx + 16:.1f}" y="{cy:.1f}" font-size="15" fill="{title_color}" font-weight="bold" '
            f'dominant-baseline="central" font-family="{font}" class="sc-area-title">{b["title"]}</text>')
    j = re.search(r"<svg[^>]*>", svg).end()
    d = re.search(r"</defs>", svg[j:j + 20000])
    if d:
        j += d.end()
    svg = svg[:j] + '<g class="sc-areas">' + "".join(parts) + "</g>" + svg[j:]
    return _ensure_width(svg, max(b["x1"] for b in boxes) + 30), boxes


_SUCC = {}   # [general-nf-metro-dokumentation-skill] station -> next selected station across areas (from LINKS)


def selected_after(frm, regions):
    """The selected option that follows station `frm`: next station of the selected path in its area, else the
    target of the LINK leaving `frm` (step continues in the next area)."""
    for r in regions:
        ids = [s for s, _ in r["main"]]
        if frm in ids and ids.index(frm) + 1 < len(ids):
            return ids[ids.index(frm) + 1]
    return _SUCC.get(frm)


def build_map(spec, theme="light"):
    """spec -> (mmd, svg, boxes, graph)."""
    _SUCC.clear(); _SUCC.update({lk[0]: lk[1] for lk in _get(spec, "LINKS", [])})
    mmd, chains = build_mmd(spec)
    g = layout(mmd, **_get(spec, "LAYOUT", {}))
    # [general-nf-metro-dokumentation-skill] spur spacing from the longest spur label (labels sit left of their station,
    # bold ~8.5 px per character), so a spur label never runs into the selected station
    spur_labels = [lab for r in _get(spec, "REGIONS") for sp in r.get("spurs", {}).values() for _, lab, _ in sp]
    min_spur = max(130.0, 8.5 * max([len(l) for l in spur_labels] or [0]) + 45)
    tidy(g, _get(spec, "REGIONS"), chains, theme=theme, trunk_offset=_get(spec, "TRUNK_OFFSET"),
         bundle=_get(spec, "BUNDLE"), splits=_get(spec, "SPLITS"),
         station_offsets=_get(spec, "STATION_OFFSETS"), min_spur=min_spur)
    svg, boxes = render(g, _get(spec, "REGIONS"), theme=theme)
    # [general-nf-metro-dokumentation-skill] canvas wide enough for the title (26 px bold, ~0.62 x size per character)
    # and the legend labels (15 px, ~0.55 x size per character)
    title_w = 60 + 0.62 * 26 * len(_get(spec, "TITLE") or "") + 30
    legend_w = 90 + 0.55 * 15 * max([len(l[1]) for l in _get(spec, "LINES")] or [0]) + 30
    svg = _ensure_width(svg, max(title_w, legend_w))
    return mmd, svg, boxes, g


# ---------------------------------------------------------------------------------------------------------------
# 4. export
# ---------------------------------------------------------------------------------------------------------------
def svg_to(svg_path, out_path, scale=2.0):
    """SVG -> PNG / PDF. Tries cairosvg, then rsvg-convert, then R rsvg. Returns the tool used or None."""
    svg_path, out_path = Path(svg_path), Path(out_path)
    fmt = out_path.suffix.lstrip(".").lower()
    try:
        import cairosvg
        getattr(cairosvg, f"svg2{fmt}")(url=str(svg_path), write_to=str(out_path), scale=scale)
        return "cairosvg"
    except Exception:
        pass
    exe = shutil.which("rsvg-convert")
    if exe and subprocess.run([exe, "-f", fmt, "-z", str(scale), "-o", str(out_path), str(svg_path)]).returncode == 0:
        return "rsvg-convert"
    rs = shutil.which("Rscript")
    if rs:
        code = (f'rsvg::rsvg_pdf("{svg_path}", "{out_path}")' if fmt == "pdf" else
                f'rsvg::rsvg_png("{svg_path}", "{out_path}", width = {scale} * rsvg::rsvg_info("{svg_path}")$width)')
        try:
            if subprocess.run([rs, "-e", code], capture_output=True).returncode == 0 and out_path.exists():
                return "R rsvg"
        except Exception:
            pass
    return None


def export(spec, out_dir, stem, mmd_dir=None, theme="light"):
    """Write <stem>.svg/.png/.pdf to out_dir (and <stem>.mmd to mmd_dir). Returns a small report dict."""
    out_dir = Path(out_dir); out_dir.mkdir(parents=True, exist_ok=True)
    mmd, svg, boxes, g = build_map(spec, theme=theme)
    if mmd_dir:
        (Path(mmd_dir) / f"{stem}.mmd").write_text(mmd)
    (out_dir / f"{stem}.svg").write_text(svg)
    tools = {fmt: svg_to(out_dir / f"{stem}.svg", out_dir / f"{stem}.{fmt}") for fmt in ("png", "pdf")}
    vis = [s for s in g.stations.values() if not s.is_hidden]
    return dict(nf_metro=nf_metro.__version__, stations=len(vis), edges=len(g.edges), lines=len(g.lines),
                areas=len(boxes), area_overlaps=overlaps(boxes), converters=tools)


def decisions_table(spec):
    """Long table: one row per decision point (area, step, selected, tested-not-used, basis)."""
    rows = []
    for i, r in enumerate(_get(spec, "REGIONS"), 1):
        for d in r.get("decisions", []):
            rows.append(dict(area=i, area_title=r["title"], step=d["step"], selected=d["selected"],
                             tested_not_used=d.get("tested", "-"), basis=d["basis"]))
    return rows


def decisions_md(spec, table_start=1, link_csv=None, link_xlsx=None):
    """Markdown decision table per area (continuous Table numbering); optional new-tab download links."""
    out = []
    for k, r in enumerate([r for r in _get(spec, "REGIONS") if r.get("decisions")]):
        out.append(f"\n### {r['title']}\n")
        cap = f"**Table {table_start + k}:** Decision points in the area *{r['title']}*."
        if link_csv:
            cap += (" All decision tables can be downloaded "
                    f'<a href="{link_csv}" target="_blank" rel="noopener noreferrer">here (csv)</a>')
            if link_xlsx:
                cap += f' and <a href="{link_xlsx}" target="_blank" rel="noopener noreferrer">here (xlsx)</a>'
            cap += "."
        out += [cap + "\n", "| Step | Selected | Tested, not used | Basis of the decision |", "|---|---|---|---|"]
        out += [f"| {d['step']} | {d['selected']} | {d.get('tested', '-')} | {d['basis']} |" for d in r["decisions"]]
    return "\n".join(out) + "\n"
