"""Process-map specification template for scripts/metro_py310.py (top-to-bottom tube map, one area per stage).

Copy into your project, edit, and render with:   python scripts/render_map.py process_map_spec.py out/ process_map
Conventions: selected path = solid line straight down each area; options tested but not used = dotted spur to the
right of the selected path, ending level with the selected option; station labels <= ~14 characters.
Station ids starting with "_" are invisible helper stations (junctions, split / join points).
"""

TITLE = "Project X - process map"

GREEN, RED, YELLOW, ORANGE = "#007D32", "#DC241F", "#FFD300", "#FFA300"   # District, Central, Circle, East London

# (id, legend label, colour, style)  style: None (solid) | "dotted" | "dashed"
LINES = [
    ("sn",  "snRNAseq (selected path)", GREEN,  None),
    ("alt", "Tested, not used",         GREEN,  "dotted"),
    ("sp",  "Spatial data",             RED,    None),
    ("spm", "Spatial: tested, not used", RED,   "dashed"),
    ("vw",  "Interactive viewer",       YELLOW, None),
    ("sub", "Subset analysis",          ORANGE, None),
]

# (kind, station id, icon label, caption)  kind: file | files   (input / output document icons)
FILES = [
    ("files", "sn_in", "Cell Ranger", "per_sample_outs"),
    ("files", "sp_in", "Xenium", "Xenium outputs"),
    ("file",  "sp_out", "h5ad", "Spatial result"),
]

REGIONS = [
    dict(id="qc", title="Basic QC", line="sn",
         main=[("sn_in", ""), ("imp", "Import"), ("filt", "Cut-offs"), ("soupx", "SoupX")],
         spurs={"imp": [("mad", "MAD filter", "alt")]},                   # option tested, not used
         extra=[("sp_in", ""), ("xqc", "Xenium QC")], extra_edges=[("sp_in", "xqc", "sp")],
         decisions=[dict(step="Nucleus filtering", selected="Histogram cut-offs", tested="MAD",
                         basis="MAD removed too many nuclei")]),
    dict(id="int", title="Integration", line="sn",
         main=[("norm", "Norm. + HVG"), ("bench", "scib bench."), ("harmony", "Harmony")],
         spurs={"bench": [("unint", "Unintegr.", "alt"), ("scvi", "scVI", "alt")]},
         decisions=[dict(step="Integration", selected="Harmony", tested="Unintegrated, scVI",
                         basis="scib-metrics benchmark")]),
    dict(id="cta", title="Cell-type annotation", line="sn", anchor="harmony",
         main=[("cty", "CellTypist"), ("obj", "Annot. h5ad")]),
    # bottom row: areas side by side, left to right in list order
    dict(id="dge", row="bottom", title="Differential expression", line="sn", anchor="obj",
         main=[("pb", "Pseudobulk"), ("enr", "ORA + fGSEA")]),
    dict(id="spt", row="bottom", title="Spatial projection", line="sp",
         main=[("scanvi", "scANVI"), ("sp_out", "")], extra=[("moscot", "moscot")],
         extra_x={"moscot": ("scanvi", 170)}),
    dict(id="vw", row="bottom", title="Interactive viewer", line="vw",
         main=[("gsk", "Geosketch"), ("app", "Viewer app")]),
    dict(id="sub", row="bottom", title="Subset", line="sub",
         main=[("s_sel", "Select cells"), ("s_obj", "Subset h5ad")]),
    dict(id="traj", below="sub", title="Trajectory", line="sub",              # straight below the subset area
         main=[("s_traj", "Monocle")]),
]

# connections between areas: (from, to, line[, how])
#   how: int (n hidden stations) | "auto" | "=station" | "=station-k" | "elbow" | "straight" | "bundle"
LINKS = [
    ("soupx", "norm", "sn"), ("harmony", "cty", "sn"),
    ("obj", "pb", "sn", "straight"),                                       # DGE straight down
    ("obj", "scanvi", "sn", "bundle"), ("obj", "gsk", "vw", "bundle"),     # parallel horizontal bundle
    ("obj", "s_sel", "sub", "bundle"),
    ("xqc", "_xsplit", "sp", "=scanvi-1"),                                 # spatial trunk to a split station
    ("_xsplit", "scanvi", "sp"), ("_xsplit", "moscot", "spm"),
    ("s_obj", "s_traj", "sub"),
]

BUNDLE = dict(depart="horizontal", pitch=7.0)    # bundle leaves Annot. h5ad sideways ("diagonal" = 45 degrees)
TRUNK_OFFSET = {"_xsplit": 0}                    # trunk runs straight down into its split station
SPLITS = {"_xsplit": ("scanvi", 60, -90)}        # (ref, dx, dy) or dict(x=station, dx=, y=station, dy=)
STATION_OFFSETS = {}                             # {(station, line): px} fixed line offsets at a station
LAYOUT = dict(x_spacing=130, y_spacing=50)
