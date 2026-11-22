"""Process-map spec - project 632 scRNA-seq IPF integration (skill general-nf-metro-dokumentation-skill).

EXAMPLE CONTENT: the steps below are placeholders in the order a single-nuclei/single-cell integration usually
takes. Replace them with the steps actually run (and the options actually tested) as the analysis proceeds.
Long labels are fine here - build_process_map.py abbreviates labels longer than 14 characters and writes the
full <-> shown names to <stem>_labels.csv.

Conventions: top-to-bottom; selected option = solid line that continues to the next step; option tested but not used
= dotted spur branching to the right that ends on the SAME LEVEL as the selected option and does not continue.
"""

SN_COLOUR = "#DC241F"        # single-nuclei line: London Central-line red (District line would be green "#00782A")
TITLE = "Project 632 - scRNA-seq IPF integration: process map"

LINES = [
    ("sn",  "Single-nuclei / single-cell RNA-seq (selected path)", SN_COLOUR, None),
    ("alt", "Option tested, not used",                              SN_COLOUR, "dotted"),
]

FILES = [
    ("files", "sn_in",  "GEO", "GSE136831, GSE128033"),
    ("file",  "sn_out", "h5ad", "annotated, integrated object"),
]

REGIONS = [
    dict(id="imp", title="Data import", line="sn",
         main=[("sn_in", ""), ("load", "Load count matrices"), ("meta", "Harmonise sample metadata")]),
    dict(id="qc", title="Quality control", line="sn",
         main=[("filt", "Cut-off filtering"), ("dbl", "Doublet detection"), ("amb", "Ambient RNA removal")],
         spurs={"meta": [("mad", "MAD filtering", "alt")],
                "filt": [("scdbl", "scDblFinder", "alt")]},
         decisions=[dict(step="Cell filtering", selected="Fixed cut-offs", tested="MAD filtering",
                         basis="placeholder - fill in"),
                    dict(step="Doublets", selected="Doublet detection (method)", tested="scDblFinder",
                         basis="placeholder - fill in")]),
    dict(id="int", title="Normalisation and integration", line="sn",
         main=[("norm", "Normalisation"), ("hvg", "Highly variable gene selection"),
               ("bench", "Integration benchmark"), ("harm", "Harmony")],
         spurs={"bench": [("scvi", "scVI", "alt"), ("unint", "Unintegrated", "alt")]},
         decisions=[dict(step="Integration", selected="Harmony", tested="scVI, unintegrated",
                         basis="placeholder - scib-metrics benchmark")]),
    dict(id="cl", title="Clustering and annotation", line="sn",
         main=[("clust", "Leiden clustering"), ("anno", "Cell-type annotation"), ("sn_out", "")],
         spurs={"clust": [("ref", "Reference label transfer", "alt")]},
         decisions=[dict(step="Annotation", selected="Marker-based annotation", tested="Reference label transfer",
                         basis="placeholder - fill in")]),
]

LINKS = [
    ("meta", "filt", "sn"),
    ("amb", "norm", "sn"),
    ("harm", "clust", "sn"),
]
LAYOUT = dict(x_spacing=130, y_spacing=50)
