"""Process-map spec - project 632 snRNA-seq IPF (GSE286182), sketch pilot (skill general-nf-metro-dokumentation-skill).
Single source of truth for the tube map in chapter 00. The selected settings are read from workdir/analysis/integration_choice.json (written by chapters
06 and 06c) and workdir/analysis/integration_scan_geosketch/ (written by chapter 06a), so the map follows the sweep results (recommendations, pending analyst confirmation).
Single-nuclei data: Central-line red (single-cell would be Piccadilly-line blue)."""
import json
from pathlib import Path

def _root():
    p = Path(__file__).resolve()
    for q in p.parents:
        if (q / ".project_structure.json").exists(): return q
    raise FileNotFoundError(".project_structure.json")
_W = _root() / "workdir" / "analysis"
_choice_f = _W / "integration_choice.json"
CHOICE = json.loads(_choice_f.read_text()) if _choice_f.exists() else {"method": "pending", "rule": "sweep not yet run"}
_cs_f = _W / "integration_scan_geosketch" / "counts_source_choice.json"
COUNTS = json.loads(_cs_f.read_text()) if _cs_f.exists() else {"recommended": "pending", "rule": "sweep not yet run"}
METHODS = {"unintegrated": "Unintegrated PCA", "harmony": "Harmony", "bbknn": "BBKNN", "scVI": "scVI", "scANVI": "scANVI"}
SEL = CHOICE["method"]
CCV = CHOICE.get("cc_variant", "pending")
CCN = {"none": "No cell-cycle regression", "partial": "Partial CC regression (S-G2M)", "full": "Full CC regression (S, G2M)"}
UM = f"UMAP n_neighbors {CHOICE['umap_n_neighbors']}, min_dist {CHOICE['umap_min_dist']}" if "umap_n_neighbors" in CHOICE else "UMAP parameters pending"
CNT = {"decontX_counts": "DecontX counts", "counts": "Raw counts", "pending": "Counts source pending"}

SN_COLOUR = "#DC241F"           # London Central line (single-nucleus RNA-seq)
SC_COLOUR = SN_COLOUR
TITLE = "Project 632 - snRNA-seq IPF (GSE286182), sketch pilot: process map"
LINES = [("sn", "Single-nucleus RNA-seq (selected path)", SN_COLOUR, None),
         ("alt", "Option tested, not used", SN_COLOUR, "dotted")]
FILES = [("files", "sn_in", "GEO", "GSE286182 Seurat object"),
         ("file", "sn_out", "h5ad", "SNIPF632_full / SNIPF632_geosketch")]

_other_counts = [(f"cnt_{k}", v, "alt") for k, v in CNT.items() if k not in (COUNTS["recommended"], "pending")]
_int_main = [("isel", METHODS.get(SEL, f"Selected: {SEL}"))]
_int_spurs = [(f"i_{k}", v, "alt") for k, v in METHODS.items() if k != SEL][:4]

REGIONS = [
    dict(id="imp", title="Data import", line="sn",
         main=[("sn_in", ""), ("load", "Extract counts from GEO Seurat object"), ("ver", "Verify against h5ad conversion"), ("meta", "Core metadata (microCT)")],
         decisions=[dict(step="Input", selected="counts from the GEO Seurat object", tested="earlier h5ad conversion (verification only)",
                         basis="never convert Seurat to AnnData; counts extracted in R, AnnData assembled in python, checked cell by cell"),
                    dict(step="Batch", selected="sampleName (54 cores)", tested="subject, library", basis="analyst decision 2026-11-22; diagnosis is never a batch")]),
    dict(id="qc", title="Quality control", line="sn",
         main=[("filt", "Fixed QC cut-offs"), ("amb", "DecontX ambient RNA"), ("dbl", "scDblFinder doublets")],
         spurs={"filt": [("mad", "MAD thresholds (reported only)", "alt")]},
         decisions=[dict(step="Cell filtering", selected="fixed cut-offs (200-10,000 genes, <5% mt)", tested="adaptive 3-MAD mt threshold (reported only)",
                         basis="smoke test removed 16% of nuclei with the adaptive threshold"),
                    dict(step="Ambient RNA", selected="DecontX per core, no background", tested="raw counts (compared in chapter 06a)",
                         basis=f"counts-source sweep on the geosketch: recommendation {CNT.get(COUNTS['recommended'], COUNTS['recommended'])}; {COUNTS.get('rule', '')}")]),
    dict(id="norm", title="Normalisation, sweeps and integration", line="sn",
         main=[("norm", "Shifted log normalisation"), ("hvg", "Batch-aware HVG (3,000)"), ("sketch", "Geosketch 50,000 nuclei"),
               ("ccsel", CCN.get(CCV, "Cell-cycle variant pending"))] + _int_main + [("umapsel", UM)],
         spurs={"norm": _other_counts, "sketch": [(f"cc_{k}", v, "alt") for k, v in CCN.items() if k != CCV], "ccsel": _int_spurs,
                "isel": [("umap_o", "Other n_neighbors / min_dist", "alt")]},
         decisions=[dict(step="Cell-cycle regression", selected=CCN.get(CCV, CCV), tested=", ".join(v for k, v in CCN.items() if k != CCV),
                         basis=CHOICE.get("cc_rule", "")),
                    dict(step="Integration", selected=METHODS.get(SEL, SEL), tested=", ".join(v for k, v in METHODS.items() if k != SEL),
                         basis=f"scib-metrics benchmark: {CHOICE.get('rule', '')}"),
                    dict(step="UMAP parameters", selected=UM, tested="n_neighbors 15/30/50/100 x min_dist 0.1/0.3/0.5; authors 25 / 1.0",
                         basis=CHOICE.get("umap_rule", "")),
                    dict(step="Status", selected="recommendations pending analyst confirmation", tested="", basis="sketch pilot; full-object run after approval")]),
    dict(id="cl", title="Clustering and annotation", line="sn",
         main=[("clust", "Leiden resolution sweep"), ("anno", "Manuscript cell types (clusterName)"), ("ct", "CellTypist IPF578, HLCA, GSE135893")],
         spurs={"clust": [("manual", "Manual marker annotation", "alt")]},
         decisions=[dict(step="Cell types", selected="manuscript renamedFinal (47 types) as clusterName", tested="scANVI transfer, manual annotation",
                         basis="analyst decision 2026-11-22; CellTypist and Leiden are compared against it")]),
    dict(id="ch", title="Characterisation", line="sn",
         main=[("dim", "UMAP, PCA, tSNE plots"), ("cnum", "Cell numbers and average expression"), ("mark", "Wilcoxon markers, heatmaps, dotplots"), ("sn_out", "")],
         decisions=[dict(step="Markers", selected="scanpy Wilcoxon on clusterName", tested="", basis="best-practices default")]),
]
LINKS = [("meta", "filt", "sn"), ("dbl", "norm", "sn"), ("umapsel", "clust", "sn"), ("ct", "dim", "sn")]
LAYOUT = dict(x_spacing=130, y_spacing=50)
