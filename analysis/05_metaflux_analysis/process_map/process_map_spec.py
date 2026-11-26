"""Process-map spec - project 632 snRNA-seq IPF (GSE286182), book 05_metaflux_analysis (skill general-nf-metro-dokumentation-skill).
Single source of truth for the METAFlux tube map (chapter 00). Decisions: analyst, 2026-11-24 (design file section metaflux).
Single-nuclei data: Central-line red."""
SN_COLOUR = "#DC241F"           # London Central line (single-nucleus RNA-seq)
TITLE = "Project 632 - snRNA-seq IPF (GSE286182): METAFlux community flux"
LINES = [("sn", "Single-nucleus RNA-seq (selected path)", SN_COLOUR, None),
         ("alt", "Option considered, not used", SN_COLOUR, "dotted")]
FILES = [("file", "sn_in", "h5ad", "SNIPF632 geosketch / full"),
         ("file", "sn_out", "csv", "Flux scores and test tables")]
REGIONS = [
    dict(id="inp", title="Model inputs", line="sn",
         main=[("sn_in", ""), ("comp", "5 compartments"), ("frac", "Core fractions"), ("expr", "Lognorm per core")],
         spurs={"sn_in": [("c4", "4 lineages", "alt"), ("c6", "6 compartments", "alt")]},
         decisions=[dict(step="Cell groups", selected="5 compartments: Epithelial, Endothelial, Myeloid, Lymphoid, Stromal (Assorted_CC excluded)",
                         tested="4 author lineages; 6 with alveolar / airway epithelium", basis="analyst decision 2026-11-24; article scale, myeloid vs lymphoid metabolism"),
                    dict(step="Object", selected="geosketch technical pilot, then full object", tested="smoke test on sketch + full run only",
                         basis="house rule geosketch first; sketch fractions are biased, interpretation from the full object")]),
    dict(id="mod", title="Community models (Slurm array)", line="sn",
         main=[("boot", "Bootstrap means"), ("mras", "Reaction scores"), ("qp", "Community QP"), ("cbrt", "Cube-root fluxes")],
         spurs={"boot": [("pcond", "Per condition", "alt")]},
         decisions=[dict(step="Model unit", selected="one community model per lung core", tested="one model per condition",
                         basis="per-core scores allow subject-level tests and fibrosis trends"),
                    dict(step="Medium", selected="human_blood", tested="cell_medium", basis="package profile for human tissue")]),
    dict(id="tst", title="Statistics", line="sn",
         main=[("subj", "Subject level"), ("core", "Core sensitivity"), ("trend", "Grade trend LMM"), ("modes", "Interact. modes"), ("sn_out", "")],
         spurs={"subj": [("coreonly", "Cores only", "alt")], "trend": [("twoonly", "No grade trend", "alt")]},
         decisions=[dict(step="Test unit", selected="subject means (10 vs 9), core level as sensitivity", tested="cores as independent replicates",
                         basis="54 cores nested in 19 subjects; diagnosis is between-subject"),
                    dict(step="Fibrosis", selected="flux ~ grade (+ fibrosis_z) with random intercept per subject", tested="IPF vs Control only",
                         basis="grade varies between cores of one IPF patient"),
                    dict(step="Batch", selected="none", tested="", basis="single dataset (GSE286182)")]),
]
LINKS = [("expr", "boot", "sn"), ("cbrt", "subj", "sn")]
LAYOUT = dict(x_spacing=130, y_spacing=50)
