"""Process-map spec - project 632 snRNA-seq IPF (GSE286182), book 06_has1_plin2_fibroblasts (skill general-nf-metro-dokumentation-skill).
Single source of truth for the HAS1 / PLIN2 fibroblast-programme tube map (chapter 00). Decisions: analyst 2026-11-25
(phase-2 decision brief: discrete states not resolvable -> top-decile reference-programme states as labels). Geosketch pilot.
Single-nuclei data: Central-line red."""
SN_COLOUR = "#DC241F"           # London Central line (single-nucleus RNA-seq)
TITLE = "Project 632 - snRNA-seq IPF (GSE286182): HAS1 / PLIN2 fibroblast programmes (geosketch pilot)"
LINES = [("sn", "Single-nucleus RNA-seq (selected path)", SN_COLOUR, None),
         ("alt", "Option considered, not used", SN_COLOUR, "dotted")]
FILES = [("file", "sn_in", "h5ad", "SNIPF632 geosketch"),
         ("file", "sn_out", "csv", "Labels, tables, CCC chains")]
REGIONS = [
    dict(id="sig", title="Literature and signatures", line="sn",
         main=[("sn_in", ""), ("lit", "Literature"), ("ref", "GSE135893 ref DE"), ("aud", "Nucleus audit"), ("nsig", "Nucleus-aware")],
         spurs={"aud": [("tabonly", "Table-only sets", "alt")]},
         decisions=[dict(step="Reference", selected="GSE135893 (Habermann 2020) scRNA-seq: PLIN2+ paired donor pseudobulk edgeR QL; HAS1-high single donor (edgeR vs donor range + within-donor Wilcoxon)",
                         tested="user marker table only", basis="published states defined in GSE135893; HAS1 High = 179 cells from 1 donor (TILD001)"),
                    dict(step="Signature genes", selected="consensus genes detected in >= 5 % of fibroblast nuclei, decontX retained >= 0.6, ambient ratio <= 1.5 (HAS1hi_sn +15/-15, PLIN2fib_sn +25/-30)",
                         tested="table-only sets (all user markers)", basis="HAS1 detected in 0.05 % of fibroblast nuclei; PLIN2 partly ambient (ambient ratio 3.6)")]),
    dict(id="idn", title="Identification", line="sn",
         main=[("subc", "Fib subclusters"), ("nullz", "Null-z scores"), ("fxfer", "Fib transfer"), ("cons", "0 consensus")],
         spurs={"nullz": [("ctlung", "CellTypist lung", "alt"), ("scanvi", "scANVI surgery", "alt")]},
         decisions=[dict(step="Subclustering", selected="fibroblast-only kNN on X_scANVI_none, Leiden sweep 0.2-1.5, r = 1.0 (13 subclusters)",
                         tested="9 resolutions", basis="finest resolution with every subcluster >= 30 nuclei and >= 3 subjects; no HAS1/PLIN2 subcluster at any resolution"),
                    dict(step="Scores", selected="per-nucleus z against 1,000 detection-matched random sets, BH over nuclei",
                         tested="AUCell, mean-centred scores", basis="positive control (LIMCH1 lipofibroblast set) reaches 43 % of nuclei, so the test has power"),
                    dict(step="Transfer", selected="CellTypist fibroblast-only model (GSE135893 fibroblast states, detectable genes), LODO check",
                         tested="CellTypist whole-lung model (book 01); scANVI/scArches surgery (cross-check only)", basis="whole-lung and scANVI collapse nuclei to Myofibroblasts; HAS1 High LODO recall 0"),
                    dict(step="Consensus", selected="subcluster enriched AND nucleus q < 0.05 AND transfer p >= 0.5", tested=">= 2 of 3 lines",
                         basis="0 consensus and 0 two-line nuclei for both states")]),
    dict(id="ann", title="Decision gate and annotation", line="sn",
         main=[("gate", "Decision gate"), ("prog", "Programme labels"), ("cta", "cta_ column")],
         spurs={"gate": [("disc", "Discrete labels", "alt"), ("sconly", "Scores only", "alt"), ("xlab", "Transfer labels", "alt")]},
         decisions=[dict(step="Gate", selected="option B as labels: top decile (within fibroblasts) of the null-z scores = programme states HAS1prog_high / PLIN2prog_high",
                         tested="A discrete HAS1high/PLIN2pos labels; scores only; fibroblast-only transfer labels", basis="analyst decision 2026-11-25; discrete states not resolvable (0 consensus nuclei)"),
                    dict(step="Colours", selected="CIEDE2000 family shades: HAS1prog #D2B4E1, PLIN2prog #0069E1", tested="Crick palette fallback",
                         basis="dE00 >= 15 to every palette colour, >= 25 between the two new colours")]),
    dict(id="chr", title="Characterisation", line="sn",
         main=[("abund", "Abundance GLMM"), ("corr", "Correlates"), ("pbde", "Pseudobulk DGE"), ("dcp", "Pathways")],
         spurs={"corr": [("ggp", "glmGamPoi", "alt")]},
         decisions=[dict(step="Abundance", selected="binomial GLMM (subject + core random effects), logit LMM, subject Wilcoxon", tested="core-level tests only",
                         basis="54 cores nested in 19 subjects"),
                    dict(step="DGE", selected="edgeR QL on subject x state pseudobulks (>= 10 nuclei), decontX sensitivity", tested="glmGamPoi (book 03)",
                         basis="glmGamPoi not installed in the house R library at the time of the run")]),
    dict(id="ccc", title="Cell-cell communication", line="sn",
         main=[("liana", "LIANA consensus"), ("deccc", "DE-based CCC"), ("tensor", "Tensor-c2c"), ("chains", "Multi-hop chains"), ("sn_out", "")],
         spurs={},
         decisions=[dict(step="CCC", selected="LIANA+ rank_aggregate on cta_celltypes_including_HAS1_and_PLIN2_Fibs per condition; DE-based CCC on patient-level pseudobulk statistics; Tensor-cell2cell on per-core scores; multi-hop chains A->X->B through the programme states (hypotheses)",
                         tested="", basis="literature axes mostly below nucleus detection (expr_prop 0.1); DE-based CCC on patient-level pseudobulk statistics; tensor tested at patient level; chains are hypotheses (chapters 08, 09)")]),
]
LINKS = [("nsig", "subc", "sn"), ("cons", "gate", "sn"), ("cta", "abund", "sn"), ("dcp", "liana", "sn")]
LAYOUT = dict(x_spacing=130, y_spacing=50)
