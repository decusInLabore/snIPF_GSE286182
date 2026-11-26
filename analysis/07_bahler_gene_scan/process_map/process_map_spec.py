"""Process-map spec - project 632 snRNA-seq IPF (GSE286182), book 07_bahler_gene_scan, sketch pilot
(skill general-nf-metro-dokumentation-skill; module skill sc-unknown-bahler-lab-gene-scan).
Single source of truth for the tube map in chapter 00. Single-nuclei data: Central-line red."""

SN_COLOUR = "#DC241F"           # London Central line (single-nucleus RNA-seq)
TITLE = "Project 632 - scan of Bähler-lab orphan genes (GSE286182), sketch pilot: process map"
LINES = [("sn", "Single-nucleus RNA-seq (selected path)", SN_COLOUR, None),
         ("alt", "Option tested or considered, not used", SN_COLOUR, "dotted")]
FILES = [("files", "sn_in", "h5ad", "SNIPF632_geosketch + gene list"),
         ("file", "sn_out", "tsv", "gene_ranking.tsv")]

REGIONS = [
    dict(id="gl", title="Gene list", line="sn",
         main=[("sn_in", ""), ("orth", "Human orthologs (PomBase)"), ("split", "Split paralog families"), ("map", "HGNC previous-symbol mapping")],
         spurs={"orth": [("fam", "One gene per family", "alt")], "split": [("rt", "Read-through proxies", "alt")]},
         decisions=[dict(step="Orthologs", selected="human orthologs from the gene list (PomBase curation)", tested="re-inference (needed for other species: Ensembl Compara / OMA)",
                         basis="human dataset; curated list supplied by the Bähler lab"),
                    dict(step="Paralog families", selected="every human paralog scanned, family kept", tested="one representative paralog per family",
                         basis="which paralog is expressed in lung is unknown a priori"),
                    dict(step="Symbol mapping", selected="exact, then HGNC previous symbol, then alias", tested="read-through / shared-locus proxies",
                         basis="dataset uses an older annotation; proxies would measure a different transcript")]),
    dict(id="det", title="Detection and controls", line="sn",
         main=[("tier", "Detection tiers"), ("ctrl", "Expression-matched controls (100 per gene)")],
         spurs={"tier": [("all", "Test all genes equally", "alt")]},
         decisions=[dict(step="Detection", selected="tiers testable / low / not detected", tested="no tiers",
                         basis="snRNA-seq detects few transcripts of understudied genes; absence of signal is not absence"),
                    dict(step="Null model", selected="20 x 20 bins of mean expression x detection rate, 100 controls, seed 632", tested="genome-wide background without matching",
                         basis="scDRS / Tirosh: matched controls separate expression level from biology")]),
    dict(id="ct", title="Cell types", line="sn",
         main=[("ovr", "Paired one-vs-rest per donor"), ("tau", "Tau specificity"), ("set", "Gene-set score (scDRS-style)")],
         spurs={"ovr": [("cellw", "Nucleus-level Wilcoxon markers", "alt")]},
         decisions=[dict(step="Cell-type test", selected="donor-paired one-vs-rest pseudobulk + empirical p vs controls", tested="nucleus-level Wilcoxon (pseudoreplication)",
                         basis="donor is the unit of replication (Squair 2021)")]),
    dict(id="st", title="Cell states", line="sn",
         main=[("cc", "Cell cycle S/G2M vs G1"), ("dax", "Disease-axis tertiles"), ("sen", "SenMayo and G0-arrest tertiles"), ("trans", "Transitional and HLCA sub-states")],
         spurs={"sen": [("leid", "Leiden sub-clusters", "alt")]},
         decisions=[dict(step="States", selected="four axes within cell types, paired by donor", tested="data-driven Leiden sub-states",
                         basis="analyst choice 2026-11-24 (all four axes); interpretable states first")]),
    dict(id="cond", title="Disease, fibrosis, sex", line="sn",
         main=[("dge", "IPF vs Control (patient pseudobulk)"), ("trend", "Fibrosis trend (core + patient check)"), ("sex", "Sex: gated, descriptive")],
         spurs={"dge": [("refit", "Refit orphan-only models", "alt")], "trend": [("sext", "Formal sex test (gate failed)", "alt")]},
         decisions=[dict(step="Conditions", selected="read-out of the genome-wide glmGamPoi results + set-level calibration", tested="new orphan-only models",
                         basis="orphan genes judged by exactly the same tests as all genes"),
                    dict(step="Sex", selected="descriptive (1 female control vs male controls)", tested="female vs male pseudobulk test",
                         basis="gate: >= 2 subjects per sex per condition; fails in GSE286182")]),
    dict(id="syn", title="Synthesis", line="sn",
         main=[("rank", "Evidence table and ranking"), ("hl", "Gene highlights"), ("sn_out", "")],
         decisions=[dict(step="Ranking", selected="axes hit, then hits, then largest significant effect", tested="",
                         basis="report space weighted towards genes with large or significant changes (analyst request)")]),
]
LINKS = [("map", "tier", "sn"), ("ctrl", "ovr", "sn"), ("set", "cc", "sn"), ("trans", "dge", "sn"), ("sex", "rank", "sn")]
LAYOUT = dict(x_spacing=130, y_spacing=50)
