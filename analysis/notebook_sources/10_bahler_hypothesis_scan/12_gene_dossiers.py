# title: Gene dossiers: the record carried to the next dataset
# %% [markdown]
# # Gene dossiers: the record carried to the next dataset
#
# Each scanned gene has one **dossier**: a YAML file in `workdir/bahler_gene_dossiers/` that holds one evidence block per dataset and a revision log. It records:
#
# - detection tier;
# - number of hits and the strongest hit;
# - every board explanation with its status, tier and evidence links.
#
# When the next dataset is scanned (for example GSE135893), its block is added next to this one, and every explanation whose status moves is logged. The dossier is a small, revisable model of what is believed about each gene and why. It is the gene-list version of van der Schaar's "living worlds", whose structure "can itself be revised through scientific discovery" (*Nature* 660, 643-645, 2026).
# Dossiers contain results only, no unpublished data from other projects. Sharing them beyond this project is the analyst's decision.
#
# Library: `bahler-gene-dossier-and-ledger/scripts/dossier.py`.

# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("12_gene_dossiers.ipynb")
SK = Path.cwd().parent / "claude_skills"
sys.path.insert(0, str(SK / "bahler-main-gene-scan-hypothesis-report" / "scripts")); import bahler_params as bp
bp.add_module_paths(SK)
import board as bd, dossier as ds
use_gs = geosketch_mode(design, USE_GEOSKETCH); MODE = "geosketch" if use_gs else "full"
NOTE = "geosketch, 50,000 nuclei" if use_gs else "full object"
P = bp.load(ROOT / "scripts/snIPF_GSE286182/design/SNIPF632.bahler_hypothesis_scan.yaml", ROOT, MODE)
OUT, DOS = P["output"]["workdir"], P["output"]["dossiers"]
rk = pd.read_csv(OUT / "gene_ranking.tsv", sep="\t", keep_default_na=False)
gm = pd.read_csv(OUT / "gene_map.tsv", sep="\t", dtype=str, keep_default_na=False)
B = bd.load(OUT / "board.yaml")
info = rk[["gene", "tier", "n_hits", "top_hit"]].merge(gm[gm.dataset_symbol != ""].drop_duplicates("dataset_symbol")[["dataset_symbol", "yeast_systematic_id", "yeast_name", "paralog_family"]]
                                                     .rename(columns={"dataset_symbol": "gene"}), how="left")
REV = ds.update_dossiers(DOS, B, dataset=P["dataset"]["id"], mode=MODE, gene_info=info)
D = ds.read_dossiers(DOS)
print(NOTE, f"| {D.gene.nunique()} dossiers in {DOS} | datasets: {sorted(D.dataset.unique())} | status changes this run: {len(REV)}")
table_show(D[D.dataset == P["dataset"]["id"]].merge(rk[["gene", "rank"]], how="left").sort_values("rank")[["rank", "gene", "dataset", "mode", "tier", "n_hits", "top_hit", "favoured", "weakened", "n_revisions"]],
           "dossier_overview", f"Gene dossiers, block of this dataset: detection tier, hits, favoured and weakened explanation kinds, revisions logged so far ({NOTE}).", init=True)
if len(REV):
    table_show(REV, "dossier_revisions", "Explanation status changes against the previous run of this dataset.")

# %% [markdown]
# ## Example dossier (top-ranked gene)

# %%
top = rk.sort_values("rank").gene.iloc[0]
show("```yaml\n" + (DOS / f"{top}.yaml").read_text()[:6000] + "\n```")
