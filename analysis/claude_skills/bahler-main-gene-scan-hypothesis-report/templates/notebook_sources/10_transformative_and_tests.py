# title: What would change, and what would decide it
# %% [markdown]
# # What would change if an explanation were true, and which data could decide it
#
# Two questions for the explanations still standing after chapter 09.
#
# **1. Transformative potential, not novelty.** "Novelty only measures how different a suggestion is from existing knowledge … the more important question is about transformative potential. What would change in biology if the hypothesis were true?" (van der Schaar, *Nature* 660, 643-645, 2026).
# For the favoured and alive explanations of the top genes, consequences are stated in three classes:
#
# - *reinterpret*: a published finding would read differently;
# - *other_systems*: the same behaviour is predicted elsewhere;
# - *contradicts*: a standard assumption would fail.
#
# Every consequence cites a paper and a **verbatim quote**. The quote is checked by plain string match against the cached Europe PMC title and abstract. A consequence whose quote is not found is rejected and listed in the ledger (chapter 11). There is deliberately **no score**.
#
# **2. Experiments that discriminate.** Three public cohorts were already re-tested in chapter 09b (GSE136831, GSE135893, GSE128033, from project 578's object). Explanations that are *still* alive after those re-tests get tier-2 proposals from the remaining catalogue: public datasets whose design separates the rivals (whole-cell scRNA-seq against ambient RNA, finer labels against composition, more donors against single-donor effects, independent cohorts for everything else). Each comes with what each rival predicts there. **These are proposals; the analyst decides which, if any, are worth pursuing.**
#
# Libraries: `bahler-transformative-potential/scripts/literature.py`, `bahler-discriminating-tests/scripts/test_design.py`.

# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("10_transformative_and_tests.ipynb")
import yaml
SK = Path.cwd().parent / "claude_skills"
sys.path.insert(0, str(SK / "bahler-main-gene-scan-hypothesis-report" / "scripts")); import bahler_params as bp
bp.add_module_paths(SK)
import json
import literature as lit, test_design as td
use_gs = geosketch_mode(design, USE_GEOSKETCH); MODE = "geosketch" if use_gs else "full"
NOTE = "geosketch, 50,000 nuclei" if use_gs else "full object"
P = bp.load(ROOT / "scripts/snIPF_GSE286182/design/SNIPF632.bahler_hypothesis_scan.yaml", ROOT, MODE)
OUT, SH = P["output"]["workdir"], P["output"]["shared"]
bt = pd.read_csv(OUT / "board.tsv", sep="\t", keep_default_na=False)
LITC = SH / "europepmc"
print(NOTE, f"| board: {bt.gene.nunique()} genes, {len(bt)} explanations ({bt.status.value_counts().to_dict()})")

# %% [markdown]
# ## Literature cache (Europe PMC)

# %%
q = lit.fetch(sorted(bt.gene.unique()), P["literature"]["europepmc_contexts"], LITC, P["literature"]["max_records_per_query"])
q.to_csv(OUT / "literature_queries.tsv", sep="\t", index=False)
dg = lit.digest(sorted(bt.gene.unique()), LITC, per_gene=8)   # reading list for the drafting step (gene named as a whole word)
(OUT / "literature_digest.json").write_text(json.dumps(dg, indent=1, ensure_ascii=False))
print("reading list for drafting:", {g: len(v) for g, v in dg.items()})
per = q.pivot_table(index="gene", columns="context", values="n_records", aggfunc="sum").fillna(0).astype(int)
table_show(per.reset_index(), "literature_counts", "Europe PMC records per board gene, overall and together with each context term (cached titles and abstracts; capped at the query page size).", init=True)

# %% [markdown]
# ## Transformative potential: verified consequences only

# %%
sf = OUT / "transformative_statements.yaml"
if sf.exists():
    stm = yaml.safe_load(sf.read_text()) or []
    V = lit.verify(stm, LITC); V.to_csv(OUT / "transformative_verification.tsv", sep="\t", index=False)
    ok = V[V.verified]
    print(f"{len(V)} drafted consequences, {len(ok)} with a verbatim-verified quote, {len(V) - len(ok)} rejected (ledger)")
    if len(ok):
        ok = ok.assign(link=[f"[{p}](https://europepmc.org/article/MED/{p})" for p in ok.pmid])
        table_show(ok[["gene", "consequence_class", "text", "quote", "link", "year", "read"]], "transformative_verified",
                   "Consequences if the explanation were true, each with a verbatim quote verified against the cached abstract (tier published for the quote; the consequence itself stays proposed).")
else:
    print("no transformative_statements.yaml: section empty in this run")

# %% [markdown]
# ## Proposed discriminating tests in public data (tier 2)

# %%
cat = td.load_catalogue(SK / "bahler-discriminating-tests" / "data" / "public_datasets.yaml")
pcf = OUT / "tier2_per_cohort.tsv"
TESTED = sorted(pd.read_csv(pcf, sep="\t").cohort.unique()) if pcf.exists() and pcf.stat().st_size > 1 else []
print("already re-tested in chapter 09b:", TESTED)
T2 = td.propose(bt, cat, exclude_accession=P["dataset"]["id"], tested=TESTED)
T2.to_csv(OUT / "tier2_proposals.tsv", sep="\t", index=False)
print(f"{bt.status.eq('alive').sum()} explanations still alive -> {len(T2)} dataset proposals over {T2.dataset.nunique() if len(T2) else 0} datasets")
if len(T2):
    agg = T2.groupby(["dataset", "dataset_label", "property_used"]).agg(n_explanations=("explanation", "nunique"), genes=("gene", lambda s: ", ".join(sorted(set(s))))).reset_index()
    table_show(agg.sort_values("n_explanations", ascending=False), "tier2_datasets", "Public datasets not yet used that could separate the explanations still open after chapter 09b, with the dataset property used and the genes concerned (proposals for the analyst; accessions to be confirmed before any download).")
    table_show(T2[["gene", "explanation", "kind", "dataset", "property_used", "what_rivals_predict"]], "tier2_proposals", "Every tier-2 proposal with what each rival predicts in that dataset.")
