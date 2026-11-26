# title: Literature and marker table: HAS1-high and PLIN2+ fibroblasts
# %% [markdown]
# # Literature and marker table: HAS1-high and PLIN2+ fibroblasts
#
# **Key framing.** Discrete HAS1-high and PLIN2+ fibroblasts (Habermann et al., Sci Adv 2020) are **not resolvable** in these single-nucleus data:
# HAS1 is detected in 0.05 % of fibroblast nuclei, PLIN2 is partly ambient (macrophage / AT2 origin), no nucleus passes all three evidence lines
# (0 consensus nuclei, chapter 04) and the reference HAS1-high population comes from a single donor. The project annotation
# `cta_celltypes_including_HAS1_and_PLIN2_Fibs` therefore carries **reference-programme states** (`HAS1prog_high_Fibroblast`, `PLIN2prog_high_Fibroblast`:
# top decile within fibroblasts of the nucleus-aware programme scores; analyst decision 2026-11-25), not the published cell types. Geosketch pilot.
#
# This chapter documents the literature survey that defined the expectations for the two states: the cited claims (each with a short supporting
# excerpt), the reference list and the tiered marker table used to build and check the signatures.
#
# **Excerpt verification.** For 25 of the 34 cited sources the full text was retrieved and the excerpt was checked against it. For the other **9 sources
# (19 of 78 claims)** only the bibliographic record was retrieved, so their excerpts are **not verified against the full text**; they are flagged in the column
# `excerpt_verified_fulltext` (False) and should be checked before citing: Wang 2025 (Proteomes), Niitsu 2025, Wojcik 2026, Guo 2023, Lingampally 2025b,
# Wilson 2026, Ruwisch 2026, Jin 2025, Grigorieva 2026.
#
# | tier | meaning |
# |---|---|
# | tier1 | defining or user-table marker (analyst's marker table or the original description, Habermann 2020) |
# | tier2 | marker added from further studies (independent cohort, spatial, subpleural / WT1 or lipofibroblast context) |
# | pathway | state-signature / signalling genes (e.g. NF-κB / AP-1 family), not cell-type markers |
#
# Sources (git-tracked copies in `design/`): `HAS1_PLIN2_literature_table.csv`, `HAS1_PLIN2_literature_references.csv`, `HAS1_PLIN2_fib_markers.csv`.

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Define the expected markers and programmes of a rare state from the literature before looking at the data, and record which claims rest on a single cohort or donor.
# - In single-nucleus data, check every marker for nuclear detectability and ambient contamination before using it (chapter 02).
#
# Further reading: [Annotation](https://www.sc-best-practices.org/cellular_structure/annotation.html){target="_blank"}
# :::
# %%
USE_GEOSKETCH = True   # not used here (literature tables only); kept for the house chapter template
design, samples = setup_chapter("00b_literature_and_markers.ipynb")
DES = REPO / "design"
LIT = pd.read_csv(DES / "HAS1_PLIN2_literature_table.csv")
NO_FULLTEXT = ["10.3390/proteomes13010003", "10.1002/path.6451", "10.1007/s00018-026-06256-4", "10.1038/s41467-023-40173-5", "10.1111/acel.14503",
               "10.1126/sciadv.adx9868", "10.1126/sciadv.aeb5967", "10.1186/s13046-025-03493-6", "10.3390/biom16101442"]   # full text not retrieved in the survey
LIT["excerpt_verified_fulltext"] = ~LIT.doi.isin(NO_FULLTEXT)
print(f"excerpts verified against full text: {int(LIT.excerpt_verified_fulltext.sum())} of {len(LIT)} claims; not verified: {int((~LIT.excerpt_verified_fulltext).sum())} claims from {LIT[~LIT.excerpt_verified_fulltext].doi.nunique()} sources")
REFS = pd.read_csv(DES / "HAS1_PLIN2_literature_references.csv")
MRK = pd.read_csv(DES / "HAS1_PLIN2_fib_markers.csv")
print(f"literature claims: {len(LIT)} from {LIT.source_key.nunique()} sources; references: {len(REFS)}; markers: {len(MRK)} rows, {MRK.gene.nunique()} genes")
print(LIT.groupby("subtype").size().to_string())
print(MRK.groupby(["subtype", "tier", "direction"]).size().unstack(fill_value=0).to_string())

# %% [markdown]
# ## Bottom line of the literature survey
#
# - **HAS1-high fibroblasts** were described as an IPF-restricted, subpleural, ECM-producing state in one scRNA-seq cohort (Habermann 2020). Independent support exists for
#   HAS1 / HAS2 / CXCL14 / FBN1 in IPF fibroblasts (Adams 2020) and for HAS1-high signatures near fibroblastic foci (spatial deconvolution, Eyres 2022), but re-analyses could not
#   separate them from PLIN2+ fibroblasts, and HAS1 is also a marker of subpleural (WT1+) fibroblasts.
# - **PLIN2+ fibroblasts** are a lipofibroblast-like state in the alveolar interstitium of control and fibrotic lungs; PLIN2 itself is broadly expressed by alveolar fibroblasts
#   (Valenzi 2019, Tsukui 2020), and whether PLIN2+ cells are lost from or enriched in fibroblastic foci is contested.
# - Reported programmes to test: NF-κB / AP-1 / TNF, IL-4 / IL-13, TGF-β / ECM and EMT transcription factors (HAS1-high); lipid metabolism / PPARG and AT2 support (PLIN2+).
# - Neither state had been reported in single-nucleus data from fibrotic lung. The survey therefore recommended scoring both states as **gene programmes**, not calling them from single marker genes.

# %% [markdown]
# ## Literature evidence table

# %%
show(rn_tables_init())
cols = ["subtype", "category", "finding", "system", "disease_context", "source", "doi", "pmid", "supporting_excerpt", "excerpt_verified_fulltext", "preprint_note"]
table_show(LIT[cols], "HAS1_PLIN2_literature_table", f"Literature evidence for HAS1-high and PLIN2+ fibroblasts and related states: {len(LIT)} claims from {LIT.source_key.nunique()} sources, "
           f"each with a short supporting excerpt (DOI / PMID given). excerpt_verified_fulltext = False marks the {int((~LIT.excerpt_verified_fulltext).sum())} claims whose excerpt "
           "was not checked against the full text (full text not retrieved). Preprint-derived statements are flagged.")
table_show(REFS, "HAS1_PLIN2_literature_references", f"Reference list of the literature survey ({len(REFS)} publications).")

# %% [markdown]
# ## Tiered marker table
#
# One table per subtype (drop-down). `direction` pos / neg = expected higher / lower in the state; `source_doi` gives the supporting publication or `user_marker_table`.

# %%
items = []
for st, d in MRK.groupby("subtype", sort=False):
    items.append(dict(label=st, df=d.reset_index(drop=True), base=f"HAS1_PLIN2_markers_{safe(st)}",
                      text=f"Tiered marker genes for {st} ({len(d)} genes; tier1 = defining / user table, tier2 = added from further studies, pathway = state-signature genes)."))
show(rn_dropdown_tables("marker_tables", items, prompt="Select subtype:"))
table_show(MRK, "HAS1_PLIN2_fib_markers", f"Full tiered marker table ({len(MRK)} rows, {MRK.gene.nunique()} genes, all subtypes), as stored in design/HAS1_PLIN2_fib_markers.csv.")
