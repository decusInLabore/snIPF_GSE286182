# title: Over-representation analysis
# %% [markdown]
# # Over-representation analysis (ORA)
#
# Re-creates the legacy chapter "Category Enrichments": the up- and down-regulated genes of every contrast are tested
# for over-representation in the MSigDB collections of chapter "Reference gene sets" (main book) with a one-sided
# hypergeometric test against all genes tested in that contrast; Benjamini-Hochberg correction per collection, gene sets
# with 10-500 genes in the universe.

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Over-representation depends on arbitrary significance cut-offs; ranking-based GSEA (next chapter) uses all genes and is usually preferred.
#
# Further reading: [Gene set enrichment and pathway analysis](https://www.sc-best-practices.org/conditions/gsea_pathway.html){target="_blank"}
# :::
# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("04_dge_ora.ipynb")
use_gs = geosketch_mode(design, USE_GEOSKETCH)
import matplotlib.pyplot as plt
from scipy.stats import hypergeom
from scipy.stats import false_discovery_control
DGE_DIR = WORK / "03_dge_analysis" / ("geosketch" if use_gs else "full"); NOTE = "geosketch, 50,000 nuclei" if use_gs else "full object"
res = pd.read_csv(DGE_DIR / "dge_results_long_annotated.csv")
cols = pd.read_csv(V2WORK / "genesets" / "collections.csv")
def read_gmt(p):
    return {l.split("\t")[0]: set(l.rstrip("\n").split("\t")[2:]) for l in open(p)}
GMT = {r.label: read_gmt(r.file) for r in cols.itertuples()}

# %%
out = []
for c, d in res.groupby("contrast"):
    uni = set(d.gene)
    for direction in ("Up", "Down"):
        hits = set(d.gene[d.DGE_Status == direction])
        if len(hits) < 5: continue
        for coll, sets in GMT.items():
            rows = []
            for n, gs in sets.items():
                g = gs & uni
                if not (10 <= len(g) <= 500): continue
                k = len(g & hits)
                if k == 0: continue
                p = hypergeom.sf(k - 1, len(uni), len(g), len(hits))
                rows.append(dict(contrast=c, direction=direction, collection=coll, gene_set=n, set_size=len(g), overlap=k,
                                 n_de=len(hits), fold_enrichment=(k / len(hits)) / (len(g) / len(uni)), pval=p,
                                 genes=",".join(sorted(g & hits))))
            if rows:
                r_ = pd.DataFrame(rows); r_["padj"] = false_discovery_control(r_.pval.values); out.append(r_)
ora = pd.concat(out) if out else pd.DataFrame(columns=["contrast", "direction", "collection", "gene_set", "padj"])
ora.to_csv(DGE_DIR / "ora_results.csv", index=False)
sig = ora[ora.padj < 0.05].sort_values(["contrast", "direction", "padj"]); print(len(sig), "significant gene sets")

# %%
show(rn_tables_init())
table_show(sig, "ora_significant", f"Significantly over-represented gene sets (padj < 0.05) per contrast and direction ({NOTE} patient-level pseudobulk).")
items = []
for (c, dr), d in sig[sig.collection == "Hallmark Signatures"].groupby(["contrast", "direction"]):
    d = d.nsmallest(15, "padj").iloc[::-1]
    fig, ax = plt.subplots(figsize=(7, 0.35 * len(d) + 1.5))
    ax.barh(d.gene_set.str.replace("HALLMARK_", ""), -np.log10(d.padj), color="#B2182B" if dr == "Up" else "#2166AC")
    ax.set_xlabel("-log10 padj"); ax.set_title(f"{c.replace('DGE_', '')}: {dr} genes, Hallmarks", loc="left"); ax.tick_params(axis="y", labelsize=7)
    base = f"ora_hallmark_{safe(c)}_{dr}"; rn_save_fig(fig, base); plt.close(fig)
    items.append(dict(label=f"{c.replace('DGE_', '')} - {dr}", base=base, text=f"Top over-represented Hallmark gene sets for the {dr.lower()}-regulated genes of {c}."))
show(rn_dropdown_figures("ora_hallmarks", items, prompt="Contrast - direction:")) if items else show("_No significant Hallmark gene sets at this depth._")
