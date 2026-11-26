# title: Cell-cell communication: LIANA consensus per condition
# %% [markdown]
# # Cell-cell communication: LIANA consensus per condition
#
# Ligand-receptor (LR) interactions between all cell types are scored separately in **Control** and **IPF** with
# LIANA's `rank_aggregate` (consensus of CellPhoneDB, Connectome, log2FC, NATMI, SingleCellSignalR and geometric-mean
# scores on the LIANA *consensus* LR resource). `magnitude_rank` ranks how strongly an interaction is expressed,
# `specificity_rank` how specific it is to the sender/receiver pair (smaller = stronger). This gives a descriptive map of
# communication in each condition; formal IPF-vs-Control changes are tested in the next two chapters.

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Combine several scoring methods and a curated, consensus resource, because single methods disagree.
# - Inferred interactions are hypotheses based on expression. They do not show signalling directly and need orthogonal validation.
# - Compare conditions with sample-aware approaches (DE-based or across-sample tensors), not by comparing two pooled rankings.
#
# Further reading: [Cell-cell communication (sc-best-practices)](https://www.sc-best-practices.org/mechanisms/cell_cell_communication.html){target="_blank"} · [LIANA+](https://liana-py.readthedocs.io){target="_blank"}
# :::

# %%
USE_GEOSKETCH = None    # central switch: design objects.use_geosketch / env SNIPF632_USE_GEOSKETCH
design, samples = setup_chapter("06_ccc_consensus.ipynb")
import scanpy as sc, matplotlib.pyplot as plt, seaborn as sns, liana as li
from importlib.metadata import version
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = object_note(adata, use_gs)
CCC_DIR = V2WORK / "ccc" / ("geosketch" if use_gs else "full"); CCC_DIR.mkdir(parents=True, exist_ok=True)
P = design["ccc"]                      # parameters: SNIPF632.design.yaml, section ccc
CT, DX, CONDS = P["groupby"], P["condition"], P["conditions"]
EXPR_PROP, MIN_CELLS, SIG, LAYER, RES = P["expr_prop"], P["min_cells"], P["magnitude_rank_cutoff"], P["layer"], P["resource"]
N_PERMS = 100 if DEV else P["n_perms"]
print("liana", version("liana"), "| layer", LAYER, "| resource", RES, "| expr_prop", EXPR_PROP, "| min_cells", MIN_CELLS, "| n_perms", N_PERMS)

# %%
res = []
for dx in CONDS:
    sub = adata[adata.obs[DX].astype(str) == dx].copy()
    sub.obs[CT] = sub.obs[CT].astype(str).astype("category")
    li.mt.rank_aggregate(sub, groupby=CT, resource_name=RES, expr_prop=EXPR_PROP, min_cells=MIN_CELLS,
                         use_raw=False, layer=LAYER, n_perms=N_PERMS, seed=1337, n_jobs=8, verbose=False)
    res.append(sub.uns["liana_res"].assign(condition=dx)); print(dx, sub.n_obs, "cells,", len(res[-1]), "LR x cell-pair rows")
lr = pd.concat(res, ignore_index=True)
lr.to_csv(CCC_DIR / "liana_consensus_by_condition.csv.gz", index=False)
sig = lr[lr.magnitude_rank <= SIG]

# %%
show(rn_tables_init())
cts = sorted(adata.obs[CT].astype(str).unique())
cnt = {dx: sig[sig.condition == dx].groupby(["source", "target"]).size().unstack(fill_value=0).reindex(index=cts, columns=cts, fill_value=0)
       for dx in ["Control", "IPF"]}
items = []
for k, m in [("Control", cnt["Control"]), ("IPF", cnt["IPF"]), ("IPF minus Control", cnt["IPF"] - cnt["Control"])]:
    fig, ax = plt.subplots(figsize=(11, 9.5)); diff = k.startswith("IPF minus")
    sns.heatmap(m, cmap="RdBu_r" if diff else "viridis", center=0 if diff else None, square=True, linewidths=0.2,
                cbar_kws=dict(label="interactions" + (" (difference)" if diff else ""), shrink=0.6), ax=ax)
    ax.set_xlabel("receiver (target)"); ax.set_ylabel("sender (source)"); ax.set_title(f"LR interactions with magnitude_rank <= {SIG}: {k}", loc="left")
    base = f"ccc_count_heatmap_{safe(k)}"; rn_save_fig(fig, base, dpi=110); plt.close(fig)
    items.append(dict(label=k, base=base, text=f"Number of LR interactions with magnitude_rank <= {SIG} per sender (rows) and receiver (columns), {k} ({NOTE})."))
show("### Interaction counts per cell-type pair"); show(rn_dropdown_figures("ccc_count_heatmaps", items, prompt="Condition:"))

# %%
FOCUS = [c for c in P["focus_celltypes"] if c in cts]
items = []
for dx in ["Control", "IPF"]:
    d = lr[lr.condition == dx]; fs = [c for c in FOCUS if c in set(d.source)]; ft = [c for c in FOCUS if c in set(d.target)]
    p = li.pl.dotplot(liana_res=d, colour="magnitude_rank", size="specificity_rank", inverse_colour=True,
                      inverse_size=True, source_labels=fs, target_labels=ft, top_n=25, orderby="magnitude_rank",
                      orderby_ascending=True, figure_size=(16, 9), return_fig=True)
    base = f"ccc_dotplot_{dx}"; gg_save(p, base, 16, 9, dpi=110)
    items.append(dict(label=dx, base=base, text=f"Top 25 LR interactions (by magnitude_rank) among IPF-relevant cell types in {dx}. "
                                                 f"Colour: -log10 magnitude_rank, size: -log10 specificity_rank ({NOTE})."))
show("### Top interactions among IPF-relevant cell types"); show(rn_dropdown_figures("ccc_dotplots", items, prompt="Condition:"))

# %%
key = ["source", "target", "ligand_complex", "receptor_complex"]
w = lr.pivot_table(index=key, columns="condition", values="magnitude_rank", aggfunc="first").reset_index()
w.columns.name = None
w["class"] = np.select([(w.IPF <= SIG) & ~(w.Control <= SIG), (w.Control <= SIG) & ~(w.IPF <= SIG), (w.IPF <= SIG) & (w.Control <= SIG)],
                       ["IPF only", "Control only", "both"], "neither")
w = w[w["class"] != "neither"].sort_values(["class", "IPF"]); w.to_csv(CCC_DIR / "liana_consensus_condition_comparison.csv.gz", index=False)
show(w["class"].value_counts().rename_axis("class").reset_index(name="interactions").to_markdown(index=False))
table_show(w, "ccc_condition_comparison", f"LR interactions with magnitude_rank <= {SIG} in IPF, Control or both (descriptive comparison of pooled rankings; {NOTE}).")
table_show(sig.sort_values(["condition", "magnitude_rank"]), "ccc_consensus_top", f"All LIANA consensus results with magnitude_rank <= {SIG} per condition ({NOTE}).")
