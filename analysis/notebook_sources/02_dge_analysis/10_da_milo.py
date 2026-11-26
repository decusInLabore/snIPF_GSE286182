# title: Milo neighbourhood differential abundance
# %% [markdown]
# # Milo: differential abundance of cell neighbourhoods (IPF vs Control)
#
# Milo (Dann et al. 2022, *Nat Biotechnol*; package miloR) tests differential abundance in overlapping neighbourhoods
# of the kNN graph rather than in predefined clusters, so it can find shifts **within** a cell type. The recipe follows
# the template analysis of project 690, module 10.
#
# 1. **Neighbourhoods.** A kNN graph is built on the integrated embedding chosen in the
#    [integration method scan](../01_main_analysis/06b_qc_integration_scan.htm){target="_blank"}. Neighbourhoods are
#    defined by refined sampling of index cells, and cells are counted per neighbourhood and sample.
# 2. **DA test.** `testNhoods` fits an edgeR quasi-likelihood GLM with design `~ 0 + diagnosis + dataset` and contrast
#    IPF - Control (the dataset term is dropped if the design is rank-deficient). It uses TMM normalisation and a
#    spatial FDR weighted by graph overlap.
# 3. **Annotation.** Each neighbourhood gets the majority `clusterName` of its cells, or `Mixed` if that majority is
#    below the threshold. Neighbourhoods with concordant DA are grouped with `groupNhoods`.
#
# Parameters are in `SNIPF632.design.yaml`, section `milo`.

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Use neighbourhood-level DA (Milo) next to cluster-level composition tests: it finds abundance shifts in sub-states of a cell type without fixed cluster boundaries.
# - Use the batch-corrected embedding for the graph, and model the batch or study as a covariate in the DA design.
# - Check the size of the neighbourhoods (guide: mean size > 5 x number of samples). **Geosketch caveat:** the sketch distorts cell density, so DA on the sketch is a technical test only.
#
# Further reading: [Compositional analysis (sc-best-practices)](https://www.sc-best-practices.org/conditions/compositional/){target="_blank"} · [miloR](https://github.com/MarioniLab/miloR){target="_blank"}
# :::

# %%
USE_GEOSKETCH = None    # central switch: design objects.use_geosketch / env SNIPF632_USE_GEOSKETCH
design, samples = setup_chapter("10_da_milo.ipynb")
import json, matplotlib.pyplot as plt, seaborn as sns
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH); NOTE = object_note(adata, use_gs)
P = design["milo"]                     # parameters: SNIPF632.design.yaml, section milo
CHOICE = json.loads((V2WORK / "integration_choice.json").read_text())
EMB = CHOICE["rep"] if P["embedding"] == "integration_choice" else P["embedding"]
UMAP = CHOICE["umap"] if P["umap"] == "integration_choice" else P["umap"]
if EMB not in adata.obsm:
    raise KeyError(f"{EMB} not in the object: run the integration benchmark (chapter 06) on this object first")
emb = np.asarray(adata.obsm[EMB]); D = int(P["d"] or emb.shape[1]); K, PROP = int(P["k"]), float(P["prop"])
SK, FAC, NUM, DEN, COV = P["sample"], P["factor"], P["numerator"], P["denominator"], P["covariates"]
ALPHA, MIXED, MAXLFC = float(P["spatial_fdr"]), float(P["mixed_frac"]), float(P["max_lfc_delta"])
MILO_DIR = V2WORK / "milo" / ("geosketch" if use_gs else "full"); MILO_DIR.mkdir(parents=True, exist_ok=True)
N_CPU = int(os.environ.get("SLURM_CPUS_PER_TASK", "4"))
cells = pd.DataFrame({"barcode": adata.obs_names.astype(str), "sampleName": adata.obs[SK].astype(str).values,
                      "clusterName": adata.obs["clusterName"].astype(str).values})
cells.to_csv(MILO_DIR / "milo_input_cells.csv", index=False)
pd.DataFrame(emb[:, :D], index=pd.Index(cells.barcode, name="barcode"), columns=[f"dim{i + 1}" for i in range(D)]).to_csv(MILO_DIR / "milo_input_embedding.csv", float_format="%.6g")
sheet = adata.obs[[SK, FAC] + COV].astype(str).drop_duplicates(SK).rename(columns={SK: "sampleName", FAC: "group"})
sheet.to_csv(MILO_DIR / "milo_sample_sheet.csv", index=False)
R_DIR, R_COV = str(MILO_DIR), ",".join(COV)
print(f"{NOTE} | embedding {EMB} ({D} dims) | k {K} | prop {PROP} | {sheet.shape[0]} samples | covariates {COV}")

# %% [markdown]
# ## Neighbourhoods and DA test (miloR)

# %%
%%R -i R_DIR -i K -i D -i PROP -i N_CPU -i NUM -i DEN -i R_COV -i ALPHA -i MIXED -i MAXLFC
suppressPackageStartupMessages({ library(miloR); library(SingleCellExperiment); library(BiocParallel); library(data.table)
                                 library(Matrix); library(igraph) })
set.seed(42); t0 <- Sys.time()
cells <- as.data.frame(fread(file.path(R_DIR, "milo_input_cells.csv"), sep = ",", colClasses = "character")); rownames(cells) <- cells$barcode
e <- fread(file.path(R_DIR, "milo_input_embedding.csv"), sep = ",", colClasses = list(character = 1))   # barcodes contain "|": explicit sep
bc <- e[[1]]; e[[1]] <- NULL; emb <- as.matrix(e); rownames(emb) <- bc
stopifnot(identical(rownames(emb), cells$barcode))
dummy <- sparseMatrix(i = integer(0), j = integer(0), x = numeric(0), dims = c(1L, nrow(cells)), dimnames = list("dummy_gene", cells$barcode))
milo <- Milo(SingleCellExperiment(assays = list(counts = dummy), colData = DataFrame(cells), reducedDims = list(EMB = emb)))
milo <- buildGraph(milo, k = K, d = D, reduced.dim = "EMB", BPPARAM = MulticoreParam(N_CPU))
milo <- makeNhoods(milo, prop = PROP, k = K, d = D, refined = TRUE, reduced_dims = "EMB", refinement_scheme = "reduced_dim")
milo <- countCells(milo, meta.data = as.data.frame(colData(milo)), samples = "sampleName")
milo <- buildNhoodGraph(milo)
nh_size <- colSums(nhoods(milo))
cat(sprintf("%d neighbourhoods, size median %.0f (range %d-%d); %.1f min\n", ncol(nhoods(milo)), median(nh_size), min(nh_size), max(nh_size),
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
sheet <- read.csv(file.path(R_DIR, "milo_sample_sheet.csv"), stringsAsFactors = FALSE); rownames(sheet) <- sheet$sampleName
nc <- nhoodCounts(milo); sheet <- sheet[colnames(nc), , drop = FALSE]
sheet$group <- factor(sheet$group, levels = c(DEN, NUM))
covs <- if (nzchar(R_COV)) strsplit(R_COV, ",")[[1]] else character(0)
for (cv in covs) sheet[[cv]] <- factor(sheet[[cv]])
forms <- list(as.formula(paste("~ 0 + group", paste0(if (length(covs)) " + ", paste(covs, collapse = " + ")))), ~ 0 + group)
form <- NULL
for (f in forms) { mm <- model.matrix(f, sheet); if (qr(mm)$rank == ncol(mm) && nrow(mm) > ncol(mm)) { form <- f; break } }
stopifnot(!is.null(form))
con <- sprintf("group%s - group%s", NUM, DEN)
da <- testNhoods(milo, design = form, design.df = sheet, model.contrasts = con, fdr.weighting = "graph-overlap", reduced.dim = "EMB")
da <- annotateNhoods(milo, da, coldata_col = "clusterName")
da$clusterName_majority <- da$clusterName
da$clusterName <- ifelse(da$clusterName_fraction < MIXED, "Mixed", da$clusterName)
grp <- "groupNhoods(da.fdr = ALPHA)"
g <- tryCatch(groupNhoods(milo, da, da.fdr = ALPHA, max.lfc.delta = MAXLFC), error = function(e) e)
if (inherits(g, "error") || all(is.na(g$NhoodGroup))) { g <- groupNhoods(milo, da, da.fdr = 1, max.lfc.delta = MAXLFC); grp <- "groupNhoods(da.fdr = 1) [fallback]" }
da <- g; da$DA <- ifelse(!is.na(da$SpatialFDR) & da$SpatialFDR < ALPHA, ifelse(da$logFC > 0, "up", "down"), "n.s.")
da$nhood_size <- nh_size[da$Nhood]
da$index_cell <- colnames(milo)[unlist(nhoodIndex(milo))][da$Nhood]
write.csv(da, file.path(R_DIR, "milo_da_results.csv"), row.names = FALSE)
gr <- nhoodGraph(milo)
ord <- if (!is.null(V(gr)$name)) match(V(gr)$name, colnames(nhoods(milo))) else seq_len(vcount(gr)); if (anyNA(ord)) ord <- seq_len(vcount(gr))
ed <- igraph::ends(gr, E(gr), names = FALSE)
write.csv(data.frame(from = ord[ed[, 1]], to = ord[ed[, 2]], weight = if (is.null(E(gr)$weight)) 1 else E(gr)$weight),
          file.path(R_DIR, "milo_nhood_graph_edges.csv"), row.names = FALSE)
params <- data.frame(parameter = c("cells", "samples", "k", "d", "prop", "neighbourhoods", "median_nhood_size", "mean_nhood_size",
                                   "design", "contrast", "grouping", "DA_up", "DA_down"),
                     value = c(ncol(milo), ncol(nc), K, D, PROP, ncol(nhoods(milo)), median(nh_size), round(mean(nh_size), 1),
                               paste(deparse(form), collapse = ""), con, grp, sum(da$DA == "up"), sum(da$DA == "down")))
write.csv(params, file.path(R_DIR, "milo_parameters.csv"), row.names = FALSE)
cat(sprintf("design %s | %s | DA (SpatialFDR < %s): %d up, %d down | %.1f min\n", paste(deparse(form), collapse = ""), con, ALPHA,
            sum(da$DA == "up"), sum(da$DA == "down"), as.numeric(difftime(Sys.time(), t0, units = "mins"))))

# %% [markdown]
# ## Results

# %%
show(rn_tables_init())
da = pd.read_csv(MILO_DIR / "milo_da_results.csv"); edges = pd.read_csv(MILO_DIR / "milo_nhood_graph_edges.csv")
params = pd.read_csv(MILO_DIR / "milo_parameters.csv"); show(params.to_markdown(index=False))
n_s = sheet.shape[0]
fig, ax = plt.subplots(figsize=(7, 4)); ax.hist(da.nhood_size, bins=50, color="#4066AA")
ax.axvline(5 * n_s, color="#E3001A", ls="--"); ax.set_xlabel("cells per neighbourhood"); ax.set_ylabel("neighbourhoods")
ax.set_title(f"Neighbourhood sizes (dashed: 5 x {n_s} samples)", loc="left")
fig_show(fig, "milo_nhood_size_hist", f"Distribution of neighbourhood sizes (k = {K}, prop = {PROP}, refined); dashed line: Milo guide of 5 x number of samples ({NOTE}).")

# %%
xy = pd.DataFrame(np.asarray(adata.obsm[UMAP])[:, :2], index=adata.obs_names.astype(str), columns=["x", "y"]).loc[da.index_cell.astype(str)].values
da["x"], da["y"] = xy[:, 0], xy[:, 1]; dd = da.set_index("Nhood")
CLCOL = adata.obs[["clusterName", "clusterColor"]].astype(str).drop_duplicates().set_index("clusterName")["clusterColor"].to_dict(); CLCOL["Mixed"] = "#D9D9D9"
items = []
for key, ttl in [("cluster", "majority clusterName"), ("logFC", f"log fold change {NUM} vs {DEN} (SpatialFDR < {ALPHA})")]:
    fig, ax = plt.subplots(figsize=(9, 7.5))
    e = edges[edges.weight >= edges.weight.quantile(0.5)]
    from matplotlib.collections import LineCollection
    seg = np.stack([dd.loc[e["from"].values, ["x", "y"]].values, dd.loc[e["to"].values, ["x", "y"]].values], axis=1)
    ax.add_collection(LineCollection(seg, colors="grey", linewidths=0.15, alpha=0.25, zorder=1))
    s = 4 + 40 * dd.nhood_size / dd.nhood_size.max()
    if key == "cluster":
        ax.scatter(dd.x, dd.y, s=s, c=dd.clusterName.map(CLCOL).fillna("#BEBEBE"), edgecolors="grey", linewidths=0.2, zorder=2)
    else:
        v = np.where(dd.DA != "n.s.", dd.logFC, 0); lim = max(1e-6, np.abs(v).max())
        sc_ = ax.scatter(dd.x, dd.y, s=s, c=v, cmap="RdBu_r", vmin=-lim, vmax=lim, edgecolors="grey", linewidths=0.2, zorder=2)
        plt.colorbar(sc_, ax=ax, shrink=0.6, label="logFC (n.s. = 0)")
    ax.set_xticks([]); ax.set_yticks([]); ax.set_title(f"Milo neighbourhood graph: {ttl}", loc="left")
    base = f"milo_nhood_graph_{key}"; rn_save_fig(fig, base, dpi=120); plt.close(fig)
    items.append(dict(label=ttl.split(" (")[0], base=base, text=f"Neighbourhoods at their index cell on the UMAP ({UMAP}); size = cells per neighbourhood; colour: {ttl} ({NOTE})."))
show(rn_dropdown_figures("milo_nhood_graphs", items, prompt="Colour:"))

# %%
order = da.groupby("clusterName").logFC.median().sort_values().index.tolist()
fig, ax = plt.subplots(figsize=(8, max(6, 0.25 * len(order))))
col = np.where(da.DA == "up", "#C669FF", np.where(da.DA == "down", "#3264B9", "#BBBBBB"))
yy = da.clusterName.map({c: i for i, c in enumerate(order)}).values + np.random.default_rng(0).uniform(-0.3, 0.3, len(da))
ax.scatter(da.logFC, yy, c=col, s=6, linewidths=0); ax.axvline(0, color="black", lw=0.6)
ax.set_yticks(range(len(order))); ax.set_yticklabels(order, fontsize=7); ax.set_xlabel(f"log fold change ({NUM} vs {DEN})")
ax.set_title("DA neighbourhoods per cell type", loc="left")
fig_show(fig, "milo_beeswarm", f"Log fold change of every neighbourhood by majority clusterName; purple: more abundant in {NUM}, blue: in {DEN} (SpatialFDR < {ALPHA}) ({NOTE}).", dpi=120)

# %%
fig, axs = plt.subplots(1, 3, figsize=(16, 4.5))
axs[0].scatter(da.logFC, -np.log10(da.SpatialFDR.clip(lower=1e-10)), c=col, s=5, linewidths=0); axs[0].axhline(-np.log10(ALPHA), color="#E3001A", ls="--", lw=0.7)
axs[0].set_xlabel("logFC"); axs[0].set_ylabel("-log10 SpatialFDR"); axs[0].set_title("Volcano", loc="left")
axs[1].scatter(da.logCPM, da.logFC, c=col, s=5, linewidths=0); axs[1].axhline(0, color="black", lw=0.6); axs[1].set_xlabel("logCPM"); axs[1].set_ylabel("logFC"); axs[1].set_title("MA", loc="left")
axs[2].hist(da.PValue.dropna(), bins=40, color="#707173"); axs[2].set_xlabel("P value"); axs[2].set_title("P value histogram", loc="left")
fig_show(fig, "milo_volcano_ma_phist", f"Milo DA test, {NUM} vs {DEN}: volcano, MA plot and P value distribution ({NOTE}).", dpi=120)

# %%
pc = da.groupby("clusterName").agg(n_nhoods=("Nhood", "size"), n_DA_up=("DA", lambda x: int((x == "up").sum())), n_DA_down=("DA", lambda x: int((x == "down").sum())),
                                   median_logFC=("logFC", "median"), min_SpatialFDR=("SpatialFDR", "min")).reset_index().sort_values("median_logFC")
pc.to_csv(MILO_DIR / "milo_da_per_celltype.csv", index=False)
table_show(pc, "milo_da_per_celltype", f"DA neighbourhoods per majority clusterName ({NUM} vs {DEN}, SpatialFDR < {ALPHA}; {NOTE}).")
table_show(da.drop(columns=["x", "y"]).sort_values("SpatialFDR"), "milo_da_results", f"Milo results for all neighbourhoods ({NOTE}).")
