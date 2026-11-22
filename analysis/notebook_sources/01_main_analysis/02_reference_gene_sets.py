# title: Reference gene sets
# %% [markdown]
# # Reference gene sets
#
# The legacy analysis loaded reference gene sets from the BABS reference database (MSigDB hallmarks, canonical pathways,
# GO, immunologic and cell-type signatures, TRANSFAC/JASPAR, LINCS). V2 retrieves the MSigDB collections with the R
# package **msigdbr** and writes them as GMT files (`workdir/analysis/genesets/`) for the enrichment chapters.
# Database-only collections (TRANSFAC/JASPAR, protein complexes, LINCS, CIBERSORT) are not available offline and are
# not used. Cell-cycle genes (Tirosh et al. 2016, updated 2019) come from Seurat (`cc.genes.updated.2019`).

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Curated collections (MSigDB Hallmarks, Reactome/KEGG, GO) are the usual basis for enrichment; small, non-redundant collections such as the Hallmarks are easiest to interpret.
#
# Further reading: [Gene set enrichment and pathway analysis](https://www.sc-best-practices.org/conditions/gsea_pathway.html){target="_blank"}
# :::
# %%
design, samples = setup_chapter("02_reference_gene_sets.ipynb")
GS_DIR = V2WORK / "genesets"; GS_DIR.mkdir(exist_ok=True)
sets = pd.DataFrame(design["reference_gene_sets"]); sets["file"] = [str(GS_DIR / f"{safe(l)}.gmt") for l in sets["label"]]
sets.to_csv(GS_DIR / "collections.csv", index=False); sets

# %%
GS_DIR_str = str(GS_DIR)  # rpy2 converts str, not pathlib.Path

# %%
%%R -i GS_DIR_str
suppressMessages({library(msigdbr); library(Seurat)})
gs_dir <- as.character(GS_DIR_str)
sets <- read.csv(file.path(gs_dir, "collections.csv"))
cat("msigdbr", as.character(packageVersion("msigdbr")), "\n")
summ <- list()
for (i in seq_len(nrow(sets))) {
  parts <- strsplit(sets$msigdb[i], ":")[[1]]
  coll <- parts[1]; sub <- if (length(parts) > 1) paste(parts[-1], collapse = ":") else NULL
  df <- if (is.null(sub)) msigdbr(species = "Homo sapiens", collection = coll) else
        msigdbr(species = "Homo sapiens", collection = coll, subcollection = sub)
  if (nrow(df) == 0) stop("empty collection ", sets$msigdb[i])
  gl <- split(df$gene_symbol, df$gs_name)
  con <- file(sets$file[i], "w")
  for (n in names(gl)) writeLines(paste(c(n, sets$msigdb[i], unique(gl[[n]])), collapse = "\t"), con)
  close(con)
  summ[[i]] <- data.frame(label = sets$label[i], msigdb = sets$msigdb[i], n_sets = length(gl),
                          median_size = median(lengths(gl)), n_genes = length(unique(df$gene_symbol)))
}
write.csv(do.call(rbind, summ), file.path(gs_dir, "collections_summary.csv"), row.names = FALSE)
cc <- Seurat::cc.genes.updated.2019
write.csv(data.frame(gene = c(cc$s.genes, cc$g2m.genes), phase = c(rep("S", length(cc$s.genes)), rep("G2M", length(cc$g2m.genes)))),
          file.path(gs_dir, "cell_cycle_genes_tirosh2019.csv"), row.names = FALSE)
cat("written", nrow(sets), "GMT files\n")

# %%
summ = pd.read_csv(GS_DIR / "collections_summary.csv")
show(rn_tables_init())
table_show(summ, "gene_set_collections", "MSigDB collections retrieved with msigdbr (Homo sapiens): number of gene sets, "
           "median gene set size and number of distinct genes. GMT files in <code>workdir/analysis/genesets/</code>.")
cc = pd.read_csv(GS_DIR / "cell_cycle_genes_tirosh2019.csv")
table_show(cc, "cell_cycle_genes", f"Cell-cycle marker genes (Seurat cc.genes.updated.2019): {int((cc.phase=='S').sum())} S-phase "
           f"and {int((cc.phase=='G2M').sum())} G2/M genes.")
