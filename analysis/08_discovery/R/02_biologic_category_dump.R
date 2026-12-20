# 08_discovery stage 6 (discovery-biologic-category-resonance input). READ-ONLY dump of curated gene categories from
# bioLOGIC reference_categories_db_new: every *_lab_categories table (all labs, analyst consent 2026-12-20) plus
# panglaodb_gene_signatures, mysigdb_sc_sig and UK_Biobank_GWAS. Credentials never printed.
suppressMessages({library(DBI); library(RMySQL); library(yaml)})
PROJ <- "/nemo/stp/babs/working/boeings/projects/yunemvam/brintha.selvarajah/632_snRNAseq_IPF_GSE286182"
d <- yaml::read_yaml(file.path(PROJ, "scripts/snIPF_GSE286182/design/SNIPF632.design.yaml"))$biologic
OUT <- file.path(PROJ, "workdir/08_discovery/biologic")
pw <- as.vector(read.delim(d$db_password_file, header = FALSE, sep = "\t", stringsAsFactors = FALSE)[1, 1])
con <- dbConnect(RMySQL::MySQL(), user = d$db_user, password = pw, host = d$db_host, port = as.integer(d$db_port),
                 dbname = "reference_categories_db_new"); rm(pw)
tabs <- dbListTables(con)
tabs <- c(grep("_lab_categories$", tabs, value = TRUE), intersect(c("panglaodb_gene_signatures", "mysigdb_sc_sig", "UK_Biobank_GWAS"), tabs))
res <- list(); cols_seen <- list()
for (t in tabs) {
  cn <- dbListFields(con, t); cols_seen[[t]] <- paste(cn, collapse = ";")
  gc <- intersect(c("hgnc_symbol", "gene_symbol", "genes", "mgi_symbol"), cn)[1]
  if (is.na(gc) || !all(c("cat_id", "cat_name") %in% cn)) next
  extra <- intersect(c("cat_type", "data_source", "cat_group", "lab"), cn)
  x <- dbGetQuery(con, sprintf("SELECT cat_id, cat_name, %s %s FROM `%s`", paste0("`", gc, "` AS genes"),
                                if (length(extra)) paste0(",", paste0("`", extra, "`", collapse = ",")) else "", t))
  if (!nrow(x)) next
  x$source_table <- t; x$gene_col <- gc
  res[[t]] <- x[, intersect(c("source_table", "gene_col", "cat_id", "cat_name", "cat_type", "data_source", "genes"), names(x))]
}
dbDisconnect(con)
all <- do.call(rbind, lapply(res, function(z) { for (k in c("cat_type", "data_source")) if (!k %in% names(z)) z[[k]] <- NA; z[, c("source_table","gene_col","cat_id","cat_name","cat_type","data_source","genes")] }))
write.table(all, file.path(OUT, "categories_long.tsv"), sep = "\t", row.names = FALSE, quote = TRUE)
writeLines(paste(names(cols_seen), unlist(cols_seen), sep = "\t"), file.path(OUT, "category_table_columns.txt"))
cat("tables:", length(res), " categories:", nrow(all), "\n")
