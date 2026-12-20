# READ-ONLY: schema of the per-project category tables (bioLOGIC). Credentials never printed.
suppressMessages({library(DBI); library(RMySQL); library(yaml)})
PROJ <- "/nemo/stp/babs/working/boeings/projects/yunemvam/brintha.selvarajah/632_snRNAseq_IPF_GSE286182"
d <- yaml::read_yaml(file.path(PROJ, "scripts/snIPF_GSE286182/design/SNIPF632.design.yaml"))$biologic
OUT <- file.path(PROJ, "workdir/08_discovery/biologic")
pw <- as.vector(read.delim(d$db_password_file, header = FALSE, sep = "\t", stringsAsFactors = FALSE)[1, 1])
con <- dbConnect(RMySQL::MySQL(), user = d$db_user, password = pw, host = d$db_host, port = as.integer(d$db_port), dbname = "sc_data"); rm(pw)
x <- dbGetQuery(con, "SELECT * FROM IPF_cat_reference_db_table LIMIT 5")
x[] <- lapply(x, function(v) substr(as.character(v), 1, 120))
write.csv(x, file.path(OUT, "cat_table_head.csv"), row.names = FALSE)
cols <- dbGetQuery(con, "SELECT table_schema, table_name, column_name FROM information_schema.columns
                        WHERE table_name LIKE '%cat_reference_db_table' AND table_name NOT LIKE '%bak%'")
write.csv(cols, file.path(OUT, "cat_table_columns.csv"), row.names = FALSE)
if ("cat_type" %in% names(x)) write.csv(dbGetQuery(con, "SELECT cat_type, COUNT(*) n FROM IPF_cat_reference_db_table GROUP BY cat_type"),
                                        file.path(OUT, "ipf_cat_types.csv"), row.names = FALSE)
dbDisconnect(con)
