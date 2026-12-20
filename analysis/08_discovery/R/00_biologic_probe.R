# 08_discovery stage 6 probe: READ-ONLY listing of the bioLOGIC IPF project (operational project_id 94).
# Analyst consent 2026-12-20: read-only queries across all IPF entries. No writes. Credentials never printed.
suppressMessages({library(DBI); library(RMySQL); library(yaml)})
PROJ <- "/nemo/stp/babs/working/boeings/projects/yunemvam/brintha.selvarajah/632_snRNAseq_IPF_GSE286182"
d <- yaml::read_yaml(file.path(PROJ, "scripts/snIPF_GSE286182/design/SNIPF632.design.yaml"))$biologic
OUT <- file.path(PROJ, "workdir/08_discovery/biologic"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
pw <- as.vector(read.delim(d$db_password_file, header = FALSE, sep = "\t", stringsAsFactors = FALSE)[1, 1])
con <- dbConnect(RMySQL::MySQL(), user = d$db_user, password = pw, host = d$db_host, port = as.integer(d$db_port), dbname = "operational")
rm(pw)
w <- function(x, f) write.csv(x, file.path(OUT, f), row.names = FALSE)
w(dbGetQuery(con, "SHOW COLUMNS FROM experiments"), "experiments_columns.csv")
w(dbGetQuery(con, "SELECT * FROM projects WHERE id = 94"), "project_94.csv")
ex <- dbGetQuery(con, "SELECT * FROM experiments WHERE project_id = 94")
w(ex, "ipf_experiments.csv")
tb <- dbGetQuery(con, "SELECT table_schema, table_name, table_rows FROM information_schema.tables
                      WHERE table_schema NOT IN ('information_schema','mysql','performance_schema','sys')")
w(tb, "all_tables.csv")
cat("experiments:", nrow(ex), " tables:", nrow(tb), "\n")
dbDisconnect(con)
