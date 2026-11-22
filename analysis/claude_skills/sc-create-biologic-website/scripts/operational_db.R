## operational_db.R - BioLOGIC project rows in the `operational` database (skill sc-create-biologic-website).
## Self-contained: DBI, RMySQL, jsonlite. Tables: experiments (experiment_code = project id), settings (website settings
## JSON), reports (Report section text; old text kept in report_revisions), permissions (users with access).
##   source("scripts/operational_db.R"); P <- yaml::read_yaml("params.yaml")$website
##   backup_project(P, out_dir)                    # rows -> json/rds + data tables -> <table>_bak<stamp> (ALWAYS first)
##   set_project_rows(P, "settings.json", report_html)   # update an existing project or create a new one
suppressMessages({library(DBI); library(RMySQL); library(jsonlite)})

.con <- function(P, db) {
  pw <- as.vector(read.delim(P$db_password_file, header = FALSE, sep = "\t", stringsAsFactors = FALSE)[1, 1])
  con <- dbConnect(RMySQL::MySQL(), user = P$db_user, password = pw, host = P$db_host, port = as.integer(P$db_port), dbname = db)
  dbExecute(con, "SET NAMES utf8"); con
}
.stamp <- function(P) if (is.null(P$backup_stamp)) format(Sys.Date(), "%Y%m%d") else P$backup_stamp

backup_project <- function(P, out_dir, tables = c("PCA", "sc_rna_seq_table", "cat_reference_db_table", "geneID_tb", "gene_expr_tb")) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE); st <- .stamp(P)
  op <- .con(P, "operational"); on.exit(dbDisconnect(op), add = TRUE)
  q <- function(x) as.character(dbQuoteString(op, x))
  e <- dbGetQuery(op, sprintf("SELECT * FROM experiments WHERE experiment_code = %s", q(P$project_id)))
  if (nrow(e) == 0) { message("no existing project ", P$project_id, " - nothing to back up"); return(invisible(NULL)) }
  rows <- list(experiments = e,
    settings = dbGetQuery(op, sprintf("SELECT * FROM settings WHERE experiment_code = %s", q(P$project_id))),
    reports = dbGetQuery(op, sprintf("SELECT * FROM reports WHERE experiment_id = %d", e$id)),
    permissions = dbGetQuery(op, sprintf("SELECT * FROM permissions WHERE authable_type = 'experiments' AND authable_id = %d", e$id)))
  if (nrow(rows$reports)) rows$report_revisions <- dbGetQuery(op, sprintf("SELECT * FROM report_revisions WHERE report_id IN (%s)", paste(rows$reports$id, collapse = ",")))
  for (n in names(rows)) {
    saveRDS(rows[[n]], file.path(out_dir, paste0("operational_", n, ".rds")))
    writeLines(toJSON(rows[[n]], dataframe = "rows", auto_unbox = TRUE, digits = NA, na = "null"), file.path(out_dir, paste0("operational_", n, ".json")))
  }
  db <- fromJSON(rows$settings$experiment_settings[1])$data_db_name
  dc <- .con(P, db); on.exit(dbDisconnect(dc), add = TRUE)
  log <- data.frame()
  for (t in paste0(P$project_id, "_", tables)) {
    if (!dbExistsTable(dc, t)) next
    b <- paste0(t, "_bak", st)
    if (dbExistsTable(dc, b)) { message(b, " exists - kept"); next }
    dbExecute(dc, sprintf("CREATE TABLE `%s` LIKE `%s`", b, t)); dbExecute(dc, sprintf("INSERT INTO `%s` SELECT * FROM `%s`", b, t))
    n0 <- dbGetQuery(dc, sprintf("SELECT COUNT(*) n FROM `%s`", t))$n; n1 <- dbGetQuery(dc, sprintf("SELECT COUNT(*) n FROM `%s`", b))$n
    stopifnot(n0 == n1); log <- rbind(log, data.frame(db = db, table = t, backup = b, rows = n0))
  }
  write.csv(log, file.path(out_dir, "data_table_backups.csv"), row.names = FALSE); print(log)
  invisible(rows)
}

## existing project: settings JSON, experiment name/question/description and report replaced (old report -> revision);
## new project: experiments + settings + reports rows inserted, permissions copied from P$copy_permissions_from.
set_project_rows <- function(P, settings_json, report_html) {
  op <- .con(P, "operational"); on.exit(dbDisconnect(op))
  q <- function(x) as.character(dbQuoteString(op, if (is.null(x)) "" else x))
  js <- paste(readLines(settings_json, warn = FALSE), collapse = ""); stopifnot(validate(js))
  e <- dbGetQuery(op, sprintf("SELECT id FROM experiments WHERE experiment_code = %s", q(P$project_id)))
  dbBegin(op)
  res <- tryCatch({
    if (nrow(e) == 1) {
      eid <- e$id
      dbExecute(op, sprintf("UPDATE experiments SET name = %s, main_question = %s, description = %s, updated_at = NOW() WHERE id = %d",
                            q(P$title), q(P$main_question), q(P$description), eid))
      dbExecute(op, sprintf("UPDATE settings SET experiment_settings = %s, updated_at = NOW() WHERE experiment_code = %s", q(js), q(P$project_id)))
      rp <- dbGetQuery(op, sprintf("SELECT id, content FROM reports WHERE experiment_id = %d", eid))
      if (nrow(rp) == 0) {
        dbExecute(op, sprintf("INSERT INTO reports (experiment_id, content, created_at, updated_at) VALUES (%d, %s, NOW(), NOW())", eid, q(report_html)))
      } else if (rp$content[1] != report_html) {
        dbExecute(op, sprintf("INSERT INTO report_revisions (report_id, content, created_at, updated_at) VALUES (%d, %s, NOW(), NOW())", rp$id[1], q(rp$content[1])))
        dbExecute(op, sprintf("UPDATE reports SET content = %s, updated_at = NOW() WHERE id = %d", q(report_html), rp$id[1]))
      }
    } else {
      stopifnot(!is.null(P$operational_project_id))
      dbExecute(op, sprintf("INSERT INTO experiments (name, project_id, experiment_code, main_question, description, lab, lead_scientist, created_at, updated_at) VALUES (%s, %d, %s, %s, %s, %s, %s, NOW(), NOW())",
        q(P$title), as.integer(P$operational_project_id), q(P$project_id), q(P$main_question), q(P$description), q(P$lab_name), q(P$lead_scientist)))
      eid <- dbGetQuery(op, "SELECT LAST_INSERT_ID() id")$id
      dbExecute(op, sprintf("INSERT INTO settings (experiment_code, experiment_settings, created_at, updated_at) VALUES (%s, %s, NOW(), NOW())", q(P$project_id), q(js)))
      dbExecute(op, sprintf("INSERT INTO reports (experiment_id, content, created_at, updated_at) VALUES (%d, %s, NOW(), NOW())", eid, q(report_html)))
      if (!is.null(P$copy_permissions_from)) {
        src <- dbGetQuery(op, sprintf("SELECT id FROM experiments WHERE experiment_code = %s", q(P$copy_permissions_from)))$id
        dbExecute(op, sprintf("INSERT INTO permissions (user_id, authable_id, authable_type, type, created_at, updated_at) SELECT user_id, %d, 'experiments', type, NOW(), NOW() FROM permissions WHERE authable_type = 'experiments' AND authable_id = %d", eid, src))
      }
    }
    dbCommit(op); eid
  }, error = function(err) { dbRollback(op); stop("rolled back: ", conditionMessage(err)) })
  ## read back
  s <- fromJSON(dbGetQuery(op, sprintf("SELECT experiment_settings FROM settings WHERE experiment_code = %s", q(P$project_id)))$experiment_settings)
  print(dbGetQuery(op, sprintf("SELECT id, name, experiment_code, updated_at FROM experiments WHERE id = %d", res)))
  print(s[c("data_db_name", "rnaseq_db_table", "pca")])
  print(dbGetQuery(op, sprintf("SELECT COUNT(*) n_permissions FROM permissions WHERE authable_type = 'experiments' AND authable_id = %d", res)))
  invisible(res)
}
