fs <- Sys.glob(file.path(commandArgs(trailingOnly = TRUE)[1], "sc-*", "scripts", "*.R"))
for (f in fs) { r <- tryCatch({ parse(file = f); "ok" }, error = function(e) conditionMessage(e)); cat(basename(dirname(dirname(f))), basename(f), r, "\n") }
