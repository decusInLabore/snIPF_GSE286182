## run_metaflux_sample.R - one METAFlux community model for one sample (one Slurm array task on the HPC cluster)
##   Rscript run_metaflux_sample.R <run_dir> <task index | sample name> [n_bootstrap override -> writes to smoke/]
## run_dir written by prepare_inputs.py (inputs/<sample>/, samples.csv, run_params.json).
## Env: METAFLUX_RENV = project dir with the renv (default: cwd); METAFLUX_TOOLS = path of metaflux_tools.R.
args <- commandArgs(trailingOnly = TRUE)
renv_dir <- Sys.getenv("METAFLUX_RENV", normalizePath("."))
if (file.exists(file.path(renv_dir, "renv.lock"))) renv::load(renv_dir)
tools <- Sys.getenv("METAFLUX_TOOLS", file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "metaflux_tools.R"))
source(tools)
run_dir <- args[1]; key <- args[2]
p <- jsonlite::read_json(file.path(run_dir, "run_params.json"))
s <- read.csv(file.path(run_dir, "samples.csv"))
sample <- if (grepl("^[0-9]+$", key)) s$sample[as.integer(key)] else key
nb <- if (length(args) >= 3) as.integer(args[3]) else p$n_bootstrap
out <- file.path(run_dir, if (length(args) >= 3) "smoke" else "samples", sample)
## resumable: a finished sample is skipped, so whole ranges can be resubmitted after timeouts
if (file.exists(file.path(out, "run_info.json")) && length(args) < 3) { cat("done already:", sample, "\n"); quit(save = "no") }
run_sample(sample, file.path(run_dir, "inputs", sample), out, medium = p$medium, n_boot = nb, seed = p$seed)
