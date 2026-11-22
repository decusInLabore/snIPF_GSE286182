## proportions.R - R half of sc-cell-proportion-analysis (self-contained): sccomp + propeller.
## Input: counts_long.csv (sample, cell_group, abundance, group, <covariates>) from proportions.py::count_tables.
## Requires env CMDSTAN (CmdStan folder) and optionally SCCOMP_CACHE.  source("proportions.R") then call the functions.
suppressPackageStartupMessages({ library(sccomp); library(speckle); library(limma) })

patch_instantiate <- function() {
  ## instantiate::stan_compile_model passes arguments the installed cmdstanr does not accept -> compile directly
  cmdstanr::set_cmdstan_path(Sys.getenv("CMDSTAN"))
  f <- function(model, verbose = TRUE, quiet = FALSE, pedantic = FALSE, include_paths = NULL, user_header = NULL,
                cpp_options = list(), stanc_options = list(), force_recompile = FALSE, threads = FALSE, ...) {
    cmdstanr::cmdstan_model(stan_file = model, compile = TRUE, quiet = quiet, pedantic = pedantic, include_paths = include_paths,
                            user_header = user_header, cpp_options = cpp_options, stanc_options = stanc_options,
                            force_recompile = force_recompile, ...)
    invisible()
  }
  utils::assignInNamespace("stan_compile_model", f, ns = "instantiate")
  cat("CmdStan", as.character(cmdstanr::cmdstan_version()), "| sccomp", as.character(packageVersion("sccomp")), "\n")
}

run_sccomp <- function(long_csv, out_dir, numerator, denominator, covariates = character(0), cores = 4, seed = 42, logit_fc = 0.1) {
  patch_instantiate()
  df <- read.csv(long_csv, stringsAsFactors = FALSE); df$abundance <- as.integer(df$abundance)
  df$group <- factor(df$group, levels = c(denominator, numerator)); for (cv in covariates) df[[cv]] <- factor(df[[cv]])
  fc <- as.formula(paste("~", paste(c("group", covariates), collapse = " + ")))
  draws <- file.path(out_dir, "sccomp_draws"); dir.create(draws, showWarnings = FALSE)
  args <- list(.data = df, formula_composition = fc, formula_variability = ~ group, .sample = quote(sample), .cell_group = quote(cell_group),
               .abundance = quote(abundance), bimodal_mean_variability_association = TRUE, cores = cores, mcmc_seed = seed,
               verbose = FALSE, output_directory = draws)
  if ("cache_stan_model" %in% names(formals(sccomp::sccomp_estimate)) && nzchar(Sys.getenv("SCCOMP_CACHE")))
    args$cache_stan_model <- Sys.getenv("SCCOMP_CACHE")
  set.seed(seed); est <- do.call(sccomp_estimate, args)
  fit <- tryCatch(sccomp_remove_outliers(est, cores = cores, mcmc_seed = seed, verbose = FALSE, output_directory = draws),
                  error = function(e) { message("outlier removal failed: ", conditionMessage(e)); est })
  r <- as.data.frame(sccomp_test(fit, test_composition_above_logit_fold_change = logit_fc))
  keep <- intersect(c("cell_group", "parameter", "c_lower", "c_effect", "c_upper", "c_pH0", "c_FDR", "c_n_eff", "c_R_k_hat",
                      "v_lower", "v_effect", "v_upper", "v_pH0", "v_FDR"), names(r))
  r <- r[r$parameter == paste0("group", numerator), keep, drop = FALSE]; stopifnot(nrow(r) > 0)
  write.csv(r, file.path(out_dir, "sccomp_results.csv"), row.names = FALSE)
  cat("sccomp: c_FDR < 0.05:", sum(r$c_FDR < 0.05, na.rm = TRUE), "| v_FDR < 0.05:", sum(r$v_FDR < 0.05, na.rm = TRUE), "\n"); invisible(r)
}

run_propeller <- function(long_csv, out_dir, numerator, denominator, covariates = character(0)) {
  ## propeller() has no covariates -> getTransformedProps + propeller.ttest with an explicit design (numerator first)
  df <- read.csv(long_csv, stringsAsFactors = FALSE); df <- df[df$abundance > 0, ]
  props <- speckle::getTransformedProps(clusters = rep(df$cell_group, df$abundance), sample = rep(df$sample, df$abundance), transform = "logit")
  si <- unique(df[, c("sample", "group", covariates), drop = FALSE]); rownames(si) <- si$sample; si <- si[colnames(props$Proportions), , drop = FALSE]
  si$group <- factor(si$group, levels = c(numerator, denominator)); for (cv in covariates) si[[cv]] <- factor(si[[cv]])
  des <- model.matrix(as.formula(paste("~ 0 + group", paste0(if (length(covariates)) " + ", paste(covariates, collapse = " + ")))), si)
  pr <- speckle::propeller.ttest(props, design = des, contrasts = c(1, -1, rep(0, ncol(des) - 2)), robust = TRUE, trend = FALSE, sort = TRUE)
  pr$cell_group <- rownames(pr); write.csv(pr, file.path(out_dir, "propeller_results.csv"), row.names = FALSE)
  cat("propeller design:", paste(colnames(des), collapse = ", "), "| FDR < 0.05:", sum(pr$FDR < 0.05), "\n"); invisible(pr)
}
