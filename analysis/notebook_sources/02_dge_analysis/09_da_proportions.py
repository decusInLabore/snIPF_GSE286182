# title: Differential cell-type proportions
# %% [markdown]
# # Differential cell-type proportions (IPF vs Control)
#
# Cell numbers per sample (`sampleName`) and cell type (`clusterName`) are compared between IPF and Control. Three
# complementary methods are used, adjusting for the dataset (study) where the method allows it. The recipe follows the
# template analysis of project 690, module 06.
#
# 1. **sccomp** (primary; Mangiola et al. 2023, *PNAS*): a Bayesian sum-constrained beta-binomial model. It tests
#    differential composition **and** differential variability, removes outliers, and needs no reference cell type.
# 2. **propeller** (speckle; Phipson et al. 2022, *Bioinformatics*): logit-transformed proportions with a limma
#    moderated t-test. Here it is fitted with an explicit design `~ 0 + group + dataset` (`propeller.ttest`).
# 3. **scCODA** (pertpy; Büttner et al. 2021, *Nat Commun*): a Bayesian Dirichlet-multinomial model with a reference
#    cell type, which is selected automatically and reported.
#
# A positive effect means a higher proportion in IPF. Parameters are in `SNIPF632.design.yaml`, section `da_proportions`.

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Proportions are compositional: when one cell type expands, all others shrink. Use compositional models (sccomp, scCODA), and treat the sample as the unit.
# - Report how robust results are across methods, and adjust for study or batch where the design allows.
# - **Geosketch caveat:** the sketch over-samples rare cell states, so proportions on the sketch are not the true composition. This run tests the pipeline; interpret the full-data run.
#
# Further reading: [Compositional analysis (sc-best-practices)](https://www.sc-best-practices.org/conditions/compositional/){target="_blank"} · [sccomp](https://github.com/MangiolaLaboratory/sccomp){target="_blank"}
# :::

# %%
USE_GEOSKETCH = None    # central switch: design objects.use_geosketch / env SNIPF632_USE_GEOSKETCH
design, samples = setup_chapter("09_da_proportions.ipynb")
import anndata as ad, matplotlib.pyplot as plt, seaborn as sns
from importlib.metadata import version
use_gs = geosketch_mode(design, USE_GEOSKETCH)
full_p, sk_p = object_paths(design, ROOT)
_a = ad.read_h5ad(sk_p if use_gs else full_p, backed="r"); obs = _a.obs.copy(); N_CELLS = _a.n_obs; _a.file.close(); del _a
NOTE = f"geosketch, {N_CELLS:,} cells" if use_gs else f"full object, {N_CELLS:,} cells"
P = design["da_proportions"]           # parameters: SNIPF632.design.yaml, section da_proportions
SK, CT, FAC, NUM, DEN, COV = P["sample"], P["celltype"], P["factor"], P["numerator"], P["denominator"], P["covariates"]
FDR, SEED = P["fdr"], P["seed"]
SCCODA_SAMPLES, SCCODA_WARMUP = (2000, 500) if DEV else (P["sccoda_samples"], P["sccoda_warmup"])
DA_DIR = V2WORK / "da_proportions" / ("geosketch" if use_gs else "full"); DA_DIR.mkdir(parents=True, exist_ok=True)
N_CORES = int(os.environ.get("SLURM_CPUS_PER_TASK", "4"))
print(f"input: {NOTE} | {NUM} vs {DEN} | covariates {COV} | scCODA {SCCODA_SAMPLES}+{SCCODA_WARMUP}")

# %% [markdown]
# ## Cells per sample and cell type

# %%
show(rn_tables_init())
obs[SK] = obs[SK].astype(str); obs[CT] = obs[CT].astype(str)
CLUSTERS = list(obs[CT].value_counts().index)
CLCOL = obs[[CT, "clusterColor"]].astype(str).drop_duplicates().set_index(CT)["clusterColor"].to_dict()
GRPCOL = {"Control": "#3264B9", "IPF": "#C669FF"}
smp = obs.groupby(SK, observed=True).agg(group=(FAC, "first"), dataset=(COV[0], "first"), sampleColor=("sampleColor", "first"),
                                          cells=(CT, "size")).reset_index()
smp["group"] = smp.group.astype(str); smp["dataset"] = smp.dataset.astype(str)
smp = smp.sort_values(["group", "dataset", SK]).reset_index(drop=True)
COUNTS = pd.crosstab(obs[SK], obs[CT]).reindex(index=smp[SK], columns=CLUSTERS, fill_value=0)
PROPS = COUNTS.div(COUNTS.sum(1), axis=0)
long = COUNTS.rename_axis("sample").reset_index().melt(id_vars="sample", var_name="cell_group", value_name="abundance")
long = long.merge(smp.rename(columns={SK: "sample"})[["sample", "group", "dataset"]], on="sample")
LONG_CSV = str(DA_DIR / "counts_long.csv"); long.to_csv(LONG_CSV, index=False)
show(smp.groupby(["dataset", "group"]).size().unstack(fill_value=0).to_markdown())
table_show(smp, "da_sample_table", f"Samples with group, dataset and number of cells ({NOTE}).")
table_show(COUNTS.reset_index(), "da_counts_sample_x_celltype", f"Cells per sample and cell type ({NOTE}).")

# %%
ns = len(smp)
fig = plt.figure(figsize=(max(10, 0.16 * ns + 5), 6.5)); gsp = fig.add_gridspec(4, 1, height_ratios=[12, 0.6, 0.6, 0.6], hspace=0.08)
ax = fig.add_subplot(gsp[0]); bottom = np.zeros(ns)
for k in CLUSTERS:
    v = 100 * PROPS[k].values; ax.bar(range(ns), v, bottom=bottom, color=CLCOL.get(k, "#BEBEBE"), width=0.9, linewidth=0, label=k); bottom += v
ax.set_xlim(-0.6, ns - 0.4); ax.set_ylim(0, 100); ax.set_ylabel("% of cells per sample"); ax.set_xticks([])
ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False, fontsize=6, ncol=2)
dscol = categorical_colors(sorted(smp.dataset.unique()))
for r, (lab, cols) in enumerate([("sample", smp.sampleColor.tolist()), ("group", smp.group.map(GRPCOL).tolist()),
                                  ("dataset", smp.dataset.map(dscol).tolist())], start=1):
    a = fig.add_subplot(gsp[r]); a.bar(range(ns), [1] * ns, color=cols, width=1.0, linewidth=0); a.set_xlim(-0.6, ns - 0.4)
    a.set_yticks([0.5]); a.set_yticklabels([lab]); a.set_ylim(0, 1); a.set_xticks([]); [sp_.set_visible(False) for sp_ in a.spines.values()]
fig_show(fig, "da_proportions_stacked_bar", f"Cell-type proportions per sample; strips: sample colour, group (Control blue, IPF purple) and dataset ({NOTE}).", dpi=120)

# %%
fig, ax = plt.subplots(figsize=(max(10, 0.32 * len(CLUSTERS)), 4.8)); rng = np.random.default_rng(SEED)
for lab, dx in [(NUM, -0.18), (DEN, 0.18)]:
    ss = smp.loc[smp.group == lab, SK]
    for i, k in enumerate(CLUSTERS):
        v = np.where(PROPS.loc[ss, k].values > 0, 100 * PROPS.loc[ss, k].values, 1e-3)
        ax.scatter(i + dx + rng.uniform(-0.06, 0.06, len(v)), v, s=9, color=GRPCOL[lab], edgecolors="black", linewidths=0.2,
                   label=f"{lab} (n={len(ss)})" if i == 0 else None, zorder=3)
        ax.hlines(np.mean(v), i + dx - 0.13, i + dx + 0.13, color="black", lw=1, zorder=4)
ax.set_yscale("log"); ax.set_ylabel("% of cells per sample (log; 0 at 0.001)"); ax.set_xticks(range(len(CLUSTERS)))
ax.set_xticklabels(CLUSTERS, rotation=70, ha="right", fontsize=7); ax.legend(frameon=False)
fig_show(fig, "da_strip_per_celltype", f"Proportion of each cell type per sample, {NUM} vs {DEN}; bar = group mean ({NOTE}).", dpi=120)

# %% [markdown]
# ## sccomp (composition and variability)
#
# `sccomp_estimate(formula_composition = ~ group + dataset, formula_variability = ~ group)`, then
# `sccomp_remove_outliers()` and `sccomp_test()`. `c_*` = differential composition, `v_*` = differential variability;
# `c_FDR` / `v_FDR` are posterior false-discovery rates.

# %%
R_DA, R_COV = str(DA_DIR), ",".join(["dataset"] if COV else [])
R_LOGITFC = float(P["sccomp_test_logit_fc"])

# %%
%%R -i LONG_CSV -i R_DA -i N_CORES -i SEED -i NUM -i DEN -i R_COV -i R_LOGITFC
suppressPackageStartupMessages({ library(sccomp); library(speckle); library(limma) })
cmdstanr::set_cmdstan_path(Sys.getenv("CMDSTAN"))
new_stan_compile_model <- function(model, verbose = TRUE, quiet = FALSE, pedantic = FALSE, include_paths = NULL,
                                   user_header = NULL, cpp_options = list(), stanc_options = list(),
                                   force_recompile = FALSE, threads = FALSE, ...) {
    cmdstanr::cmdstan_model(stan_file = model, compile = TRUE, quiet = quiet, pedantic = pedantic, include_paths = include_paths,
                            user_header = user_header, cpp_options = cpp_options, stanc_options = stanc_options,
                            force_recompile = force_recompile, ...)
    invisible()
}
utils::assignInNamespace("stan_compile_model", new_stan_compile_model, ns = "instantiate")   # template 690: instantiate patch
cat("CmdStan", as.character(cmdstanr::cmdstan_version()), "| sccomp", as.character(packageVersion("sccomp")),
    "| speckle", as.character(packageVersion("speckle")), "\n")
df <- read.csv(LONG_CSV, stringsAsFactors = FALSE); df$abundance <- as.integer(df$abundance)
df$group <- factor(df$group, levels = c(DEN, NUM)); df$dataset <- factor(df$dataset)
covs <- if (nzchar(R_COV)) strsplit(R_COV, ",")[[1]] else character(0)
fc <- as.formula(paste("~", paste(c("group", covs), collapse = " + ")))
DRAWS <- file.path(R_DA, "sccomp_draws"); dir.create(DRAWS, showWarnings = FALSE)
args <- list(.data = df, formula_composition = fc, formula_variability = ~ group, .sample = quote(sample),
             .cell_group = quote(cell_group), .abundance = quote(abundance), bimodal_mean_variability_association = TRUE,
             cores = N_CORES, mcmc_seed = SEED, verbose = FALSE, output_directory = DRAWS)
if ("cache_stan_model" %in% names(formals(sccomp::sccomp_estimate))) args$cache_stan_model <- Sys.getenv("SCCOMP_CACHE")
t0 <- Sys.time(); set.seed(SEED)
est <- do.call(sccomp_estimate, args)
outl <- "done"
fit <- tryCatch(sccomp_remove_outliers(est, cores = N_CORES, mcmc_seed = SEED, verbose = FALSE, output_directory = DRAWS),
                error = function(e) { outl <<- paste("failed:", conditionMessage(e)); NULL })
if (is.null(fit)) fit <- est
res <- sccomp_test(fit, test_composition_above_logit_fold_change = R_LOGITFC)
r <- as.data.frame(res)
keep <- intersect(c("cell_group", "parameter", "c_lower", "c_effect", "c_upper", "c_pH0", "c_FDR", "c_n_eff", "c_R_k_hat",
                    "v_lower", "v_effect", "v_upper", "v_pH0", "v_FDR"), names(r))
cat("parameters:", paste(unique(r$parameter), collapse = ", "), "\n")
r <- r[r$parameter == paste0("group", NUM), keep, drop = FALSE]; stopifnot(nrow(r) > 0)
write.csv(r, file.path(R_DA, "sccomp_results.csv"), row.names = FALSE)
cat(sprintf("sccomp %.1f min | outlier removal %s | c_FDR < 0.05: %d | v_FDR < 0.05: %d\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins")), outl, sum(r$c_FDR < 0.05, na.rm = TRUE), sum(r$v_FDR < 0.05, na.rm = TRUE)))

# %% [markdown]
# ## propeller (logit, limma)

# %%
%%R -i LONG_CSV -i R_DA -i NUM -i DEN -i R_COV
df <- read.csv(LONG_CSV, stringsAsFactors = FALSE); df <- df[df$abundance > 0, ]
cl <- rep(df$cell_group, df$abundance); sm <- rep(df$sample, df$abundance)
props <- speckle::getTransformedProps(clusters = cl, sample = sm, transform = "logit")
si <- unique(df[, c("sample", "group", "dataset")]); rownames(si) <- si$sample; si <- si[colnames(props$Proportions), ]
si$group <- factor(si$group, levels = c(NUM, DEN)); si$dataset <- factor(si$dataset)
covs <- if (nzchar(R_COV)) strsplit(R_COV, ",")[[1]] else character(0)
des <- model.matrix(as.formula(paste("~ 0 + group", paste0(if (length(covs)) " + ", paste(covs, collapse = " + ")))), si)
con <- c(1, -1, rep(0, ncol(des) - 2))
pr <- speckle::propeller.ttest(props, design = des, contrasts = con, robust = TRUE, trend = FALSE, sort = TRUE)
pr$cell_group <- rownames(pr)
write.csv(pr, file.path(R_DA, "propeller_results.csv"), row.names = FALSE)
cat("propeller design:", paste(colnames(des), collapse = ", "), "| columns:", paste(names(pr), collapse = ","), "| FDR < 0.05:", sum(pr$FDR < 0.05), "\n")

# %% [markdown]
# ## scCODA (pertpy)

# %%
import warnings; warnings.filterwarnings("ignore")
patch_pertpy_statsmodels(); import pertpy as pt
wide = COUNTS.astype("float64")
sa = ad.AnnData(X=wide.values, obs=smp.set_index(SK).loc[wide.index, ["group", "dataset"]].astype(str),
                var=pd.DataFrame(index=wide.columns.astype(str)))
model = pt.tl.Sccoda()
md_ = model.load(sa, type="sample_level")
form = f"C(group, Treatment('{DEN}'))" + (" + C(dataset)" if COV else "")
md_ = model.prepare(md_, formula=form, reference_cell_type="automatic", modality_key="coda")
model.run_nuts(md_, modality_key="coda", num_samples=SCCODA_SAMPLES, num_warmup=SCCODA_WARMUP, rng_key=SEED)
model.set_fdr(md_, est_fdr=P["sccoda_fdr"], modality_key="coda")
keys = [k for k in md_["coda"].varm.keys() if k.startswith("effect_df_") and "group" in k]
assert len(keys) == 1, keys
eff = pd.DataFrame(md_["coda"].varm[keys[0]]).copy(); eff.index = list(md_["coda"].var_names); eff = eff.rename_axis("cell_group").reset_index()
REF = md_["coda"].uns["scCODA_params"]["reference_cell_type"]
eff["reference_cell_type"] = REF; eff["credible"] = eff["Final Parameter"] != 0
eff.to_csv(DA_DIR / "sccoda_results.csv", index=False)
print(f"scCODA: formula {form} | effect {keys[0]} | reference {REF} | credible {int(eff.credible.sum())}")

# %% [markdown]
# ## Combined results

# %%
sc_ = pd.read_csv(DA_DIR / "sccomp_results.csv").set_index("cell_group").reindex(CLUSTERS)
pr = pd.read_csv(DA_DIR / "propeller_results.csv").set_index("cell_group").reindex(CLUSTERS)
co = pd.read_csv(DA_DIR / "sccoda_results.csv").set_index("cell_group").reindex(CLUSTERS)
mN, mD = PROPS.loc[smp.loc[smp.group == NUM, SK]].mean(), PROPS.loc[smp.loc[smp.group == DEN, SK]].mean()
t = pd.DataFrame({"clusterName": CLUSTERS, f"mean_pct_{NUM}": 100 * mN.reindex(CLUSTERS).values, f"mean_pct_{DEN}": 100 * mD.reindex(CLUSTERS).values})
t["log2_ratio_of_means"] = np.log2((mN.reindex(CLUSTERS).values + 1e-6) / (mD.reindex(CLUSTERS).values + 1e-6))
for c in ["c_effect", "c_lower", "c_upper", "c_FDR", "v_effect", "v_lower", "v_upper", "v_FDR"]:
    if c in sc_: t[f"sccomp_{c}"] = sc_[c].values
t["propeller_PropRatio"], t["propeller_t"], t["propeller_P"], t["propeller_FDR"] = pr.PropRatio.values, pr.Tstatistic.values, pr["P.Value"].values, pr.FDR.values
t["sccoda_log2FC"], t["sccoda_inclusion_prob"] = co["log2-fold change"].values, co["Inclusion probability"].values
t["sccoda_credible"], t["sccoda_reference"] = co.credible.fillna(False).values.astype(bool), [x == REF for x in CLUSTERS]
call = lambda e, s: np.where(s, np.where(e > 0, "Up", "Down"), "NS")
t["sccomp_composition"] = call(t.sccomp_c_effect, t.sccomp_c_FDR < FDR); t["sccomp_variability"] = call(t.sccomp_v_effect, t.sccomp_v_FDR < FDR)
t["propeller_call"] = call(t.propeller_t, t.propeller_FDR < FDR)
t["sccoda_call"] = np.where(t.sccoda_reference, "reference", call(t.sccoda_log2FC, t.sccoda_credible))
calls = t[["sccomp_composition", "propeller_call", "sccoda_call"]]
t["n_methods_Up"], t["n_methods_Down"] = (calls == "Up").sum(1), (calls == "Down").sum(1)
t["concordance"] = np.select([(t.n_methods_Up >= 2) & (t.n_methods_Down == 0), (t.n_methods_Down >= 2) & (t.n_methods_Up == 0),
                              (t.n_methods_Up > 0) & (t.n_methods_Down > 0), (t.n_methods_Up + t.n_methods_Down) == 1],
                             ["Up (>=2 methods)", "Down (>=2 methods)", "conflicting", "1 method"], "NS")
t.to_csv(DA_DIR / "da_proportions_results.csv", index=False)
print("propeller sign agrees with group means:", round(float(np.mean(np.sign(t.propeller_t) == np.sign(t.log2_ratio_of_means))), 2))
summ = pd.DataFrame({m: t[c].value_counts() for m, c in [("sccomp composition", "sccomp_composition"), ("sccomp variability", "sccomp_variability"),
                                                          ("propeller", "propeller_call"), ("scCODA", "sccoda_call"), ("concordance", "concordance")]}).fillna(0).astype(int)
show(summ.to_markdown())
table_show(t, "da_results_all_methods", f"Differential proportion results of all methods, {NUM} vs {DEN} (FDR < {FDR}; scCODA reference: {REF}; {NOTE}).")

# %%
o = t.sort_values("sccomp_c_effect").reset_index(drop=True)
fig, axs = plt.subplots(1, 2, figsize=(12, max(6, 0.24 * len(o))), sharey=True)
for ax, pre, ttl in [(axs[0], "c", "composition"), (axs[1], "v", "variability")]:
    sig = o[f"sccomp_{pre}_FDR"] < FDR; col = np.where(sig, np.where(o[f"sccomp_{pre}_effect"] > 0, GRPCOL[NUM], GRPCOL[DEN]), "#BBBBBB")
    ax.hlines(range(len(o)), o[f"sccomp_{pre}_lower"], o[f"sccomp_{pre}_upper"], color=col, lw=1.5)
    ax.scatter(o[f"sccomp_{pre}_effect"], range(len(o)), color=col, s=22, zorder=3, edgecolors="black", linewidths=0.3)
    ax.axvline(0, color="black", lw=0.6); ax.set_title(f"sccomp {ttl} ({NUM} vs {DEN})", loc="left"); ax.set_xlabel("effect (logit scale, 95% CI)")
axs[0].set_yticks(range(len(o))); axs[0].set_yticklabels(o.clusterName, fontsize=7)
fig_show(fig, "da_sccomp_forest", f"sccomp effects with 95% credible intervals; coloured: FDR < {FDR} (purple higher in {NUM}, blue higher in {DEN}) ({NOTE}).", dpi=120)

# %%
fig, axs = plt.subplots(1, 3, figsize=(16, 5))
lab = lambda ax, x, y, names, m: [ax.annotate(n, (a, b), fontsize=6) for a, b, n, k in zip(x, y, names, m) if k]
x, y = t.sccomp_c_effect, -np.log10(t.sccomp_c_FDR.clip(lower=1e-6)); m = t.sccomp_c_FDR < FDR
axs[0].scatter(x, y, c=np.where(m, np.where(x > 0, GRPCOL[NUM], GRPCOL[DEN]), "#BBBBBB"), s=20); lab(axs[0], x, y, t.clusterName, m)
axs[0].set_xlabel("sccomp composition effect"); axs[0].set_ylabel("-log10 c_FDR"); axs[0].set_title("sccomp volcano", loc="left")
mp = np.log10(100 * (mN + mD).reindex(CLUSTERS).values / 2)
axs[1].scatter(mp, x, c=np.where(m, np.where(x > 0, GRPCOL[NUM], GRPCOL[DEN]), "#BBBBBB"), s=20); lab(axs[1], mp, x, t.clusterName, m)
axs[1].axhline(0, color="black", lw=0.6); axs[1].set_xlabel("log10 mean % of cells"); axs[1].set_ylabel("sccomp composition effect"); axs[1].set_title("sccomp MA", loc="left")
mc = ~t.sccoda_reference; axs[2].barh(t.clusterName[mc], t.sccoda_log2FC[mc], color=np.where(t.sccoda_credible[mc], np.where(t.sccoda_log2FC[mc] > 0, GRPCOL[NUM], GRPCOL[DEN]), "#BBBBBB"))
axs[2].tick_params(axis="y", labelsize=6); axs[2].set_xlabel("scCODA log2 fold change"); axs[2].set_title(f"scCODA (reference {REF})", loc="left")
fig_show(fig, "da_volcano_ma_sccoda", f"sccomp composition volcano and MA plots, and scCODA log2 fold changes (credible effects coloured) ({NOTE}).", dpi=120)

# %%
H = pd.DataFrame({"sccomp composition": t.sccomp_c_effect, "sccomp variability": t.sccomp_v_effect,
                  "propeller t": t.propeller_t / max(1e-9, t.propeller_t.abs().max()), "scCODA log2FC": t.sccoda_log2FC}).set_index(t.clusterName)
S = pd.DataFrame({"sccomp composition": t.sccomp_composition != "NS", "sccomp variability": t.sccomp_variability != "NS",
                  "propeller t": t.propeller_call != "NS", "scCODA log2FC": t.sccoda_call.isin(["Up", "Down"])}).set_index(t.clusterName)
Hs = H.div(H.abs().max().replace(0, 1), axis=1)
fig, ax = plt.subplots(figsize=(6, max(6, 0.24 * len(H))))
sns.heatmap(Hs, cmap="RdBu_r", center=0, annot=S.replace({True: "*", False: ""}).values, fmt="", linewidths=0.3, cbar_kws=dict(label="scaled effect", shrink=0.5), ax=ax)
ax.set_ylabel(""); ax.tick_params(axis="y", labelsize=7); ax.set_title(f"{NUM} vs {DEN}: effects per method", loc="left")
fig_show(fig, "da_method_concordance", f"Effect per cell type and method (scaled per method; positive = higher in {NUM}); * significant / credible ({NOTE}).", dpi=120)
