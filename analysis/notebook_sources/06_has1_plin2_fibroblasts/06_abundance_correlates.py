# title: Abundance and correlates of the HAS1prog / PLIN2prog programme states
# %% [markdown]
# # Abundance and correlates of the HAS1prog-high and PLIN2prog-high fibroblast programme states
#
# `HAS1prog_high_Fibroblast` and `PLIN2prog_high_Fibroblast` (column `cta_celltypes_including_HAS1_and_PLIN2_Fibs`, chapter 05) are **reference-derived programme
# states** (top decile within fibroblasts of the nucleus-aware HAS1hi_sn / PLIN2fib_sn null-z scores), not the published HAS1-high / PLIN2+ cell types (Habermann 2020),
# which are not resolvable in these nuclei (chapter 04: 0 consensus nuclei). HAS1prog marks an ECM-activation axis on Fibrotic / Airway fibroblasts; PLIN2prog an
# adventitial-like axis (GFPT2 / MT2A / SOD2 / CCDC80).
#
# | question | unit | method |
# |---|---|---|
# | abundance IPF vs Control | core (54) nested in subject (19) | binomial GLMM `cbind(k, n - k) ~ group + (1 | Subject) + (1 | core)` (lme4; the core term absorbs over-dispersion); logit-proportion LMM `~ group + (1 | Subject)` (propeller-like, LRT); subject-level Wilcoxon |
# | abundance along fibrosis grade | core | same models with `grade` (Control / Mild / Intermediate / Advanced, LRT), grade trend within IPF (Mild = 1 ... Advanced = 3), continuous `fibrosis_score` |
# | continuous programme score | core mean of the null z over fibroblast nuclei | LMM `~ group + (1 | Subject)`, `~ grade` within IPF, `~ fibrosis_score` |
# | correlates | core | Spearman (cores) and LMM `scale(y) ~ scale(x) + (1 | Subject)` (LRT, ML); all cores, all cores adjusted for disease (`+ group`), and IPF cores only; BH per response x set x model |
#
# Denominators: fibroblast nuclei (Fibroblast_Alveolar / _Adventitial / _Airway / _Fibrotic + the two states) and all nuclei. The abundance of every other cell type per
# core is taken from the **full object** (read only, `clusterName`, 488,392 nuclei), because the geometric sketch distorts composition (sc-cell-proportion-analysis
# skill); the sketch composition is used as a sensitivity check. **The programme-state proportions themselves exist only on the sketch (geosketch pilot) and are
# provisional until the full run.** Sex is not estimable (one female subject, a control).
#
# ::: {.callout-important title="Key framing (geosketch pilot)"}
# Discrete **HAS1-high / PLIN2+ fibroblasts** (Habermann et al. 2020) are **not resolvable** in these single-nucleus data: HAS1 is detected in 0.05 % of
# fibroblast nuclei, PLIN2 is partly ambient, no nucleus passes all three evidence lines (0 consensus nuclei) and the reference HAS1-high population comes from
# one donor. The annotation `cta_celltypes_including_HAS1_and_PLIN2_Fibs` carries the top-decile reference-**programme** states `HAS1prog_high_Fibroblast` and
# `PLIN2prog_high_Fibroblast` (analyst decision 2026-11-25), not the published cell types.
# :::

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - The sample (here the core, nested in the patient) is the unit of compositional analysis; proportions are compositional, so an increase of one population shrinks others.
# - Model repeated cores of one patient with a random effect rather than treating cores as independent replicates.
#
# Further reading: [Compositional analysis](https://www.sc-best-practices.org/conditions/compositional/){target="_blank"}
# :::
# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("06_abundance_correlates.ipynb")
import time, warnings, h5py
import anndata as ad, matplotlib.pyplot as plt, seaborn as sns
from anndata.io import read_elem
from scipy import stats
from statsmodels.stats.multitest import multipletests
from plotnine import (ggplot, aes, geom_point, geom_boxplot, geom_line, geom_smooth, facet_wrap, scale_color_manual, scale_fill_manual, labs, theme,
                      element_text, position_jitter, scale_shape_manual)
warnings.filterwarnings("ignore")
T0 = time.time()
use_gs = geosketch_mode(design, USE_GEOSKETCH)
MOD = WORK / "06_has1_plin2_fibroblasts"; BASE = MOD / ("geosketch" if use_gs else "full"); OUT = BASE / "characterisation"; OUT.mkdir(parents=True, exist_ok=True)
COL = "cta_celltypes_including_HAS1_and_PLIN2_Fibs"
FIB = ["Fibroblast_Alveolar", "Fibroblast_Adventitial", "Fibroblast_Airway", "Fibroblast_Fibrotic"]
LEV = {"HAS1prog": "HAS1prog_high_Fibroblast", "PLIN2prog": "PLIN2prog_high_Fibroblast"}
ZCOL = {"HAS1prog": "HAS1prog_score_nullz", "PLIN2prog": "PLIN2prog_score_nullz"}
GRADES = ["Control", "Mild", "Intermediate", "Advanced"]
OBJ_FULL, OBJ = object_paths(design, ROOT)[0], object_paths(design, ROOT)[1 if use_gs else 0]
A = ad.read_h5ad(OBJ, backed="r"); ob = A.obs.copy(); NOTE = object_note(A, use_gs); A.file.close(); del A
ob["Subject.ID"] = ob["Subject.ID"].astype(str)
STATE_COL = ob.groupby(COL, observed=True)[f"{COL}_color"].first().to_dict()
GRADE_COL = ob.drop_duplicates("fibrosis_grade").set_index("fibrosis_grade").fibrosis_grade_color.astype(str).to_dict()
GROUP_COL = ob.drop_duplicates("sample_group").set_index("sample_group").groupColor.astype(str).to_dict()
print(NOTE, "| programme-state nuclei:", ob[COL].value_counts()[list(LEV.values())].to_dict(), "| grade colours:", GRADE_COL)

# %% [markdown]
# ## Per-core and per-subject abundance tables
# Per core: nuclei (all / fibroblast), programme-state counts and fractions, mean and median null z over the fibroblast nuclei, mean `disease_axis` (all nuclei
# and fibroblast nuclei; the axis is a within-cell-type rank, 0 = most control-like, 1 = most fibrosis-like), microCT and donor covariates, and the composition of the
# full object (fraction of all nuclei per `clusterName`).

# %%
ob["is_fib"] = ob.clusterName.isin(FIB); lab = ob[COL].astype(str)
g = ob.groupby("sampleName", observed=True)
core = g.agg(Subject_ID=("Subject.ID", "first"), sample_group=("sample_group", "first"), fibrosis_grade=("fibrosis_grade", "first"),
             fibrosis_score=("fibrosis_score", "first"), Surface_Density=("Surface.Density", "first"), Percent_Tissue=("Percent.Tissue", "first"),
             Age=("Age", "first"), Sex=("Sex", "first"), n_all=("clusterName", "size"))
core["n_fib"] = ob[ob.is_fib].groupby("sampleName", observed=True).size().reindex(core.index).fillna(0).astype(int)
fo = ob[ob.is_fib]
for s, lv in LEV.items():
    core[f"k_{s}"] = (lab == lv).groupby(ob.sampleName, observed=True).sum().reindex(core.index).astype(int)
    core[f"frac_fib_{s}"] = core[f"k_{s}"] / core.n_fib.replace(0, np.nan); core[f"frac_all_{s}"] = core[f"k_{s}"] / core.n_all
    core[f"meanz_{s}"] = fo.groupby("sampleName", observed=True)[ZCOL[s]].mean().reindex(core.index)
    core[f"medianz_{s}"] = fo.groupby("sampleName", observed=True)[ZCOL[s]].median().reindex(core.index)
core["disease_axis_mean_all"] = g.disease_axis.mean(); core["disease_axis_mean_fib"] = fo.groupby("sampleName", observed=True).disease_axis.mean().reindex(core.index)
core["fib_frac_all"] = core.n_fib / core.n_all
core["fibrosis_grade"] = pd.Categorical(core.fibrosis_grade.astype(str), GRADES)
# full-object composition (obs only, read with h5py; the object is not opened for writing)
with h5py.File(OBJ_FULL, "r") as f:
    FO = pd.DataFrame({k: read_elem(f["obs"][k]) for k in ["clusterName", "sampleName"]})
CTF = pd.crosstab(FO.sampleName.astype(str), FO.clusterName.astype(str)).reindex(core.index).fillna(0).astype(int)
CTS = pd.crosstab(ob.sampleName.astype(str), ob.clusterName.astype(str)).reindex(core.index).fillna(0).astype(int)
core["n_all_full"] = CTF.sum(1); core["n_fib_full"] = CTF[FIB].sum(1)
for c in CTF.columns: core[f"full_n__{c}"] = CTF[c]; core[f"full_pct__{c}"] = 100 * CTF[c] / core.n_all_full
for c in CTS.columns: core[f"sketch_pct__{c}"] = 100 * CTS[c] / core.n_all
core.index.name = "sampleName"; core = core.reset_index()
core.to_csv(OUT / "core_programme_abundance.csv", index=False, float_format="%.6g")
sub = core.groupby("Subject_ID").agg(sample_group=("sample_group", "first"), n_cores=("sampleName", "size"), Age=("Age", "first"), Sex=("Sex", "first"),
                                    mean_fibrosis_score=("fibrosis_score", "mean"), n_all=("n_all", "sum"), n_fib=("n_fib", "sum"),
                                    k_HAS1prog=("k_HAS1prog", "sum"), k_PLIN2prog=("k_PLIN2prog", "sum")).reset_index()
for s in LEV:
    sub[f"frac_fib_{s}"] = sub[f"k_{s}"] / sub.n_fib; sub[f"frac_all_{s}"] = sub[f"k_{s}"] / sub.n_all
    sub[f"meanz_{s}"] = fo.groupby("Subject.ID", observed=True)[ZCOL[s]].mean().reindex(sub.Subject_ID).values
sub.to_csv(OUT / "subject_programme_abundance.csv", index=False, float_format="%.6g")
print(f"cores: {len(core)}, subjects: {len(sub)}; cores with < 20 fibroblast nuclei: {(core.n_fib < 20).sum()}")
print(core.groupby("fibrosis_grade", observed=True)[["n_fib", "frac_fib_HAS1prog", "frac_fib_PLIN2prog", "meanz_HAS1prog", "meanz_PLIN2prog"]].median().round(4).to_string())
show(rn_tables_init())
table_show(core[["sampleName", "Subject_ID", "sample_group", "fibrosis_grade", "fibrosis_score", "Surface_Density", "n_all", "n_fib", "k_HAS1prog", "frac_fib_HAS1prog",
                 "meanz_HAS1prog", "k_PLIN2prog", "frac_fib_PLIN2prog", "meanz_PLIN2prog", "disease_axis_mean_fib", "n_all_full", "n_fib_full"]].round(4),
           "core_programme_abundance", f"Per-core abundance of the two programme states ({NOTE}; provisional, sketch proportions): nuclei, fibroblast nuclei, state counts and fractions of fibroblasts, mean null z over fibroblast nuclei, mean fibroblast disease axis; full-object nuclei for reference. The download (CSV in the workdir) also holds the full-object composition of every cell type.")

# %% [markdown]
# ## Abundance: IPF vs Control and fibrosis grade (mixed models)

# %%
CORE_CSV = str(OUT / "core_programme_abundance.csv"); OUT_str = str(OUT)

# %%
%%R -i CORE_CSV -i OUT_str
invisible(dyn.load(file.path(R.home("lib"), "libR.so"), local = FALSE))   # embedded R (rpy2): make libR symbols global so minqa/lme4 load
suppressMessages({library(lme4)})
d <- read.csv(CORE_CSV, check.names = FALSE, stringsAsFactors = FALSE)
d$Subject <- factor(d$Subject_ID); d$core <- factor(d$sampleName)
d$group <- factor(d$sample_group, levels = c("Control", "IPF"))
d$grade <- factor(d$fibrosis_grade, levels = c("Control", "Mild", "Intermediate", "Advanced")); d$grade_i <- as.integer(d$grade) - 1
d$fs <- as.numeric(scale(d$fibrosis_score))
res <- list(); add <- function(...) res[[length(res) + 1]] <<- data.frame(..., stringsAsFactors = FALSE)
ctl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
coefrow <- function(f, term) { cf <- summary(f)$coefficients; if (!term %in% rownames(cf)) return(rep(NA, 4)); cf[term, 1:4] }
safe_fit <- function(expr) tryCatch(suppressWarnings(expr), error = function(e) NULL)
for (s in c("HAS1prog", "PLIN2prog")) for (den in c("fib", "all")) {
  dd <- d; dd$k <- dd[[paste0("k_", s)]]; dd$n <- dd[[paste0("n_", den)]]; dd <- dd[dd$n > 0, ]; dd$nk <- dd$n - dd$k
  dd$lp <- qlogis((dd$k + 0.5) / (dd$n + 1))
  base <- list(state = s, denominator = ifelse(den == "fib", "fibroblast nuclei", "all nuclei"))
  # binomial GLMM, group
  f1 <- safe_fit(glmer(cbind(k, nk) ~ group + (1 | Subject) + (1 | core), family = binomial, data = dd, control = ctl))
  f0 <- safe_fit(glmer(cbind(k, nk) ~ 1 + (1 | Subject) + (1 | core), family = binomial, data = dd, control = ctl))
  if (!is.null(f1)) { cf <- coefrow(f1, "groupIPF"); lr <- anova(f0, f1)
    do.call(add, c(base, list(model = "binomial GLMM", formula = "cbind(k, n-k) ~ group + (1|Subject) + (1|core)", cores = "all", term = "IPF vs Control",
      estimate = cf[1], se = cf[2], stat = cf[3], p_wald = cf[4], p = lr$`Pr(>Chisq)`[2], scale = "log odds ratio", singular = isSingular(f1), n_cores = nrow(dd)))) }
  f2 <- safe_fit(glmer(cbind(k, nk) ~ grade + (1 | Subject) + (1 | core), family = binomial, data = dd, control = ctl))
  if (!is.null(f2)) { lr <- anova(f0, f2)
    do.call(add, c(base, list(model = "binomial GLMM", formula = "cbind(k, n-k) ~ grade + (1|Subject) + (1|core)", cores = "all", term = "grade (LRT, 3 df)",
      estimate = NA, se = NA, stat = lr$Chisq[2], p_wald = NA, p = lr$`Pr(>Chisq)`[2], scale = "chi-square", singular = isSingular(f2), n_cores = nrow(dd))))
    for (t in c("gradeMild", "gradeIntermediate", "gradeAdvanced")) { cf <- coefrow(f2, t)
      do.call(add, c(base, list(model = "binomial GLMM", formula = "cbind(k, n-k) ~ grade + (1|Subject) + (1|core)", cores = "all", term = paste(sub("grade", "", t), "vs Control"),
        estimate = cf[1], se = cf[2], stat = cf[3], p_wald = cf[4], p = cf[4], scale = "log odds ratio", singular = isSingular(f2), n_cores = nrow(dd)))) } }
  f4 <- safe_fit(glmer(cbind(k, nk) ~ fs + (1 | Subject) + (1 | core), family = binomial, data = dd, control = ctl))
  if (!is.null(f4)) { cf <- coefrow(f4, "fs"); lr <- anova(f0, f4)
    do.call(add, c(base, list(model = "binomial GLMM", formula = "cbind(k, n-k) ~ scale(fibrosis_score) + (1|Subject) + (1|core)", cores = "all", term = "fibrosis_score (per SD)",
      estimate = cf[1], se = cf[2], stat = cf[3], p_wald = cf[4], p = lr$`Pr(>Chisq)`[2], scale = "log odds ratio per SD", singular = isSingular(f4), n_cores = nrow(dd)))) }
  di <- dd[dd$group == "IPF", ]
  f3 <- safe_fit(glmer(cbind(k, nk) ~ grade_i + (1 | Subject) + (1 | core), family = binomial, data = di, control = ctl))
  f30 <- safe_fit(glmer(cbind(k, nk) ~ 1 + (1 | Subject) + (1 | core), family = binomial, data = di, control = ctl))
  if (!is.null(f3)) { cf <- coefrow(f3, "grade_i"); lr <- anova(f30, f3)
    do.call(add, c(base, list(model = "binomial GLMM", formula = "cbind(k, n-k) ~ grade_i + (1|Subject) + (1|core), IPF cores", cores = "IPF only", term = "grade trend (per step Mild -> Advanced)",
      estimate = cf[1], se = cf[2], stat = cf[3], p_wald = cf[4], p = lr$`Pr(>Chisq)`[2], scale = "log odds ratio per grade step", singular = isSingular(f3), n_cores = nrow(di)))) }
  # propeller-like: logit proportion, LMM with subject random effect, LRT (ML)
  for (spec in list(list("group", "lp ~ group + (1|Subject)", dd, "IPF vs Control", "groupIPF", "all"),
                    list("grade", "lp ~ grade + (1|Subject)", dd, "grade (LRT, 3 df)", NA, "all"),
                    list("grade_i", "lp ~ grade_i + (1|Subject), IPF cores", di, "grade trend (per step Mild -> Advanced)", "grade_i", "IPF only"))) {
    dat <- spec[[3]]; fm <- as.formula(paste("lp ~", spec[[1]], "+ (1|Subject)"))
    m1 <- lmer(fm, data = dat, REML = FALSE); m0 <- lmer(lp ~ 1 + (1 | Subject), data = dat, REML = FALSE); lr <- anova(m0, m1)
    cf <- if (is.na(spec[[5]])) rep(NA, 3) else summary(m1)$coefficients[spec[[5]], 1:3]
    do.call(add, c(base, list(model = "logit-proportion LMM (propeller-like)", formula = spec[[2]], cores = spec[[6]], term = spec[[4]], estimate = cf[1], se = cf[2], stat = cf[3],
      p_wald = NA, p = lr$`Pr(>Chisq)`[2], scale = ifelse(is.na(spec[[5]]), "chi-square", "logit difference"), singular = isSingular(m1), n_cores = nrow(dat)))) }
}
# continuous score: core mean of the null z over fibroblast nuclei
for (s in c("HAS1prog", "PLIN2prog")) {
  dd <- d[!is.na(d[[paste0("meanz_", s)]]), ]; dd$y <- dd[[paste0("meanz_", s)]]; di <- dd[dd$group == "IPF", ]
  base <- list(state = s, denominator = "mean null z (fibroblast nuclei)")
  for (spec in list(list("group", dd, "IPF vs Control", "groupIPF", "all"), list("grade", dd, "grade (LRT, 3 df)", NA, "all"),
                    list("fs", dd, "fibrosis_score (per SD)", "fs", "all"), list("grade_i", di, "grade trend (per step Mild -> Advanced)", "grade_i", "IPF only"))) {
    dat <- spec[[2]]; m1 <- lmer(as.formula(paste("y ~", spec[[1]], "+ (1|Subject)")), data = dat, REML = FALSE); m0 <- lmer(y ~ 1 + (1 | Subject), data = dat, REML = FALSE)
    lr <- anova(m0, m1); cf <- if (is.na(spec[[4]])) rep(NA, 3) else summary(m1)$coefficients[spec[[4]], 1:3]
    do.call(add, c(base, list(model = "LMM", formula = paste("mean null z ~", spec[[1]], "+ (1|Subject)"), cores = spec[[5]], term = spec[[3]], estimate = cf[1], se = cf[2], stat = cf[3],
      p_wald = NA, p = lr$`Pr(>Chisq)`[2], scale = ifelse(is.na(spec[[4]]), "chi-square", "null-z difference"), singular = isSingular(m1), n_cores = nrow(dat)))) } }
AB <- do.call(rbind, res); rownames(AB) <- NULL
write.csv(AB, file.path(OUT_str, "abundance_tests_raw.csv"), row.names = FALSE)
cat("lme4", as.character(packageVersion("lme4")), "| tests:", nrow(AB), "\n")

# %%
AB = pd.read_csv(OUT / "abundance_tests_raw.csv")
AB["padj"] = multipletests(AB.p.fillna(1), method="fdr_bh")[1]                       # BH over all abundance tests of this table
# subject-level Wilcoxon (pooled counts per subject)
wl = []
for s in LEV:
    for den, col_ in [("fibroblast nuclei", f"frac_fib_{s}"), ("all nuclei", f"frac_all_{s}"), ("mean null z (fibroblast nuclei)", f"meanz_{s}")]:
        a_, b_ = sub.loc[sub.sample_group == "IPF", col_], sub.loc[sub.sample_group == "Control", col_]
        wl.append(dict(state=s, denominator=den, model="subject-level Wilcoxon", formula="per-subject pooled fraction / mean z, IPF (9) vs Control (10)", cores="all",
                       term="IPF vs Control", estimate=a_.median() - b_.median(), p=stats.mannwhitneyu(a_, b_).pvalue, scale="difference of subject medians",
                       median_IPF=a_.median(), median_Control=b_.median()))
AB = pd.concat([AB, pd.DataFrame(wl)], ignore_index=True)
AB["padj"] = multipletests(AB.p.fillna(1), method="fdr_bh")[1]
AB.to_csv(OUT / "abundance_tests.csv", index=False, float_format="%.5g")
key = AB[AB.term.isin(["IPF vs Control", "grade (LRT, 3 df)", "grade trend (per step Mild -> Advanced)", "fibrosis_score (per SD)"])]
print(key[["state", "denominator", "model", "cores", "term", "estimate", "p", "padj", "singular"]].round(4).to_string(index=False))
table_show(AB.round(5), "abundance_tests", f"Abundance tests per programme state ({NOTE}, provisional): binomial GLMM with subject and core (over-dispersion) random effects, logit-proportion LMM with subject random effect (propeller-like, LRT), LMM of the core mean null z, and subject-level Wilcoxon. Estimates on the scale given; p = likelihood-ratio test (Wald for single grade levels); BH over the whole table.")

# %%
long = []
for s in LEV:
    for den, col_ in [("% of fibroblast nuclei", f"frac_fib_{s}"), ("% of all nuclei", f"frac_all_{s}")]:
        t_ = core[["sampleName", "Subject_ID", "sample_group", "fibrosis_grade", col_]].rename(columns={col_: "value"}); t_["value"] *= 100
        t_["panel"] = f"{LEV[s]}\n{den}"; long.append(t_)
PANELS = [f"{LEV[s]}\n{d}" for s in LEV for d in ["% of fibroblast nuclei", "% of all nuclei"]]
L = pd.concat(long); L["panel"] = pd.Categorical(L.panel, PANELS); L["fibrosis_grade"] = pd.Categorical(L.fibrosis_grade.astype(str), GRADES)
def pstr(s, den):
    r = AB[(AB.state == s) & (AB.denominator == den) & (AB.model == "binomial GLMM")].set_index("term")
    return f"GLMM IPF vs Control p = {r.loc['IPF vs Control', 'p']:.2g}; grade trend in IPF p = {r.loc['grade trend (per step Mild -> Advanced)', 'p']:.2g}"
p = (ggplot(L, aes("fibrosis_grade", "value")) + geom_boxplot(outlier_shape="", fill="#F2F2F2", color="#666666", width=0.6)
     + geom_point(aes(fill="fibrosis_grade"), color="#333333", size=2.2, stroke=0.3, position=position_jitter(width=0.15, height=0, random_state=1))
     + facet_wrap("~panel", scales="free_y", ncol=4) + scale_fill_manual(values=GRADE_COL)
     + labs(title="Programme-state abundance per core by fibrosis grade", subtitle=f"{NOTE}; 54 cores / 19 subjects; provisional (sketch proportions)", x="", y="% of nuclei")
     + theme_crick() + theme(legend_position="none", axis_text_x=element_text(rotation=30, ha="right"), figure_size=(13, 4.2)))
gg_show(p, "abundance_by_grade_core", f"Per-core percentage of HAS1prog-high and PLIN2prog-high nuclei among fibroblast nuclei and among all nuclei, by fibrosis grade (points = cores, coloured by `fibrosis_grade_color`). "
        f"HAS1prog/fibroblasts: {pstr('HAS1prog', 'fibroblast nuclei')}. PLIN2prog/fibroblasts: {pstr('PLIN2prog', 'fibroblast nuclei')}. Binomial GLMM with subject and core random effects. {NOTE}; sketch proportions, provisional.", width=13, height=4.2)

# %%
lz = []
for s in LEV:
    t_ = core[["sampleName", "Subject_ID", "sample_group", "fibrosis_grade", f"meanz_{s}", "fibrosis_score"]].rename(columns={f"meanz_{s}": "value"}); t_["panel"] = f"{s} score (core mean null z, fibroblasts)"; lz.append(t_)
LZ = pd.concat(lz); LZ["fibrosis_grade"] = pd.Categorical(LZ.fibrosis_grade.astype(str), GRADES)
p = (ggplot(LZ, aes("fibrosis_score", "value")) + geom_line(aes(group="Subject_ID"), color="#BEBEBE", size=0.4)
     + geom_point(aes(fill="fibrosis_grade"), color="#333333", size=2.4, stroke=0.3) + facet_wrap("~panel", scales="free_y", ncol=2)
     + scale_fill_manual(values=GRADE_COL) + labs(title="Continuous programme score per core vs fibrosis score", subtitle=f"{NOTE}; grey lines join the cores of one subject",
       x="fibrosis_score (microCT, 0 = control-like)", y="mean null z over fibroblast nuclei", fill="")
     + theme_crick() + theme(figure_size=(10, 4.2)))
zs = {s: AB[(AB.state == s) & (AB.model == "LMM")].set_index("term").p for s in LEV}
gg_show(p, "meanz_vs_fibrosis_score_core", "Core mean of the programme null z over fibroblast nuclei against the microCT fibrosis score (points = cores, coloured by grade; lines join cores of one subject). LMM (subject random effect, LRT): "
        + "; ".join(f"{s}: IPF vs Control p = {zs[s]['IPF vs Control']:.2g}, fibrosis_score p = {zs[s]['fibrosis_score (per SD)']:.2g}, grade trend within IPF p = {zs[s]['grade trend (per step Mild -> Advanced)']:.2g}" for s in LEV)
        + f". {NOTE}.", width=10, height=4.2)

# %% [markdown]
# ## Correlates of appearance
# Responses per core: fraction of fibroblast nuclei in each state (logit, pseudo-count 0.5) and the core mean null z. Predictors: microCT / donor covariates, mean
# disease axis, and the full-object fraction of every `clusterName` (logit; types present in >= 10 cores, or >= 8 of the 24 IPF cores for the IPF-only set).
# Three models per pair: all cores, all cores adjusted for disease (`+ group`, i.e. association beyond IPF vs Control), IPF cores only (severity within disease).
# The disease-adjusted model is omitted where the predictor is collinear with disease (|Pearson r(x, IPF)| > 0.75, e.g. AberrantBasaloid, AlvIntermediate).
# Note: the four fibroblast types are partly the source populations of the states (compositional coupling), and responses among all nuclei are coupled to fibroblast abundance.

# %%
CLIN = {"fibrosis_score": "fibrosis_score", "Surface_Density": "Surface_Density", "Percent_Tissue": "Percent_Tissue", "Age": "Age",
        "disease_axis_mean_all": "disease_axis_mean_all", "disease_axis_mean_fib": "disease_axis_mean_fib", "fib_frac_all (sketch)": "fib_frac_all"}
CTYPES = sorted(CTF.columns)
X = pd.DataFrame({k: core[v] for k, v in CLIN.items()})
for c in CTYPES: X[c] = np.log((core[f"full_n__{c}"] + 0.5) / (core.n_all_full - core[f"full_n__{c}"] + 0.5))
pres_all = {c: int((core[f"full_n__{c}"] > 0).sum()) for c in CTYPES}; pres_ipf = {c: int((core.loc[core.sample_group == "IPF", f"full_n__{c}"] > 0).sum()) for c in CTYPES}
pres_ctl = {c: int((core.loc[core.sample_group == "Control", f"full_n__{c}"] > 0).sum()) for c in CTYPES}
Y = pd.DataFrame({f"{s}_frac_fib": np.log((core[f"k_{s}"] + 0.5) / (core.n_fib - core[f"k_{s}"] + 0.5)) for s in LEV})
for s in LEV: Y[f"{s}_meanz"] = core[f"meanz_{s}"]
COR_IN = pd.concat([core[["sampleName", "Subject_ID", "sample_group"]], Y, X.add_prefix("x__")], axis=1)
COR_CSV = str(OUT / "correlates_input.csv"); COR_IN.to_csv(COR_CSV, index=False, float_format="%.6g")
TYPE_LIST = ",".join(["x__" + c for c in CTYPES]); RESP_LIST = ",".join(Y.columns)
PRES = pd.DataFrame({"variable": CTYPES, "cores_present_all": [pres_all[c] for c in CTYPES], "cores_present_IPF": [pres_ipf[c] for c in CTYPES], "cores_present_Control": [pres_ctl[c] for c in CTYPES]})
print(f"predictors: {X.shape[1]} ({len(CLIN)} covariates + {len(CTYPES)} cell types); responses: {list(Y.columns)}; Sex not modelled (1 female subject)")

# %%
%%R -i COR_CSV -i OUT_str -i RESP_LIST
invisible(dyn.load(file.path(R.home("lib"), "libR.so"), local = FALSE))   # embedded R (rpy2): make libR symbols global so minqa/lme4 load
suppressMessages(library(lme4))
d <- read.csv(COR_CSV, check.names = FALSE, stringsAsFactors = FALSE); d$Subject <- factor(d$Subject_ID); d$group <- factor(d$sample_group, levels = c("Control", "IPF"))
resp <- strsplit(RESP_LIST, ",")[[1]]; xs <- grep("^x__", colnames(d), value = TRUE)
out <- list()
for (r in resp) for (x in xs) for (set in c("all", "all_adj_group", "IPF")) {
  dd <- if (set == "IPF") d[d$group == "IPF", ] else d
  dd <- dd[is.finite(dd[[r]]) & is.finite(dd[[x]]), ]; dd$y <- as.numeric(scale(dd[[r]])); dd$x <- as.numeric(scale(dd[[x]]))
  if (nrow(dd) < 8 || sd(dd[[x]]) == 0) next
  ct <- suppressWarnings(cor.test(dd[[r]], dd[[x]], method = "spearman", exact = FALSE))
  f0 <- if (set == "all_adj_group") y ~ group + (1 | Subject) else y ~ 1 + (1 | Subject)
  f1 <- update(f0, . ~ . + x)
  fit <- tryCatch({ m1 <- suppressMessages(lmer(f1, data = dd, REML = FALSE)); m0 <- suppressMessages(lmer(f0, data = dd, REML = FALSE))
                    c(summary(m1)$coefficients["x", 1:2], anova(m0, m1)$`Pr(>Chisq)`[2], isSingular(m1)) }, error = function(e) c(NA, NA, NA, NA))
  out[[length(out) + 1]] <- data.frame(response = r, variable = sub("^x__", "", x), set = set, n_cores = nrow(dd), n_subjects = length(unique(dd$Subject)),
                                       spearman_rho = unname(ct$estimate), spearman_p = ct$p.value, lmm_beta_std = fit[1], lmm_se = fit[2], lmm_p = fit[3], lmm_singular = as.logical(fit[4]))
}
CR <- do.call(rbind, out); write.csv(CR, file.path(OUT_str, "correlates_raw.csv"), row.names = FALSE); cat("correlate fits:", nrow(CR), "\n")

# %%
CR = pd.read_csv(OUT / "correlates_raw.csv")
CR = CR.merge(PRES, on="variable", how="left")
keep = CR.cores_present_all.isna() | ((CR.set != "IPF") & (CR.cores_present_all >= 10)) | ((CR.set == "IPF") & (CR.cores_present_IPF >= 8))
CR = CR[keep].copy()
# disease-adjusted model is not interpretable for types (nearly) absent from control cores: abundance is collinear with IPF
RX = {v: abs(pd.to_numeric(X[v], errors="coerce").astype(float).corr((core.sample_group == "IPF").astype(float))) for v in X.columns}
CR["abs_r_x_vs_IPF"] = CR.variable.map(RX)
COLLIN = sorted(v for v, r in RX.items() if r > 0.75); print("adjusted model omitted (|r(x, IPF)| > 0.75):", COLLIN)
CR = CR[~((CR.set == "all_adj_group") & (CR.abs_r_x_vs_IPF > 0.75))].copy()
CR["kind"] = np.where(CR.variable.isin(CLIN), "covariate", "cell type (full object)")
for c_ in ["spearman", "lmm"]:
    CR[f"{c_}_padj"] = CR.groupby(["response", "set"])[f"{c_}_p"].transform(lambda p: multipletests(p.fillna(1), method="fdr_bh")[1])
CR["set"] = CR.set.map({"all": "all cores", "all_adj_group": "all cores, adjusted for IPF vs Control", "IPF": "IPF cores only"})
CR = CR.sort_values(["response", "set", "lmm_p"])
CR.to_csv(OUT / "correlates_programme_states.csv", index=False, float_format="%.5g")
SIG = CR[(CR.lmm_padj < 0.05) | (CR.spearman_padj < 0.05)]
print(f"{len(CR)} tests kept; FDR < 0.05 (LMM): {(CR.lmm_padj < 0.05).sum()}, (Spearman): {(CR.spearman_padj < 0.05).sum()}")
for (r_, s_), d_ in CR.groupby(["response", "set"]):
    t_ = d_.nsmallest(6, "lmm_p")
    print(f"--- {r_} | {s_}: " + "; ".join(f"{v} rho={a:.2f} beta={b:.2f} q={q:.2g}" for v, a, b, q in zip(t_.variable, t_.spearman_rho, t_.lmm_beta_std, t_.lmm_padj)))
table_show(CR.round(4), "correlates_programme_states", f"Correlates of the per-core programme-state abundance ({NOTE}, provisional): Spearman over cores and LMM `scale(y) ~ scale(x) + (1|Subject)` (LRT; standardised beta) for all cores, all cores adjusted for IPF vs Control, and IPF cores only; BH per response x set and method. Cell-type predictors are full-object fractions of all nuclei (logit).")

# %%
RESP_LAB = {"HAS1prog_frac_fib": "HAS1prog % fib", "HAS1prog_meanz": "HAS1prog mean z", "PLIN2prog_frac_fib": "PLIN2prog % fib", "PLIN2prog_meanz": "PLIN2prog mean z"}
SET_LAB = {"all cores": "all", "all cores, adjusted for IPF vs Control": "adj. IPF", "IPF cores only": "IPF only"}
CR["col"] = CR.response.map(RESP_LAB) + " | " + CR.set.map(SET_LAB)
cols_order = [f"{RESP_LAB[r]} | {SET_LAB[s]}" for r in RESP_LAB for s in SET_LAB]
H = CR.pivot_table(index="variable", columns="col", values="lmm_beta_std").reindex(columns=cols_order)
Q = CR.pivot_table(index="variable", columns="col", values="lmm_padj").reindex(columns=cols_order)
QS = CR.pivot_table(index="variable", columns="col", values="spearman_padj").reindex(columns=cols_order)
show_rows = list(CLIN) + [v for v in H.index if v not in CLIN and ((Q.loc[v] < 0.1).any() or (QS.loc[v] < 0.05).any())]
show_rows += [v for v in ["Fibroblast_Fibrotic", "AberrantBasaloid", "MacProfibrotic", "AlvIntermediate", "ATI", "ATII", "VE_Venule-pb"] if v in H.index and v not in show_rows]
rest_ = [v for v in H.index if v not in show_rows]
Hs = H.loc[[v for v in show_rows if v in H.index]]; Qs = Q.loc[Hs.index]
QSs = QS.loc[Hs.index]
ann = pd.DataFrame(np.where(Qs < 0.01, "**", np.where(Qs < 0.05, "*", np.where(Qs < 0.1, "+", ""))), index=Hs.index, columns=Hs.columns) + pd.DataFrame(np.where(QSs < 0.05, " s", ""), index=Hs.index, columns=Hs.columns)
from matplotlib.colors import LinearSegmentedColormap
cm = LinearSegmentedColormap.from_list("crick_div", HEATMAP_DIVERGING)
fig, ax = plt.subplots(figsize=(13, 0.32 * len(Hs) + 2.5))
sns.heatmap(Hs.clip(-1, 1), cmap=cm, vmin=-1, vmax=1, annot=ann, fmt="", annot_kws=dict(fontsize=10, fontweight="bold"), linewidths=0, cbar_kws=dict(label="standardised LMM beta", shrink=0.5), ax=ax)
for x_ in [3, 6, 9]: ax.axvline(x_, color="#333333", lw=0.8)
ax.axhline(len(CLIN), color="#333333", lw=0.8)
ax.set_xlabel(""); ax.set_ylabel(""); ax.set_title(f"Correlates of programme-state abundance per core\n{NOTE}; LMM with subject random effect; * FDR < 0.05, ** < 0.01, + < 0.1; s = Spearman FDR < 0.05; blank = not tested", loc="left", fontsize=11)
plt.setp(ax.get_xticklabels(), rotation=45, ha="right", fontsize=8); plt.setp(ax.get_yticklabels(), fontsize=8)
fig_show(fig, "correlates_heatmap", f"Correlates of the per-core HAS1prog / PLIN2prog abundance (% of fibroblasts, logit) and of the core mean null z: standardised LMM coefficient (subject random effect) for covariates (top block) and the full-object fraction of other cell types (bottom block); columns = all cores, all cores adjusted for IPF vs Control, IPF cores only. Marks: LMM FDR ** < 0.01, * < 0.05, + < 0.1; s = Spearman FDR < 0.05; empty cells = not tested (disease-adjusted model omitted where |r(x, IPF)| > 0.75). Shown: all covariates, every cell type with LMM FDR < 0.1 or Spearman FDR < 0.05 in any column and pre-specified types of interest ({len(rest_)} further types in the table). Sex not modelled (one female subject). {NOTE}; provisional.", dpi=200)

# %%
top = (CR[(CR.response.str.endswith("frac_fib")) & (CR.set == "all cores") & (CR.variable != "fib_frac_all (sketch)")].sort_values("lmm_p").groupby("response").head(4))
top2 = CR[(CR.response.str.endswith("frac_fib")) & (CR.set == "IPF cores only")].sort_values("lmm_p").groupby("response").head(2)
pre = CR[(CR.response.str.endswith("frac_fib")) & (CR.set == "all cores") & CR.variable.isin(["fibrosis_score"])]
TOP = pd.concat([top, top2, pre]).drop_duplicates(["response", "variable"])
rows = []
for _, r in TOP.iterrows():
    s = r.response.replace("_frac_fib", "")
    xv = core[CLIN[r.variable]] if r.variable in CLIN else core[f"full_pct__{r.variable}"]
    rows.append(pd.DataFrame({"x": xv.values, "y": 100 * core[f"frac_fib_{s}"].values, "fibrosis_grade": core.fibrosis_grade.astype(str).values, "Subject_ID": core.Subject_ID.values,
                              "panel": f"{s} vs {r.variable}{'' if r.variable in CLIN else ' (% all nuclei, full)'}\nrho {r.spearman_rho:.2f}, LMM q {r.lmm_padj:.2g} (all) "}))
SCD = pd.concat(rows); SCD["fibrosis_grade"] = pd.Categorical(SCD.fibrosis_grade, GRADES)
items = []                                                   # one scatter plot per correlate in a JS-free drop-down
for k, (pan, d_) in enumerate(SCD.groupby("panel", sort=False), 1):
    p = (ggplot(d_, aes("x", "y")) + geom_smooth(method="lm", se=False, color="#666666", linetype="dashed", size=0.5)
         + geom_point(aes(fill="fibrosis_grade"), color="#333333", size=2.6, stroke=0.3)
         + scale_fill_manual(values=GRADE_COL) + labs(title=pan.split("\n")[0], subtitle=f"{pan.split(chr(10))[1]}; {NOTE}", x=pan.split("\n")[0].split(" vs ", 1)[1], y="% of fibroblast nuclei", fill="")
         + theme_crick(10) + theme(figure_size=(6.5, 5)))
    base = f"correlates_scatter_{k:02d}_{safe(pan.split(chr(10))[0])}"[:90]; gg_save(p, base, width=6.5, height=5)
    items.append(dict(label=pan.split("\n")[0], base=base,
                      text=f"{pan.split(chr(10))[0]}: per-core programme-state fraction among fibroblast nuclei against the predictor (points = cores coloured by fibrosis grade; dashed = OLS guide only). "
                           f"{pan.split(chr(10))[1].strip()}. {NOTE}; provisional."))
show(rn_dropdown_figures("correlates_top_scatter", items, prompt="Select correlate:"))

# %% [markdown]
# ## Sensitivity: sketch vs full composition of the predictor cell types
# Spearman correlation over cores between the sketch and the full-object percentage of every cell type; low agreement flags predictors whose sketch-based
# abundance would mislead (the programme-state responses are sketch-based and carry this uncertainty).

# %%
sk = pd.DataFrame([dict(celltype=c, rho_sketch_vs_full=stats.spearmanr(core[f"sketch_pct__{c}"], core[f"full_pct__{c}"])[0] if f"sketch_pct__{c}" in core else np.nan,
                        mean_pct_full=core[f"full_pct__{c}"].mean(), mean_pct_sketch=core.get(f"sketch_pct__{c}", pd.Series(np.nan)).mean()) for c in CTYPES]).sort_values("rho_sketch_vs_full")
sk.to_csv(OUT / "composition_sketch_vs_full_per_core.csv", index=False, float_format="%.4g")
fibsk = sk[sk.celltype.isin(FIB)]; print(fibsk.round(3).to_string(index=False)); print(f"median rho over types: {sk.rho_sketch_vs_full.median():.3f}")
table_show(sk.round(4), "composition_sketch_vs_full", f"Per-core cell-type percentages, geosketch vs full object: Spearman rho over the 54 cores and mean percentages (the sketch over-samples rare types). Median rho {sk.rho_sketch_vs_full.median():.2f}.")
print(f"chapter run time {(time.time() - T0) / 60:.1f} min")
