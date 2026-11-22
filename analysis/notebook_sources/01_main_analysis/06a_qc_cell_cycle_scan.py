# title: QC: cell-cycle regression and counts-source scan (geosketch)
# %% [markdown]
# # QC: counts source and cell-cycle regression scan (geosketch)
#
# **Sketch pilot on the 50,000-nucleus geometric sketch** (`USE_GEOSKETCH = True`; this chapter always uses the geosketch and
# changes no object). It contains two sweeps:
#
# 1. **Counts source for the normalisation**: the DecontX-corrected counts (`decontX_counts`, current default) against the raw counts
#    (`counts`). DecontX ran per core **without a background (empty-droplet) profile**, median contamination 25 %, 27 % of all counts
#    removed (chapter *Ambient RNA and doublets*), which may be too aggressive. Both sources are normalised identically (shifted
#    logarithm), receive their own batch-aware variable genes and PCA, and are compared on marker specificity in the wrong lineage
#    (SFTPC, SCGB1A1, HBB ...) and on PCA structure. The result is a **recommendation only**: the cell-cycle / integration sweeps below
#    and all later chapters keep the current `decontX_counts` / `lognorm` layers.
# 2. **Cell-cycle treatment**: three variants, each combined with five integration strategies (batch key `sampleName`; the
#    diagnosis is never a batch variable):
#
# | cell-cycle variant | PCA-based methods (unintegrated, Harmony, BBKNN) | scVI / scANVI |
# |---|---|---|
# | `none` | PCA of the log-normalised variable genes | no covariate |
# | `partial` | regress out `S_score - G2M_score` before PCA (keeps the cycling vs non-cycling difference) | `S_score - G2M_score` as continuous covariate |
# | `full` | regress out `S_score` and `G2M_score` before PCA | both scores as continuous covariates |
#
# **Cell-cycle metrics**: variance of the latent space explained by the S/G2M scores, separation by phase within cell types (phase
# silhouette) and co-localisation of the manuscript cycling populations (`CellCycle`, `Assorted_CC`, `Bmemory_CC`) with their lineage,
# together with the scib-metrics total score of the best method per variant (methods: next chapter).
#
# **Selection rule** (analyst decision 2026-11-21): a variant is a **clear front-runner** if its best method's scib total score exceeds every
# other variant's best by at least 0.02 and its bio-conservation score is not lower. Otherwise the best-practices default is used: **no regression**.
#
# scVI and scANVI are trained in clean python processes (one per variant, in parallel; models in `workdir/analysis/models/geosketch/<variant>/`), all
# other steps use fixed seeds. Results are stored in `workdir/analysis/integration_scan_geosketch/`. The batch label for the integration is `sampleName`
# (54 cores); scANVI uses the manuscript label `renamedFinal` (47 types) as the biological label. **Note:** scANVI is trained with the labels that also score
# the bio-conservation metrics, which favours it; scVI is its label-free counterpart. Labels with fewer than 20 nuclei in the sketch are excluded from
# the scib label set.

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Regressing out cell-cycle scores can remove biology (proliferating cell states); compare treatments before choosing one.
# - Never use the biological condition (here IPF vs Control) as the batch variable - it would remove the signal of interest.
# - Ambient RNA correction without an empty-droplet background is model-based and can remove real expression of abundant markers; check marker specificity before and after.
#
# Further reading: [Data integration](https://www.sc-best-practices.org/cellular_structure/integration.html){target="_blank"} · [Ambient RNA](https://www.sc-best-practices.org/preprocessing_visualization/quality_control.html){target="_blank"}
# :::

# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("06a_qc_cell_cycle_scan.ipynb")
import scanpy as sc, anndata as ad, scipy.sparse as sp, matplotlib.pyplot as plt, seaborn as sns, time, torch, subprocess
A_ = design["analysis"]; BATCH = A_["integration_batch_key"]; LABEL = A_["integration_bio_label"]; NPC = int(A_["n_pcs"])
NHVG = int(A_["n_integration_features"])
NCPU = int(os.environ.get("SLURM_CPUS_PER_TASK", "8")); torch.set_num_threads(NCPU); sc.settings.n_jobs = NCPU
adata, use_gs = load_input(design, ROOT, use_geosketch=USE_GEOSKETCH, force="geosketch")      # always the geosketch (pilot sweeps)
NOTE = object_note(adata, use_gs); timings = {}
adata.obs["CC_difference"] = adata.obs["S_score"] - adata.obs["G2M_score"]
VARIANTS = {"none": [], "partial": ["CC_difference"], "full": ["S_score", "G2M_score"]}
MARGIN = 0.02; LABEL_MIN = 20
PH = {"G1": "#BEBEBE", "S": "#3264B9", "G2M": "#C669FF"}
SCAN = V2WORK / "integration_scan_geosketch"; SCAN.mkdir(parents=True, exist_ok=True)
show(rn_tables_init())

# %% [markdown]
# ## Counts source: DecontX counts vs raw counts

# %%
SRC = {"decontX": "decontX_counts", "raw": "counts"}
lineage = adata.obs.cta_author_lineage.astype(str).values; lab_all = adata.obs[LABEL].astype(str).values
# lineage-restricted markers (expected lineage) and ambient-type genes without a lineage (haemoglobin: red cells are not part of the data)
MARKERS = {"SFTPC": ["Epithelial"], "SFTPB": ["Epithelial"], "NAPSA": ["Epithelial"], "SCGB1A1": ["Epithelial"], "SCGB3A2": ["Epithelial"],
           "KRT5": ["Epithelial"], "IGKC": ["Immune"], "JCHAIN": ["Immune"], "PTPRC": ["Immune"], "COL1A1": ["Stromal"], "COL3A1": ["Stromal"],
           "DCN": ["Stromal"], "VWF": ["Endothelial"], "CLDN5": ["Endothelial"], "HBB": [], "HBA1": [], "HBA2": []}
MARKERS = {g: l for g, l in MARKERS.items() if g in adata.var_names}
LINEAGES = sorted(set(lineage)); print("lineages:", LINEAGES, "| markers present:", list(MARKERS))
csrc, rows, pcs = {}, [], {}
for k, layer in SRC.items():
    t0 = time.time()
    x = ad.AnnData(X=adata.layers[layer].copy().astype(np.float32), obs=adata.obs[[BATCH]].copy(), var=pd.DataFrame(index=adata.var_names))
    x.layers["counts"] = x.X.copy()
    try:
        sc.pp.highly_variable_genes(x, layer="counts", flavor="seurat_v3", n_top_genes=NHVG, batch_key=BATCH, span=0.5)
    except Exception as e:
        print(k, "per-core HVG failed:", e, "-> single batch"); sc.pp.highly_variable_genes(x, layer="counts", flavor="seurat_v3", n_top_genes=NHVG, span=0.5)
    sc.pp.normalize_total(x, target_sum=None); sc.pp.log1p(x)
    sc.pp.pca(x, n_comps=NPC, mask_var="highly_variable", random_state=0)
    sc.pp.neighbors(x, n_pcs=NPC, random_state=0); sc.tl.umap(x, random_state=0)
    csrc[k] = x; timings[f"counts_source_{k}"] = time.time() - t0
    X = x[:, list(MARKERS)].X.toarray() if sp.issparse(x.X) else np.asarray(x[:, list(MARKERS)].X)
    Cn = x[:, list(MARKERS)].layers["counts"]; Cn = np.round(Cn.toarray() if sp.issparse(Cn) else np.asarray(Cn))      # counts as seen by scVI (rounded)
    for j, g in enumerate(MARKERS):
        for lin in LINEAGES:
            m = lineage == lin
            rows.append(dict(source=k, gene=g, lineage=lin, expected=lin in MARKERS[g], pct_detected=100 * float((Cn[m, j] >= 1).mean()),
                             mean_lognorm=float(X[m, j].mean()), n_nuclei=int(m.sum())))
mk = pd.DataFrame(rows)
print("normalisation + HVG + PCA + UMAP per source (s):", {k: round(v) for k, v in timings.items() if k.startswith("counts_source")})
hv_overlap = len(set(csrc["decontX"].var_names[csrc["decontX"].var.highly_variable]) & set(csrc["raw"].var_names[csrc["raw"].var.highly_variable]))
print("HVG overlap decontX / raw:", hv_overlap, "of", NHVG)

# %%
# marker specificity summary: off-lineage detection of lineage markers, on-lineage retention, haemoglobin detection
spec_rows = []
for k in SRC:
    d = mk[mk.source == k]
    lin_m = [g for g in MARKERS if MARKERS[g]]
    off = d[(d.gene.isin(lin_m)) & (~d.expected)].groupby("gene").apply(lambda z: np.average(z.pct_detected, weights=z.n_nuclei), include_groups=False)
    on = d[(d.gene.isin(lin_m)) & (d.expected)].groupby("gene").mean_lognorm.mean()
    hb = d[d.gene.isin([g for g in MARKERS if not MARKERS[g]])].groupby("gene").apply(lambda z: np.average(z.pct_detected, weights=z.n_nuclei), include_groups=False)
    offx = d[(d.gene.isin(lin_m)) & (~d.expected)].groupby("gene").apply(lambda z: np.average(z.mean_lognorm, weights=z.n_nuclei), include_groups=False)
    ratio = (offx / on).dropna()
    hbx = d[d.gene.isin([g for g in MARKERS if not MARKERS[g]])].groupby("gene").apply(lambda z: np.average(z.mean_lognorm, weights=z.n_nuclei), include_groups=False)
    spec_rows.append(dict(source=k, median_offon_expression_ratio=float(ratio.median()), SFTPC_offon_ratio=float(ratio.get("SFTPC", np.nan)),
                          SCGB1A1_offon_ratio=float(ratio.get("SCGB1A1", np.nan)), hb_mean_lognorm=float(hbx.mean()) if len(hbx) else np.nan,
                          median_offlineage_detection_pct=float(off.median()), mean_offlineage_detection_pct=float(off.mean()),
                          median_onlineage_mean_lognorm=float(on.median()), hb_detection_pct=float(hb.mean()) if len(hb) else np.nan,
                          SFTPC_offlineage_pct=float(off.get("SFTPC", np.nan)), SCGB1A1_offlineage_pct=float(off.get("SCGB1A1", np.nan)),
                          HBB_detection_pct=float(hb.get("HBB", np.nan))))
spec = pd.DataFrame(spec_rows).set_index("source")
on_ret = (mk[(mk.expected)].groupby(["source", "gene"]).mean_lognorm.mean().unstack(0).assign(ratio=lambda z: z.decontX / z.raw))
spec.loc["decontX", "onlineage_retention_decontX_over_raw"] = float(on_ret.ratio.median())
print(spec.round(3).T.to_string())

# %%
# PCA structure
from sklearn.neighbors import NearestNeighbors
from sklearn.metrics import silhouette_samples
rng = np.random.default_rng(0); sub = rng.choice(adata.n_obs, min(10000, adata.n_obs), replace=False)
pca_rows, pc_r2 = [], []
tot = np.log10(adata.obs.total_counts.values.astype(float)); dxc = adata.obs.decontX_contamination.values.astype(float)
bat = adata.obs[BATCH].astype(str).values; p_b = pd.Series(bat).value_counts(normalize=True); exp_same = float((p_b ** 2).sum())
for k, x in csrc.items():
    P = np.asarray(x.obsm["X_pca"]); vr = x.uns["pca"]["variance_ratio"]
    nn = NearestNeighbors(n_neighbors=31, n_jobs=NCPU).fit(P).kneighbors(P, return_distance=False)[:, 1:]
    lab = pd.Categorical(lab_all).codes; lin = pd.Categorical(lineage).codes; b = pd.Categorical(bat).codes
    pur = float((lab[nn] == lab[:, None]).mean()); pur_l = float((lin[nn] == lin[:, None]).mean()); same_b = float((b[nn] == b[:, None]).mean())
    sil = float(silhouette_samples(P[sub], lab_all[sub]).mean())
    var_pc = P.var(0)
    r2c = np.array([np.corrcoef(P[:, i], dxc)[0, 1] ** 2 for i in range(NPC)]); r2t = np.array([np.corrcoef(P[:, i], tot)[0, 1] ** 2 for i in range(NPC)])
    pca_rows.append(dict(source=k, cum_var_pc10_pct=100 * float(vr[:10].sum()), cum_var_pc30_pct=100 * float(vr.sum()), knn30_label_purity=pur,
                         knn30_lineage_purity=pur_l, batch_neighbour_enrichment=same_b / exp_same, silhouette_label_pca=sil,
                         decontX_contamination_variance_share=float((r2c * var_pc).sum() / var_pc.sum()),
                         total_counts_variance_share=float((r2t * var_pc).sum() / var_pc.sum())))
    pc_r2.append(pd.DataFrame(dict(source=k, PC=np.arange(1, NPC + 1), pct_var=100 * vr, r2_contamination=r2c, r2_log_total_counts=r2t)))
pca_s = pd.DataFrame(pca_rows).set_index("source"); pc_r2 = pd.concat(pc_r2)
print(pca_s.round(4).T.to_string())

# %% [markdown]
# ### Marker specificity and PCA structure

# %%
PALS = {"decontX": "#3264B9", "raw": "#BEBEBE"}
fig, axes = plt.subplots(2, 2, figsize=(14, 9)); axes = axes.ravel()
lin_m = [g for g in MARKERS if MARKERS[g]]; hb_g = [g for g in MARKERS if not MARKERS[g]]
wavg = lambda z, c: np.average(z[c], weights=z.n_nuclei)
off = mk[(mk.gene.isin(lin_m)) & (~mk.expected)].groupby(["source", "gene"]).apply(lambda z: wavg(z, "pct_detected"), include_groups=False).rename("v").reset_index()
sns.barplot(data=off, x="gene", y="v", hue="source", palette=PALS, ax=axes[0]); axes[0].set_ylabel("% of nuclei with rounded count >= 1")
axes[0].set_title("Lineage markers: detection in the wrong lineages", loc="left", fontsize=10)
offx = mk[(mk.gene.isin(lin_m)) & (~mk.expected)].groupby(["source", "gene"]).apply(lambda z: wavg(z, "mean_lognorm"), include_groups=False).rename("off").reset_index()
onx = mk[mk.expected].groupby(["source", "gene"]).mean_lognorm.mean().rename("on").reset_index(); rr = offx.merge(onx, on=["source", "gene"]); rr["v"] = rr.off / rr.on
sns.barplot(data=rr, x="gene", y="v", hue="source", palette=PALS, ax=axes[1]); axes[1].set_ylabel("mean expression wrong lineage / expected lineage")
axes[1].set_title("Lineage markers: leakage ratio (lower = more specific)", loc="left", fontsize=10)
hbd = mk[mk.gene.isin(hb_g)].groupby(["source", "gene"]).apply(lambda z: wavg(z, "mean_lognorm"), include_groups=False).rename("v").reset_index()
sns.barplot(data=hbd, x="gene", y="v", hue="source", palette=PALS, ax=axes[2]); axes[2].set_ylabel("mean log-normalised expression, all nuclei")
axes[2].set_title("Haemoglobin (ambient-type; no red cells in the data)", loc="left", fontsize=10)
onl = mk[mk.expected].groupby(["source", "gene"]).mean_lognorm.mean().rename("v").reset_index()
sns.barplot(data=onl, x="gene", y="v", hue="source", palette=PALS, ax=axes[3]); axes[3].set_ylabel("mean log-normalised expression")
axes[3].set_title("Lineage markers: expression in the expected lineage", loc="left", fontsize=10)
for ax in axes: ax.legend(frameon=False, fontsize=8); ax.set_xlabel(""); ax.tick_params(axis="x", rotation=60)
fig.tight_layout()
fig_show(fig, "counts_source_marker_specificity", f"DecontX counts vs raw counts. Top left: percentage of nuclei in the lineages where the marker is NOT expected (weighted average) with a rounded count of at least 1; "
         f"top right: mean expression in the wrong lineages divided by mean expression in the expected lineage (leakage ratio); bottom left: haemoglobin genes (ambient-type); bottom right: mean expression of the lineage markers in their expected lineage ({NOTE}).")
table_show(mk.round(4), "counts_source_marker_table", f"Detection (% nuclei) and mean log-normalised expression of lineage markers and haemoglobin genes per author lineage for both counts sources; 'expected' marks the lineage where the marker belongs ({NOTE}).")
table_show(spec.reset_index().round(4), "counts_source_specificity_summary", "Marker-specificity summary per counts source.")

fig, axes = plt.subplots(1, 3, figsize=(17, 4.5))
for k, c in (("decontX", "#3264B9"), ("raw", "#BEBEBE")):
    d = pc_r2[pc_r2.source == k]
    axes[0].plot(d.PC, d.pct_var, "o-", ms=3, color=c, label=k); axes[1].plot(d.PC, d.r2_contamination, "o-", ms=3, color=c, label=k); axes[2].plot(d.PC, d.r2_log_total_counts, "o-", ms=3, color=c, label=k)
for ax, t, yl in zip(axes, ("PCA variance (elbow)", "PC association with DecontX contamination estimate", "PC association with log10 total counts"), ("% variance", "r$^2$", "r$^2$")):
    ax.set_title(t, loc="left", fontsize=10); ax.set_xlabel("principal component"); ax.set_ylabel(yl); ax.legend(frameon=False)
fig_show(fig, "counts_source_pca", f"PCA structure of the two counts sources (own variable genes and PCA of the {NOTE}): variance per component, and the squared correlation of each component with the "
         "per-nucleus DecontX contamination estimate and with log10 total counts.")
table_show(pca_s.reset_index().round(4), "counts_source_pca_summary", "PCA summary per counts source: cumulative variance, 30-nearest-neighbour purity for the manuscript label (renamedFinal) and the author lineage, "
           "enrichment of same-core neighbours over random (1 = well mixed), label silhouette on 10,000 nuclei, and the variance-weighted share of PCA variance explained by the contamination estimate and by total counts.")

# %%
items = []
for gene in ("lineage", "SFTPC", "SCGB1A1", "HBB"):
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    for ax, (k, x) in zip(axes, csrc.items()):
        xy = np.asarray(x.obsm["X_umap"]); o = np.random.default_rng(0).permutation(x.n_obs)
        if gene == "lineage":
            pal = categorical_colors(LINEAGES); ax.scatter(xy[o, 0], xy[o, 1], c=pd.Series(lineage).iloc[o].map(pal), s=0.8, linewidths=0, rasterized=True)
            ax.legend(handles=[plt.Line2D([0], [0], marker="o", ls="", color=c, label=l, markersize=5) for l, c in pal.items()], frameon=False, fontsize=7)
        else:
            v = np.asarray(x[:, gene].X.todense()).ravel() if sp.issparse(x.X) else np.asarray(x[:, gene].X).ravel()
            s_ = ax.scatter(xy[o, 0], xy[o, 1], c=v[o], s=0.8, linewidths=0, cmap="viridis", rasterized=True); plt.colorbar(s_, ax=ax, fraction=0.04)
        ax.set_xticks([]); ax.set_yticks([]); ax.grid(False); ax.set_title(f"{k} counts: {gene if gene != 'lineage' else 'author lineage'}", loc="left", fontsize=10)
    base = f"counts_source_umap_{safe(gene)}"; rn_save_fig(fig, base, dpi=110); plt.close(fig)
    items.append(dict(label=gene if gene != "lineage" else "author lineage", base=base, text=f"UMAP of the PCA of the DecontX counts (left) and the raw counts (right) coloured by {gene if gene != 'lineage' else 'author lineage'} ({NOTE})."))
show(rn_dropdown_figures("counts_source_umaps", items, prompt="Colour by:"))

# %% [markdown]
# ### Recommendation: counts source

# %%
d_, r_ = spec.loc["decontX"], spec.loc["raw"]; pa, pr = pca_s.loc["decontX"], pca_s.loc["raw"]
better_spec = d_.median_offon_expression_ratio <= 0.8 * r_.median_offon_expression_ratio
purity_ok = pa.knn30_label_purity >= pr.knn30_label_purity - 0.01
retained = spec.loc["decontX", "onlineage_retention_decontX_over_raw"] >= 0.8
counts_choice = "decontX_counts" if (better_spec and purity_ok and retained) else "counts"
c_rule = (f"median off-/on-lineage expression ratio of the lineage markers decontX {d_.median_offon_expression_ratio:.3f} vs raw {r_.median_offon_expression_ratio:.3f} "
          f"(decontX must be >= 20% lower: {bool(better_spec)}; median off-lineage detection {d_.median_offlineage_detection_pct:.2f}% vs {r_.median_offlineage_detection_pct:.2f}%); kNN label purity decontX {pa.knn30_label_purity:.3f} vs raw {pr.knn30_label_purity:.3f} "
          f"(decontX not more than 0.01 lower: {bool(purity_ok)}); median on-lineage expression retained by decontX {spec.loc['decontX', 'onlineage_retention_decontX_over_raw']:.2f} (>= 0.8: {bool(retained)})")
show(f"**Counts source recommendation: `{counts_choice}`** ({c_rule}). Recommendation only, pending analyst confirmation; the sweeps below use `decontX_counts`.")
json.dump(dict(recommended=counts_choice, rule=c_rule, specificity=spec.reset_index().to_dict("records"), pca=pca_s.reset_index().to_dict("records"),
               hvg_overlap=hv_overlap, n_hvg=NHVG, n_cells=int(adata.n_obs), date=datetime.date.today().isoformat(), used_for_sweeps="decontX_counts"),
          open(SCAN / "counts_source_choice.json", "w"), indent=1, default=float)
del csrc

# %% [markdown]
# ## PCA per cell-cycle variant

# %%
hvg = adata.var_names[adata.var.highly_variable]
for v, keys in VARIANTS.items():
    t0 = time.time()
    x = ad.AnnData(X=adata[:, hvg].layers["lognorm"].copy(), obs=adata.obs[["S_score", "G2M_score", "CC_difference"]].copy())
    if keys: sc.pp.regress_out(x, keys, n_jobs=NCPU)
    sc.pp.pca(x, n_comps=NPC, random_state=0)
    adata.obsm[f"X_pca_{v}"] = x.obsm["X_pca"]; timings[f"pca_{v}"] = time.time() - t0
del x

# %% [markdown]
# ## scVI and scANVI per variant (parallel clean processes), Harmony and BBKNN

# %%
import harmonypy, bbknn
hv = adata[:, hvg].copy()
hv.layers["counts_int"] = hv.layers["decontX_counts"].copy(); hv.layers["counts_int"].data = np.round(hv.layers["counts_int"].data)
hv.layers["counts_int"].eliminate_zeros()
max_ep = 20 if DEV else min(400, int(np.round(20000 / hv.n_obs * 400)) + 50)
MODELS = V2WORK / "models" / "geosketch"; MODELS.mkdir(parents=True, exist_ok=True)
TRAIN = str(Path.cwd().parent / "lib" / "train_scvi.py")
todo = []
for v, keys in VARIANTS.items():
    lat_f = MODELS / v / "latent.npz"
    if lat_f.exists() and (np.load(lat_f, allow_pickle=True)["obs_names"] == np.asarray(adata.obs_names)).all():
        print(f"{v}: scVI / scANVI results found and reused ({lat_f.parent})"); continue
    hvv = hv.copy(); hvv.obs = hvv.obs[[BATCH, "meta_Dataset", LABEL] + keys].copy()
    for k_ in list(hvv.layers):
        if k_ != "counts_int": del hvv.layers[k_]
    hvv.obsm = {}; hvv.varm = {}; hvv.obsp = {}; hvv.uns = {}
    (MODELS / v).mkdir(parents=True, exist_ok=True); inp = MODELS / f"input_{v}.h5ad"; hvv.write_h5ad(inp); del hvv; todo.append((v, keys, inp))
procs = []; thr = max(1, NCPU // max(1, len(todo)))
for v, keys, inp in todo:
    env = dict(os.environ, SLURM_CPUS_PER_TASK=str(thr)); lf = open(MODELS / v / "train.log", "w")
    procs.append((v, inp, lf, subprocess.Popen([sys.executable, TRAIN, str(inp), str(MODELS / v), BATCH, LABEL, str(max_ep), str(5 if DEV else 30), ",".join(keys)],
                                               env=env, stdout=lf, stderr=subprocess.STDOUT, text=True)))
print(f"training {[p[0] for p in procs]} in parallel, {thr} threads each, max {max_ep} scVI epochs")
for v, inp, lf, p in procs:
    rc = p.wait(); lf.close(); tail = (MODELS / v / "train.log").read_text()[-800:]
    assert rc == 0 and "TRAIN_OK" in tail, f"{v}: training failed:\n{tail}"; inp.unlink(); print(v, "TRAIN_OK")
REPS, hist, BB = {}, [], {}
for v, keys in VARIANTS.items():
    pc = f"X_pca_{v}"; REPS[("unintegrated", v)] = pc
    t0 = time.time()
    ho = harmonypy.run_harmony(np.asarray(adata.obsm[pc]), adata.obs, [BATCH], max_iter_harmony=20, random_state=0)
    Z = np.asarray(ho.Z_corr); adata.obsm[f"X_harmony_{v}"] = Z.T if Z.shape[0] == NPC else Z
    REPS[("harmony", v)] = f"X_harmony_{v}"; timings[f"harmony_{v}"] = time.time() - t0
    t0 = time.time()
    bb = ad.AnnData(obs=adata.obs[[BATCH]].copy(), obsm={"X_pca": adata.obsm[pc]})
    bbknn.bbknn(bb, batch_key=BATCH, use_rep="X_pca", n_pcs=NPC, neighbors_within_batch=3)
    sc.tl.umap(bb, random_state=0); adata.obsm[f"X_umap_bbknn_{v}"] = bb.obsm["X_umap"]
    BB[v] = (bb.obsp["connectivities"], bb.obsp["distances"]); timings[f"bbknn_{v}"] = time.time() - t0
    lat = np.load(MODELS / v / "latent.npz", allow_pickle=True); assert (lat["obs_names"] == np.asarray(adata.obs_names)).all()
    adata.obsm[f"X_scVI_{v}"] = lat["X_scVI"]; adata.obsm[f"X_scANVI_{v}"] = lat["X_scANVI"]
    REPS[("scVI", v)] = f"X_scVI_{v}"; REPS[("scANVI", v)] = f"X_scANVI_{v}"
    pr = pd.read_csv(MODELS / v / "scanvi_predictions.csv").set_index("cell_id").reindex(adata.obs_names)
    adata.obs[f"cta_scanvi_{v}"] = pd.Categorical(pr["label"].values); adata.obs[f"cta_scanvi_prob_{v}"] = pr["prob"].values
    tj = json.loads((MODELS / v / "timing.json").read_text()); timings[f"scVI_{v}"] = tj["scVI_s"]; timings[f"scANVI_{v}"] = tj["scANVI_s"]
    hist.append(pd.read_csv(MODELS / v / "history.csv").assign(variant=v))
hist = pd.concat(hist); del hv
print({k: round(t) for k, t in timings.items()})

# %% [markdown]
# ## UMAPs

# %%
# UMAP of every method / variant (shown in the next chapter)
for (m, v), rep in REPS.items():
    sc.pp.neighbors(adata, use_rep=rep, key_added="nn_tmp", random_state=0)
    sc.tl.umap(adata, neighbors_key="nn_tmp", random_state=0); adata.obsm[f"X_umap_{m}_{v}"] = adata.obsm["X_umap"].copy()
del adata.uns["nn_tmp"]; adata.obsp.pop("nn_tmp_connectivities", None); adata.obsp.pop("nn_tmp_distances", None)
COMBOS = [(m, v) for v in VARIANTS for m in ["unintegrated", "harmony", "bbknn", "scVI", "scANVI"]]

# %% [markdown]
# ## scib-metrics and graph-based metrics (clean python process)
#
# The scib-metrics benchmark (jax) runs in a clean python process (`lib/run_scib.py`): in the notebook kernel (rpy2, numba, torch loaded) jax / XLA failed with an LLVM allocation error on the 50,000-nucleus sketch.

# %%
COMBOS = [(m, v) for v in VARIANTS for m in ["unintegrated", "harmony", "bbknn", "scVI", "scANVI"]]
sc_in = ad.AnnData(obs=adata.obs[[BATCH, LABEL]].copy(), obsm={k: np.asarray(adata.obsm[k]) for k in set(REPS.values())},
                   obsp={f"bbknn_distances_{v}": BB[v][1] for v in VARIANTS}, uns={"reps": json.dumps({f"{m}|{v}": k for (m, v), k in REPS.items()})})
SCIBDIR = V2WORK / "scib_run"; SCIBDIR.mkdir(exist_ok=True); sc_f = SCIBDIR / "scib_input.h5ad"; sc_in.write_h5ad(sc_f); del sc_in
t0 = time.time(); procs = []; thr = max(1, NCPU // len(VARIANTS))
_prev = SCAN / "cell_cycle_choice.json"
reuse_scib = all((SCIBDIR / v / f).exists() for v in VARIANTS for f in ("graph_metrics_raw.csv", "scib_labelset.json", "scib_scores_raw.csv")) and _prev.exists()
if reuse_scib: print("scib-metrics / graph metrics of the previous run reused (same embeddings: fixed seeds, models reused):", SCIBDIR)
for v in ([] if reuse_scib else VARIANTS):       # one clean process per cell-cycle variant, run in parallel
    lf = open(SCIBDIR / f"scib_{v}.log", "w")
    procs.append((v, lf, subprocess.Popen([sys.executable, str(Path.cwd().parent / "lib" / "run_scib.py"), str(sc_f), str(SCIBDIR), BATCH, LABEL, str(thr), str(LABEL_MIN), v],
                                          stdout=lf, stderr=subprocess.STDOUT, env=dict(os.environ))))
for v, lf, p_ in procs:
    rc = p_.wait(); lf.close(); log = (SCIBDIR / f"scib_{v}.log").read_text(); assert rc == 0 and "SCIB_OK" in log, f"{v}: {log[-3000:]}"; print(v, "SCIB_OK")
timings["scib"] = json.load(open(_prev))["timings_s"]["scib"] if reuse_scib else time.time() - t0
lset = json.load(open(SCIBDIR / "none" / "scib_labelset.json")); print(f"scib label set: {lset['n_labels']} labels with >= {LABEL_MIN} nuclei; excluded: {lset['excluded']}; {lset['n_labelled']:,} nuclei")
res = pd.concat([pd.read_csv(SCIBDIR / v / "scib_scores_raw.csv", index_col=0) for v in VARIANTS]); mtype = pd.read_csv(SCIBDIR / "none" / "scib_metric_types.csv", index_col=0).iloc[:, 0]
inv = {rep: k for k, rep in REPS.items()}
scores = res.copy(); scores.index = pd.MultiIndex.from_tuples([inv[i] for i in scores.index], names=["method", "variant"])
scores = scores.sort_values("Total", ascending=False); print(scores.round(3).to_string())
gm = pd.concat([pd.read_csv(SCIBDIR / v / "graph_metrics_raw.csv") for v in VARIANTS]).set_index(["method", "variant"])
gm["bio_graph"] = gm[["cLISI", "NMI", "ARI"]].mean(1, skipna=True); gm["batch_graph"] = gm[["iLISI", "graph_connectivity", "kBET"]].mean(1, skipna=True)
gm["total_graph"] = 0.6 * gm.bio_graph + 0.4 * gm.batch_graph; gm = gm.sort_values("total_graph", ascending=False)
class _L: n_obs = lset["n_labelled"]
labd = _L()

# %% [markdown]
# ## Cell-cycle metrics

# %%
from sklearn.linear_model import LinearRegression
cc = adata.obs[["S_score", "G2M_score"]].values; phase = adata.obs.Phase.astype(str).values
ct = adata.obs[LABEL].astype(str).values
PROLIF = ["CellCycle", "Assorted_CC", "Bmemory_CC"]; pmask = adata.obs.clusterName.astype(str).isin(PROLIF).values
print(f"cycling nuclei (manuscript types {PROLIF}): {int(pmask.sum())}")
lin_codes = pd.Categorical(lineage).codes
rng = np.random.default_rng(0)
def cc_metrics(X):
    X = np.asarray(X); var = X.var(0)
    r2 = np.array([LinearRegression().fit(cc, X[:, j]).score(cc, X[:, j]) for j in range(X.shape[1])])
    cc_var = float((r2 * var).sum() / var.sum())
    sils = []
    for c in np.unique(ct):
        idx = np.where((ct == c))[0]
        if len(set(phase[idx])) < 2 or len(idx) < 50: continue
        idx = rng.choice(idx, min(len(idx), 2000), replace=False)
        sils.append(silhouette_samples(X[idx], phase[idx]).mean())
    pidx = np.where(pmask)[0]; coloc = np.nan
    if len(pidx) >= 10:
        nn = NearestNeighbors(n_neighbors=16, n_jobs=NCPU).fit(X).kneighbors(X[pidx], return_distance=False)[:, 1:]
        coloc = float(np.mean(lin_codes[nn] == lin_codes[pidx][:, None]))
    return dict(cc_variance_explained=cc_var, phase_silhouette_within_celltype=float(np.mean(sils)) if sils else np.nan,
                cycling_lineage_colocalisation=coloc)
ccm = pd.DataFrame([dict(method=m, variant=v, **cc_metrics(adata.obsm[REPS[(m, v)]] if m != "bbknn" else adata.obsm[f"X_pca_{v}"]))
                    for m, v in COMBOS]).set_index(["method", "variant"])
ccm.loc[ccm.index.get_level_values("method") == "bbknn", ["cc_variance_explained", "phase_silhouette_within_celltype"]] = np.nan
print(ccm.round(3).to_string())

# %% [markdown]
# ## Cell-cycle metrics per variant

# %%
fig, axes = plt.subplots(1, 3, figsize=(16, 4.5))
cm = ccm.reset_index()
for ax, col in zip(axes, ccm.columns):
    sns.barplot(data=cm, x="method", y=col, hue="variant", palette={"none": "#BEBEBE", "partial": "#7DD2FF", "full": "#3264B9"}, ax=ax)
    ax.set_title(col.replace("_", " "), loc="left", fontsize=10); ax.set_xlabel(""); ax.tick_params(axis="x", rotation=45); ax.legend(frameon=False, fontsize=7)
fig_show(fig, "cell_cycle_metrics", f"Cell-cycle metrics per integration method and cell-cycle variant ({NOTE}).")
table_show(ccm.reset_index().round(4), "cell_cycle_metrics_table", "Cell-cycle metrics per method and variant: share of latent variance "
           "explained by the S/G2M scores (lower = less cell-cycle signal), mean phase silhouette within cell types (lower = cells of one type "
           "separate less by phase), and the fraction of the 15 nearest neighbours of the manuscript cycling populations (CellCycle, Assorted_CC, Bmemory_CC) "
           "that belong to the same author lineage (higher = cycling cells stay with their lineage). BBKNN: graph only, not computed.")
items = []
for v in VARIANTS:
    fig = embedding_plot(adata, f"X_umap_unintegrated_{v}", "Phase", f"PCA, cell cycle {v}: phase", NOTE, palette=PH)
    base = f"umap_unintegrated_{v}_phase_scan"; rn_save_fig(fig, base, dpi=110); plt.close(fig)
    items.append(dict(label=f"unintegrated / {v}", base=base, text=f"UMAP of the PCA with cell-cycle variant '{v}', coloured by cell-cycle phase ({NOTE})."))
show(rn_dropdown_figures("umap_phase_by_variant", items, prompt="Cell-cycle variant:"))

# %% [markdown]
# ## Decision: cell-cycle treatment

# %%
best_per_var = scores.reset_index().sort_values("Total", ascending=False).groupby("variant").head(1).set_index("variant")
ranked = best_per_var.sort_values("Total", ascending=False)
top_v, second = ranked.index[0], ranked.iloc[1]
bio_col = [c for c in scores.columns if c.lower().startswith("bio")][0]
clear = (ranked.Total.iloc[0] - second.Total >= MARGIN) and (ranked[bio_col].iloc[0] >= ranked[bio_col].iloc[1:].max())
variant = top_v if clear else "none"
v_rule = (f"clear front-runner: '{top_v}' total {ranked.Total.iloc[0]:.3f} vs next {second.Total:.3f} (margin >= {MARGIN}) with no lower bio-conservation"
          if clear else f"no clear front-runner (best '{top_v}' {ranked.Total.iloc[0]:.3f}, next {second.Total:.3f}; margin < {MARGIN} or lower "
          "bio-conservation): best-practices default, no regression")
table_show(ranked.reset_index()[["variant", "method", "Total", bio_col] + [c for c in ranked.columns if c.lower().startswith("batch")]].round(4),
           "cell_cycle_variant_best", f"Best integration method per cell-cycle variant (scib total = 0.6 x bio-conservation + 0.4 x batch "
           f"correction; {NOTE}).")
show(f"**Cell-cycle treatment: {variant}** ({v_rule}). Recommendation, pending analyst confirmation.")

# %%
# store the scan for the next chapter and for the integration chapter
scores.reset_index().to_csv(SCAN / "scib_scores.csv", index=False); mtype.to_csv(SCAN / "scib_metric_types.csv")
gm.reset_index().to_csv(SCAN / "graph_metrics.csv", index=False); ccm.reset_index().to_csv(SCAN / "cell_cycle_metrics.csv", index=False)
hist.to_csv(SCAN / "training_history.csv", index=False)
np.savez_compressed(SCAN / "umaps.npz", obs_names=np.asarray(adata.obs_names), **{f"{m}__{v}": adata.obsm[f"X_umap_{m}_{v}"] for m, v in COMBOS})
json.dump(dict(cc_variant=variant, cc_rule=v_rule, best_total_per_variant=ranked.Total.round(4).to_dict(), margin=MARGIN,
               n_cells=int(adata.n_obs), n_labelled=int(labd.n_obs), n_labels=int(lset['n_labels']), label_min=LABEL_MIN, max_epochs_scvi=int(max_ep),
               counts_source_recommended=counts_choice,
               timings_s={k: round(t, 1) for k, t in timings.items()}, date=datetime.date.today().isoformat()),
          open(SCAN / "cell_cycle_choice.json", "w"), indent=1)
print("scan results stored in", SCAN)
