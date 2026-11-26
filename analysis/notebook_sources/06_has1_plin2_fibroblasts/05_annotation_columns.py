# title: Annotation and colour columns for the HAS1 / PLIN2 reference-programme states
# %% [markdown]
# # Annotation and colour columns: HAS1hi- and PLIN2+-reference programme states
#
# **Analyst decision (2026-11-25), option B as labels.** Discrete HAS1-high / PLIN2+ fibroblast *cell types* are not resolvable in these nuclei (chapter 04: 0 consensus
# calls). The nuclei in the **top decile within fibroblasts** of the nucleus-aware reference-programme null-z scores (`HAS1hi_sn`, `PLIN2fib_sn`, chapter 04) are
# labelled as **programme states**, not as cell types:
#
# | new level | rule |
# |---|---|
# | `HAS1prog_high_Fibroblast` | fibroblast nucleus (Fibroblast_Alveolar / _Adventitial / _Airway / _Fibrotic) in the HAS1hi_sn null-z top decile |
# | `PLIN2prog_high_Fibroblast` | fibroblast nucleus in the PLIN2fib_sn null-z top decile |
# | nuclei in both deciles | assigned to the programme with the higher within-fibroblast percentile rank of its null z (ties: HAS1prog) |
# | every other nucleus | `clusterName` unchanged |
#
# Columns written to the project object: `cta_celltypes_including_HAS1_and_PLIN2_Fibs` (+ `_color`, `uns[..._colors]` in category order),
# `HAS1prog_score_nullz`, `PLIN2prog_score_nullz` (NaN outside fibroblasts), `HAS1prog_top_decile`, `PLIN2prog_top_decile` (bool).
# A safety copy of the object is written before the save. New colours: light/deep shades of the fibroblast family chosen by CIEDE2000 distance
# (>= 15 to every palette colour, >= 25 between the two new colours).
#
# ::: {.callout-important title="Key framing (geosketch pilot)"}
# Discrete **HAS1-high / PLIN2+ fibroblasts** (Habermann et al. 2020) are **not resolvable** in these single-nucleus data: HAS1 is detected in 0.05 % of
# fibroblast nuclei, PLIN2 is partly ambient, no nucleus passes all three evidence lines (0 consensus nuclei) and the reference HAS1-high population comes from
# one donor. The annotation `cta_celltypes_including_HAS1_and_PLIN2_Fibs` carries the top-decile reference-**programme** states `HAS1prog_high_Fibroblast` and
# `PLIN2prog_high_Fibroblast` (analyst decision 2026-11-25), not the published cell types.
# :::

# %% [markdown]
# ::: {.callout-tip title="Best practice"}
# - Keep the original annotation untouched and add refined labels as a new column; name score-defined groups by the programme that defines them.
# - New category colours must be perceptually distinct (CIEDE2000) from all colours already in the palette.
#
# Further reading: [Annotation](https://www.sc-best-practices.org/cellular_structure/annotation.html){target="_blank"}
# :::
# %%
USE_GEOSKETCH = True
design, samples = setup_chapter("05_annotation_columns.ipynb")
import time, json, shutil, hashlib, itertools, warnings
import anndata as ad, matplotlib.pyplot as plt
from matplotlib.lines import Line2D
warnings.filterwarnings("ignore")
T0 = time.time()
use_gs = geosketch_mode(design, USE_GEOSKETCH)
MOD = WORK / "06_has1_plin2_fibroblasts"; BASE = MOD / ("geosketch" if use_gs else "full"); OUT = BASE / "identification"
BACKUP = MOD / "backup" / f"SNIPF632_{'geosketch' if use_gs else 'full'}.pre06.h5ad"
NB = "06_has1_plin2_fibroblasts/05_annotation_columns.ipynb"; SECTION = "06hp_05_annotation_columns"
COL = "cta_celltypes_including_HAS1_and_PLIN2_Fibs"
FIB = ["Fibroblast_Alveolar", "Fibroblast_Adventitial", "Fibroblast_Airway", "Fibroblast_Fibrotic"]
NEW = {"HAS1": dict(sig="HAS1hi_sn", flag="HAS1_topdecile", level="HAS1prog_high_Fibroblast", anchor="Fibroblast_Fibrotic", hue_win=10),
       "PLIN2": dict(sig="PLIN2fib_sn", flag="PLIN2_topdecile", level="PLIN2prog_high_Fibroblast", anchor="Fibroblast_Adventitial", hue_win=20)}
DE_PALETTE, DE_PAIR, L_RANGE, C_MIN, GRID_STEP = 15, 25, (30, 78), 25, 5
OBJ = object_paths(design, ROOT)[1 if use_gs else 0]
def md5sum(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 24), b""): h.update(chunk)
    return h.hexdigest()
print(f"object: {OBJ}  | backup: {BACKUP}")

# %% [markdown]
# ## Safety copy of the project object
# The object is copied to `workdir/06_has1_plin2_fibroblasts/backup/` (with md5) before anything is written. On a re-run the existing copy is kept if its md5 verifies
# (the copy always holds the state *before* this module wrote its columns).

# %%
md5_obj = md5sum(OBJ); md5_rec = Path(str(OBJ) + ".md5").read_text().split()[0]
assert md5_obj == md5_rec, "project object md5 does not match its .md5 file"
BACKUP.parent.mkdir(parents=True, exist_ok=True)
if BACKUP.exists() and Path(str(BACKUP) + ".md5").exists() and md5sum(BACKUP) == Path(str(BACKUP) + ".md5").read_text().split()[0]:
    print(f"backup exists and verifies: {BACKUP.name} md5 {Path(str(BACKUP) + '.md5').read_text().split()[0]} (kept)")
else:
    tmp = BACKUP.with_suffix(".h5ad.tmp"); shutil.copy2(OBJ, tmp)
    m = md5sum(tmp); assert m == md5_obj, "backup copy md5 differs from source"
    os.replace(tmp, BACKUP); Path(str(BACKUP) + ".md5").write_text(f"{m}  {BACKUP.name}\n")
    print(f"backup written: {BACKUP} md5 {m}")
print(f"project object before this chapter: md5 {md5_obj}")

# %% [markdown]
# ## Programme-state labels
# Inputs: chapter-04 candidate-call table (`HAS1_PLIN2_candidate_calls.csv.gz`, one row per fibroblast nucleus, keyed by `cell_id` = `obs_names`).

# %%
A = ad.read_h5ad(OBJ)
for c in [COL, f"{COL}_color", "HAS1prog_score_nullz", "PLIN2prog_score_nullz", "HAS1prog_top_decile", "PLIN2prog_top_decile"]:
    if c in A.obs: del A.obs[c]                                   # idempotent re-run
A.uns.pop(f"{COL}_colors", None)
CAND = pd.read_csv(OUT / "HAS1_PLIN2_candidate_calls.csv.gz", index_col="cell_id")
is_fib = A.obs.clusterName.isin(FIB).values
fib_ids = A.obs_names[is_fib]
assert CAND.index.is_unique and set(CAND.index) == set(fib_ids), "candidate table cell_ids != fibroblast obs_names"
assert (CAND.clusterName.reindex(fib_ids).values == A.obs.clusterName[is_fib].astype(str).values).all()
C = CAND.reindex(fib_ids)
for k, v in NEW.items():
    assert int(C[v["flag"]].sum()) == 645, f"{k}: {int(C[v['flag']].sum())} top-decile nuclei, expected 645"
    z_ = C[f"{v['sig']}_nullz"]; thr = z_.quantile(0.9); agree = (C[v["flag"]] == (z_ >= thr)).mean()
    print(f"{k}: top decile 645 / {len(C):,} fibroblast nuclei (null-z threshold {thr:.3f}); flag == (rounded nullz >= q90): {agree:.4f}")
pr = {k: C[f"{v['sig']}_nullz"].rank(pct=True) for k, v in NEW.items()}
both = C.HAS1_topdecile & C.PLIN2_topdecile
lab = pd.Series(np.nan, index=C.index, dtype=object)
lab[C.HAS1_topdecile & ~both] = NEW["HAS1"]["level"]; lab[C.PLIN2_topdecile & ~both] = NEW["PLIN2"]["level"]
to_h = both & (pr["HAS1"] >= pr["PLIN2"]); to_p = both & (pr["HAS1"] < pr["PLIN2"])
lab[to_h] = NEW["HAS1"]["level"]; lab[to_p] = NEW["PLIN2"]["level"]
ties = int((both & (pr["HAS1"] == pr["PLIN2"])).sum())
TIE = dict(n_both=int(both.sum()), to_HAS1prog=int(to_h.sum()), to_PLIN2prog=int(to_p.sum()), exact_ties_to_HAS1prog=ties,
           rule="nuclei in both top deciles -> programme with the higher within-fibroblast percentile rank of its null z (rank(pct=True) over all fibroblast nuclei); exact ties -> HAS1prog")
print(TIE)
cats0 = list(A.obs.clusterName.cat.categories)
pos = max(cats0.index(f) for f in FIB) + 1
CATS = cats0[:pos] + [NEW["HAS1"]["level"], NEW["PLIN2"]["level"]] + cats0[pos:]
v = A.obs.clusterName.astype(str).copy()
v.loc[lab.dropna().index] = lab.dropna().values
A.obs[COL] = pd.Categorical(v.values, categories=CATS)
A.obs["HAS1prog_score_nullz"] = C.HAS1hi_sn_nullz.reindex(A.obs_names).astype(float).values
A.obs["PLIN2prog_score_nullz"] = C.PLIN2fib_sn_nullz.reindex(A.obs_names).astype(float).values
A.obs["HAS1prog_top_decile"] = C.HAS1_topdecile.reindex(A.obs_names).fillna(False).astype(bool).values
A.obs["PLIN2prog_top_decile"] = C.PLIN2_topdecile.reindex(A.obs_names).fillna(False).astype(bool).values
assert A.obs.loc[~is_fib, ["HAS1prog_score_nullz", "PLIN2prog_score_nullz"]].isna().all().all() and A.obs.loc[is_fib, "HAS1prog_score_nullz"].notna().all()
CNT = A.obs[COL].value_counts().reindex(CATS)
print(CNT[[c for c in CATS if c in FIB or c.endswith("prog_high_Fibroblast")]].to_string())

# %% [markdown]
# ## Colours for the two new levels (CIEDE2000)
# Candidate colours: sRGB grid (step 5 per channel). CIEDE2000 (Sharma et al. 2005; implementation checked against the published test pairs) to every `clusterColor`.
# Rule: HAS1prog = shade of `Fibroblast_Fibrotic` (CIELAB hue within 10°), PLIN2prog = shade of `Fibroblast_Adventitial` (hue within 20°); both with L* 30-78 (visible on
# white), C* >= 25, ΔE00 >= 15 to every palette colour; HAS1prog maximises the minimum ΔE00, PLIN2prog maximises it subject to ΔE00 >= 25 to HAS1prog.
# Fallback (not needed if the rule finds a pair): Crick palette colours passing the same distances.

# %%
def hex2rgb(h): h = h.lstrip("#"); return np.array([int(h[i:i + 2], 16) / 255 for i in (0, 2, 4)])
def to_hex(r): return "#" + "".join(f"{int(round(x * 255)):02X}" for x in r)
def rgb2lab(rgb):
    rgb = np.atleast_2d(rgb); c = np.where(rgb > 0.04045, ((rgb + 0.055) / 1.055) ** 2.4, rgb / 12.92)
    M = np.array([[0.4124564, 0.3575761, 0.1804375], [0.2126729, 0.7151522, 0.0721750], [0.0193339, 0.1191920, 0.9503041]])
    xyz = c @ M.T / np.array([0.95047, 1.0, 1.08883]); f = np.where(xyz > 216 / 24389, np.cbrt(xyz), (24389 / 27 * xyz + 16) / 116)
    return np.stack([116 * f[:, 1] - 16, 500 * (f[:, 0] - f[:, 1]), 200 * (f[:, 1] - f[:, 2])], 1)
def de2000(l1, l2):
    l1, l2 = np.broadcast_arrays(np.atleast_2d(l1), np.atleast_2d(l2)); L1, a1, b1 = l1.T; L2, a2, b2 = l2.T
    Cb = (np.hypot(a1, b1) + np.hypot(a2, b2)) / 2; G = 0.5 * (1 - np.sqrt(Cb ** 7 / (Cb ** 7 + 25 ** 7)))
    a1p, a2p = (1 + G) * a1, (1 + G) * a2; C1p, C2p = np.hypot(a1p, b1), np.hypot(a2p, b2)
    h1 = np.degrees(np.arctan2(b1, a1p)) % 360; h2 = np.degrees(np.arctan2(b2, a2p)) % 360
    dL, dC, dh = L2 - L1, C2p - C1p, h2 - h1
    dh = np.where(C1p * C2p == 0, 0, np.where(dh > 180, dh - 360, np.where(dh < -180, dh + 360, dh)))
    dH = 2 * np.sqrt(C1p * C2p) * np.sin(np.radians(dh / 2)); Lb = (L1 + L2) / 2; Cbp = (C1p + C2p) / 2; hs = h1 + h2
    hb = np.where(C1p * C2p == 0, hs, np.where(np.abs(h1 - h2) <= 180, hs / 2, np.where(hs < 360, (hs + 360) / 2, (hs - 360) / 2)))
    T = 1 - 0.17 * np.cos(np.radians(hb - 30)) + 0.24 * np.cos(np.radians(2 * hb)) + 0.32 * np.cos(np.radians(3 * hb + 6)) - 0.20 * np.cos(np.radians(4 * hb - 63))
    RC = 2 * np.sqrt(Cbp ** 7 / (Cbp ** 7 + 25 ** 7)); RT = -np.sin(np.radians(2 * 30 * np.exp(-((hb - 275) / 25) ** 2))) * RC
    SL = 1 + 0.015 * (Lb - 50) ** 2 / np.sqrt(20 + (Lb - 50) ** 2); SC = 1 + 0.045 * Cbp; SH = 1 + 0.015 * Cbp * T
    return np.sqrt((dL / SL) ** 2 + (dC / SC) ** 2 + (dH / SH) ** 2 + RT * (dC / SC) * (dH / SH))
for a_, b_, d_ in [((50, 2.6772, -79.7751), (50, 0, -82.7485), 2.0425), ((50, 2.5, 0), (73, 25, -18), 27.1492), ((90.9257, -0.5406, -0.9208), (88.6381, -0.8985, -0.7239), 1.5381)]:
    assert abs(de2000(np.array(a_), np.array(b_))[0] - d_) < 1e-4            # Sharma et al. 2005 test data
PAL = A.obs.groupby("clusterName", observed=True).clusterColor.first().reindex(cats0).str.upper().to_dict()
PLAB = rgb2lab(np.array([hex2rgb(h) for h in PAL.values()]))
g = np.arange(0, 256, GRID_STEP); GR = np.array(list(itertools.product(g, g, g))) / 255; GL = rgb2lab(GR)
DM = np.stack([de2000(GL, p[None]) for p in PLAB], 1); MIND = DM.min(1)
HUE = np.degrees(np.arctan2(GL[:, 2], GL[:, 1])) % 360; CHR = np.hypot(GL[:, 1], GL[:, 2])
def dhue(hexcol):
    l = rgb2lab(hex2rgb(hexcol))[0]; h = np.degrees(np.arctan2(l[2], l[1])) % 360; return np.abs((HUE - h + 180) % 360 - 180)
ok = (CHR >= C_MIN) & (GL[:, 0] >= L_RANGE[0]) & (GL[:, 0] <= L_RANGE[1]) & (MIND >= DE_PALETTE)
iH_ = np.where(ok & (dhue(PAL[NEW["HAS1"]["anchor"]]) <= NEW["HAS1"]["hue_win"]))[0]
NEWCOL, METHOD = {}, "family shades (CIEDE2000 grid search)"
if len(iH_):
    iH = iH_[np.argmax(MIND[iH_])]
    iP_ = np.where(ok & (dhue(PAL[NEW["PLIN2"]["anchor"]]) <= NEW["PLIN2"]["hue_win"]))[0]
    iP_ = iP_[de2000(GL[iP_], GL[iH][None]) >= DE_PAIR]
    if len(iP_):
        iP = iP_[np.argmax(MIND[iP_])]; NEWCOL = {NEW["HAS1"]["level"]: to_hex(GR[iH]), NEW["PLIN2"]["level"]: to_hex(GR[iP])}
if not NEWCOL:                                                    # fallback: Crick palette first
    METHOD = "fallback: Crick palette"
    cand = [h for h in list(CRICK.values()) + GROUP_BASE + group_palette(18) if isinstance(h, str) and h.startswith("#")]
    cand = [h.upper() for h in dict.fromkeys(cand) if de2000(rgb2lab(hex2rgb(h)), PLAB).min() >= DE_PALETTE]
    pair = next((a_, b_) for a_, b_ in itertools.combinations(cand, 2) if de2000(rgb2lab(hex2rgb(a_)), rgb2lab(hex2rgb(b_)))[0] >= DE_PAIR)
    NEWCOL = {NEW["HAS1"]["level"]: pair[0], NEW["PLIN2"]["level"]: pair[1]}
ALLPAL = {**PAL, **NEWCOL}
rows = []
for lv, hx in NEWCOL.items():
    ln = rgb2lab(hex2rgb(hx))[0]
    for other, ho in ALLPAL.items():
        if other == lv: continue
        rows.append(dict(new_level=lv, new_color=hx, other_level=other, other_color=ho, deltaE00=round(float(de2000(ln, rgb2lab(hex2rgb(ho))[0])[0]), 2)))
DE = pd.DataFrame(rows).sort_values(["new_level", "deltaE00"]).reset_index(drop=True)
DE.to_csv(report_tab_path("HAS1_PLIN2_programme_colors_deltaE00"), index=False)
pairDE = float(DE[(DE.new_level == NEW["HAS1"]["level"]) & (DE.other_level == NEW["PLIN2"]["level"])].deltaE00.iloc[0])
minDE = float(DE[~DE.other_level.isin(NEWCOL)].deltaE00.min())
assert minDE >= DE_PALETTE and pairDE >= DE_PAIR, (minDE, pairDE)
for lv, hx in NEWCOL.items():
    l = rgb2lab(hex2rgb(hx))[0]; print(f"{lv}: {hx}  L*={l[0]:.1f} C*={np.hypot(l[1], l[2]):.1f}  nearest: {DE[DE.new_level == lv].head(3)[['other_level', 'deltaE00']].values.tolist()}")
print(f"method: {METHOD}; min ΔE00 new vs palette = {minDE:.2f}; ΔE00 between the two new colours = {pairDE:.2f}")
table_show(DE[DE.deltaE00 < 30], "HAS1_PLIN2_programme_colors_deltaE00", f"CIEDE2000 distances of the two new colours to the palette colours (shown: ΔE00 < 30; full table in the download). Minimum against the palette {minDE:.2f}, between the two new colours {pairDE:.2f}.", init=True)

# %% [markdown]
# ## Write the columns and save the project object
# Save with the house helper `save_latest` (atomic overwrite, `<file>.md5`, manifest row), after `check_conventions()`.

# %%
add_cta_colors(A, COL, palette=ALLPAL)
assert list(A.uns[f"{COL}_colors"]) == [ALLPAL[c] for c in CATS]
A.uns["HAS1_PLIN2_programme_labels"] = json.dumps(dict(decision="analyst 2026-11-25, option B as labels: top-decile (within fibroblasts) reference-programme states, named as programme states",
    source=str((OUT / "HAS1_PLIN2_candidate_calls.csv.gz").relative_to(ROOT)), fibroblast_types=FIB, scores={k: f"{v['sig']}_nullz" for k, v in NEW.items()},
    top_decile_n=645, n_fibroblast=int(is_fib.sum()), overlap=TIE, colors=NEWCOL, color_method=METHOD, min_deltaE00_palette=round(minDE, 2), deltaE00_pair=round(pairDE, 2),
    notebook=NB, date=datetime.datetime.now().isoformat(timespec="seconds")))
sr = json.loads(A.uns["sections_run"]) if isinstance(A.uns.get("sections_run"), str) else list(A.uns.get("sections_run", []))
if SECTION not in sr: sr.append(SECTION)
A.uns["sections_run"] = json.dumps(sr)
check_conventions(A)
OBJ_SAVED, MD5_NEW = save_latest(A, design, ROOT, "geosketch" if use_gs else "full", NB)
del A

# %%
B = ad.read_h5ad(OBJ_SAVED, backed="r")
assert md5sum(OBJ_SAVED) == MD5_NEW == Path(str(OBJ_SAVED) + ".md5").read_text().split()[0]
man = pd.read_csv(OBJ_SAVED.parent / "h5ad_md5_manifest.tsv", sep="\t"); assert man.iloc[-1].md5 == MD5_NEW and man.iloc[-1].notebook == NB
ob = B.obs
assert list(ob[COL].cat.categories) == CATS and list(B.uns[f"{COL}_colors"]) == [ALLPAL[c] for c in CATS]
assert (ob.groupby(COL, observed=True)[f"{COL}_color"].nunique() == 1).all()
assert (ob[COL].astype(str).map(ALLPAL) == ob[f"{COL}_color"]).all()
assert (ob.loc[~ob.clusterName.isin(FIB), COL].astype(str) == ob.loc[~ob.clusterName.isin(FIB), "clusterName"].astype(str)).all()
assert ob.HAS1prog_top_decile.sum() == 645 and ob.PLIN2prog_top_decile.sum() == 645
assert ob.HAS1prog_score_nullz.notna().sum() == is_fib.sum() and ob.PLIN2prog_score_nullz.notna().sum() == is_fib.sum()
print(f"re-opened {OBJ_SAVED.name}: md5 {MD5_NEW}; last_written_by {B.uns['last_written_by']}; sections_run tail {json.loads(B.uns['sections_run'])[-2:]}")
XT = pd.crosstab(ob[COL], ob.sample_group, margins=True, margins_name="total").reindex(CATS + ["total"])
XT.index.name = COL; XT.to_csv(report_tab_path("HAS1_PLIN2_annotation_counts_by_sample_group"))
print(XT.loc[FIB + [NEW["HAS1"]["level"], NEW["PLIN2"]["level"], "total"]].to_string())
table_show(XT.reset_index(), "HAS1_PLIN2_annotation_counts_by_sample_group", f"Nuclei per level of `{COL}` and sample group ({object_note(B, use_gs)}).")
pd.DataFrame([dict(level=lv, color=hx, family_anchor=NEW[k]["anchor"], anchor_color=PAL[NEW[k]["anchor"]], rule=f"top decile of {NEW[k]['sig']} null z within fibroblasts",
                   min_deltaE00_palette=round(float(DE[(DE.new_level == lv) & ~DE.other_level.isin(NEWCOL)].deltaE00.min()), 2), deltaE00_pair=round(pairDE, 2), method=METHOD,
                   column=COL, notebook=NB) for k, (lv, hx) in zip(NEW, NEWCOL.items())]).to_csv(REPO / "design" / "HAS1_PLIN2_programme_colors.csv", index=False)
print(f"design colour sheet: {REPO / 'design' / 'HAS1_PLIN2_programme_colors.csv'}")

# %% [markdown]
# ## UMAP: all nuclei and fibroblast zoom

# %%
xy = np.asarray(B.obsm["X_umap"])[:, :2]; labs = ob[COL].astype(str).values; colv = ob[f"{COL}_color"].values
isnew = np.isin(labs, list(NEWCOL)); order = np.r_[np.where(~isnew)[0][np.random.default_rng(0).permutation((~isnew).sum())], np.where(isnew)[0]]
fig, axs = plt.subplots(1, 2, figsize=(17, 7.2), gridspec_kw=dict(width_ratios=[1.25, 1]))
axs[0].scatter(xy[order, 0], xy[order, 1], c=colv[order], s=np.where(isnew[order], 2.5, 0.8), linewidths=0, rasterized=True)
axs[0].legend(handles=[Line2D([0], [0], marker="o", ls="", color=ALLPAL[c], label=f"{c} ({CNT[c]:,})", markersize=5) for c in CATS],
              loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False, fontsize=6.5, ncol=2)
axs[0].set_title(f"{COL}\n{object_note(B, use_gs)}; UMAP = obsm['X_umap']", loc="left", fontsize=11)
F = ad.read_h5ad(OUT / "fib_compartment_subset.h5ad", backed="r")
fxy_all = np.asarray(F.obsm["X_umap_fibsub"])[:, :2]; keep = ~np.isnan(fxy_all).any(1)     # sub-UMAP is defined for the fibroblast nuclei only
assert keep.sum() == is_fib.sum() and (F.obs.compartment[keep] == "fibroblast").all()
fxy = fxy_all[keep]; fl = ob[COL].reindex(F.obs_names[keep]).astype(str).values
fcol = np.array([ALLPAL.get(l, NS_GREY) if l in FIB or l in NEWCOL else NS_GREY for l in fl])
fo = np.argsort(np.select([np.isin(fl, list(NEWCOL)), np.isin(fl, FIB)], [2, 1], 0), kind="stable")
axs[1].scatter(fxy[fo, 0], fxy[fo, 1], c=fcol[fo], s=np.where(np.isin(fl[fo], list(NEWCOL)), 6, 3), linewidths=0, rasterized=True)
zl = FIB + list(NEWCOL)
axs[1].legend(handles=[Line2D([0], [0], marker="o", ls="", color=ALLPAL[c], label=f"{c} ({CNT[c]:,})", markersize=6) for c in zl],
              loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False, fontsize=8)
axs[1].set_title(f"Fibroblast zoom (chapter-03 sub-UMAP X_umap_fibsub)\n{int(keep.sum()):,} fibroblast nuclei", loc="left", fontsize=11)
for a_ in axs: a_.set_xticks([]); a_.set_yticks([]); a_.grid(False); a_.set_xlabel("UMAP 1"); a_.set_ylabel("UMAP 2")
fig.tight_layout()
fig_show(fig, "umap_cta_celltypes_including_HAS1_and_PLIN2_Fibs",
         f"Left: all nuclei coloured by `{COL}` ({object_note(B, use_gs)}); programme-state nuclei drawn on top. Right: fibroblast compartment sub-UMAP with the same colours "
         f"(sub-UMAP defined for the fibroblast nuclei only). HAS1prog_high / PLIN2prog_high = top decile within fibroblasts of the HAS1hi_sn / PLIN2fib_sn reference-programme null-z scores "
         f"({TIE['n_both']} nuclei in both deciles assigned by the higher within-fibroblast percentile rank). Programme states, not cell types.", dpi=300)
print(f"chapter run time {(time.time() - T0) / 60:.1f} min")
