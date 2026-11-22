"""Timing diagnostic for chapter 06 steps on the geosketch (no project object is modified)."""
import os, sys, time, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "lib"))
os.chdir(os.path.join(os.path.dirname(__file__), "..", "..", "01_main_analysis"))
from snipf632 import *
patch_scanpy_neighbors(); patch_umap_contiguous()
import scanpy as sc, anndata as ad, torch
d, s = load_ipf_design()
a, _ = load_input(d, ROOT, use_geosketch=True)
def T(msg, t0): print(f"{msg}: {time.time()-t0:.1f} s", flush=True)
hvg = a.var_names[a.var.highly_variable]
x = ad.AnnData(X=a[:, hvg].layers["lognorm"].copy(), obs=a.obs[["S_score", "G2M_score"]].copy())
t0 = time.time(); sc.pp.regress_out(x[:, :300].copy(), ["S_score", "G2M_score"], n_jobs=32); T("regress_out 300 genes", t0)
import harmonypy
t0 = time.time(); harmonypy.run_harmony(np.asarray(a.obsm["X_pca"]), a.obs, ["sampleName"], max_iter_harmony=20, random_state=0); T("harmony", t0)
import scvi
hv = a[:, hvg].copy(); hv.layers["ci"] = hv.layers["decontX_counts"].copy(); hv.layers["ci"].data = np.round(hv.layers["ci"].data)
for thr, workers in ((32, 0), (8, 0), (4, 0)):
    torch.set_num_threads(thr); scvi.settings.num_threads = thr
    scvi.model.SCVI.setup_anndata(hv, layer="ci", batch_key="sampleName", categorical_covariate_keys=["meta_Dataset"])
    m = scvi.model.SCVI(hv, n_latent=30, n_layers=2)
    t0 = time.time(); m.train(max_epochs=2, accelerator="cpu", batch_size=512); T(f"scVI 2 epochs torch_threads={thr}", t0)
print("OMP", os.environ.get("OMP_NUM_THREADS"), "torch", torch.__version__, torch.get_num_interop_threads())
