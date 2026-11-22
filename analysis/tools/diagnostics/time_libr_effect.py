"""Diagnostic 3: does the rpy2 start-up (libR.so RTLD_GLOBAL pre-load + R init) slow down PyTorch/scVI?"""
import os, sys, time, ctypes, numpy as np
MODE = sys.argv[1]
if MODE in ("libR", "libR+init"):
    os.environ["R_HOME"] = "/usr/local/lib/R"
    ctypes.CDLL("/usr/local/lib/R/lib/libR.so", mode=ctypes.RTLD_GLOBAL)
    if MODE == "libR+init":
        import rpy2.rinterface; rpy2.rinterface.initr()
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "lib"))
os.chdir(os.path.join(os.path.dirname(__file__), "..", "..", "01_main_analysis"))
from snipf632 import *
import scanpy as sc, scvi, torch
d, s = load_ipf_design(); a, _ = load_input(d, ROOT, use_geosketch=True)
a = a[:10000].copy()
hvg = a.var_names[a.var.highly_variable]; hv = a[:, hvg].copy(); hv.layers["ci"] = hv.layers["decontX_counts"].copy(); hv.layers["ci"].data = np.round(hv.layers["ci"].data)
torch.set_num_threads(32)
scvi.model.SCVI.setup_anndata(hv, layer="ci", batch_key="sampleName")
m = scvi.model.SCVI(hv, n_latent=30, n_layers=2)
t0 = time.time(); m.train(max_epochs=2, accelerator="cpu", batch_size=512)
x = torch.randn(2000, 2000); t1 = time.time(); [x @ x for _ in range(10)]
print(f"MODE={MODE}: scVI 2 epochs (10k cells) {t1 - t0:.1f} s; 10 matmuls 2000x2000 {time.time() - t1:.2f} s; "
      f"torch threads {torch.get_num_threads()} OMP_THREAD_LIMIT={os.environ.get('OMP_THREAD_LIMIT')} OMP_NUM_THREADS={os.environ.get('OMP_NUM_THREADS')}", flush=True)
