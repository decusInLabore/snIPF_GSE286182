#!/usr/bin/env python3
"""train_scvi.py - train scVI + scANVI for one cell-cycle variant in a CLEAN python process.

Why a separate process: the notebooks' rpy2 start-up cell pre-loads R's libR.so with RTLD_GLOBAL, which makes PyTorch /
scVI training ~15x slower (measured: 116 s vs 7.5 s for 2 epochs on 10k cells; tools/diagnostics/time_libr_effect.py).
Input : h5ad with the variable genes (layer counts_int, obs batch/covariates/labels) written by chapter 06.
Output: <out>/latent.npz (X_scVI, X_scANVI), <out>/scanvi_predictions.csv, <out>/history.csv, models in <out>/scvi, <out>/scanvi.
  python train_scvi.py <in.h5ad> <out_dir> <batch_key> <label_key> <max_epochs_scvi> <max_epochs_scanvi> [cont_cov1,cont_cov2]
"""
import sys, os, json, time
import numpy as np, pandas as pd, anndata as ad, torch, scvi
inp, out, batch, label, ep1, ep2 = sys.argv[1:7]; cont = [c for c in (sys.argv[7] if len(sys.argv) > 7 else "").split(",") if c]
os.makedirs(out, exist_ok=True)
n = int(os.environ.get("SLURM_CPUS_PER_TASK", "8")); torch.set_num_threads(n)
scvi.settings.seed = 0; scvi.settings.num_threads = n; scvi.settings.dl_num_workers = 0
hv = ad.read_h5ad(inp)
t0 = time.time()
scvi.model.SCVI.setup_anndata(hv, layer="counts_int", batch_key=batch, categorical_covariate_keys=(["meta_Dataset"] if hv.obs["meta_Dataset"].nunique() > 1 else None),   # project 632: one dataset -> no dataset covariate
                              
                              continuous_covariate_keys=(cont or None))
vae = scvi.model.SCVI(hv, n_latent=30, n_layers=2, gene_likelihood="nb")
vae.train(max_epochs=int(ep1), early_stopping=True, accelerator="cpu", batch_size=512)
t1 = time.time()
lvae = scvi.model.SCANVI.from_scvi_model(vae, unlabeled_category="Unknown", labels_key=label)
lvae.train(max_epochs=int(ep2), n_samples_per_label=100, accelerator="cpu", batch_size=512)
t2 = time.time()
np.savez(os.path.join(out, "latent.npz"), X_scVI=vae.get_latent_representation(), X_scANVI=lvae.get_latent_representation(),
         obs_names=np.asarray(hv.obs_names))
prob = lvae.predict(soft=True)
pd.DataFrame({"cell_id": hv.obs_names, "label": prob.idxmax(axis=1).values, "prob": prob.max(axis=1).values}).to_csv(
    os.path.join(out, "scanvi_predictions.csv"), index=False)
hist = []
for nm, m in (("scVI", vae), ("scANVI", lvae)):
    h = pd.DataFrame({k: m.history[k].iloc[:, 0] for k in ("elbo_train", "elbo_validation") if k in m.history})
    hist.append(h.assign(model=nm, epoch=np.arange(len(h))))
pd.concat(hist).to_csv(os.path.join(out, "history.csv"), index=False)
vae.save(os.path.join(out, "scvi"), overwrite=True); lvae.save(os.path.join(out, "scanvi"), overwrite=True)
json.dump({"scVI_s": round(t1 - t0, 1), "scANVI_s": round(t2 - t1, 1), "torch_threads": n, "scvi_version": scvi.__version__},
          open(os.path.join(out, "timing.json"), "w"))
print("TRAIN_OK", out, flush=True)
