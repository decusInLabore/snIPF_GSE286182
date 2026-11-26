#!/usr/bin/env python
"""Genome-wide expression-matched control genes for the Bahler orphan genes (module sc-unknown-bahler-lab-gene-scan).
Inputs : data/anndata/<SKETCH>.h5ad (layers counts, lognorm); workdir/07_bahler_gene_scan/<OUTSUB>/gene_map.tsv
Outputs: <OUTSUB>/matched_controls.tsv, matched_controls_bins.json, matched_controls_bin_assignment.tsv, genome_gene_stats.tsv
Params (env): SKETCH (default SNIPF632_geosketch), OUTSUB (geosketch), NBINS (20), NCTRL (100), MIN_NUCLEI (20), SEED (632)
"""
import os, json, time, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
P='/nemo/stp/babs/working/boeings/projects/yunemvam/brintha.selvarajah/632_snRNAseq_IPF_GSE286182'
SKETCH=os.environ.get('SKETCH','SNIPF632_geosketch'); OUTSUB=os.environ.get('OUTSUB','geosketch')
NB=int(os.environ.get('NBINS',20)); NCTRL=int(os.environ.get('NCTRL',100)); MINN=int(os.environ.get('MIN_NUCLEI',20)); SEED=int(os.environ.get('SEED',632))
OUT=f'{P}/workdir/07_bahler_gene_scan/{OUTSUB}'; os.makedirs(OUT,exist_ok=True)
t0=time.time()
a=ad.read_h5ad(f'{P}/data/anndata/{SKETCH}.h5ad'); N=a.n_obs
C=a.layers['counts']; C=C.tocsr() if sp.issparse(C) else sp.csr_matrix(C)
L=a.layers['lognorm']; L=L.tocsr() if sp.issparse(L) else sp.csr_matrix(L)
det=np.asarray((C>0).sum(0)).ravel(); tot=np.asarray(C.sum(0)).ravel(); ml=np.asarray(L.mean(0)).ravel()
gs=pd.DataFrame({'gene':a.var_names,'n_detected':det,'det_rate':det/N,'total_counts':tot,'mean_lognorm':ml,'mt':a.var.mt.values,'ribo':a.var.ribo.values}).set_index('gene')
gm=pd.read_csv(f'{OUT}/gene_map.tsv',sep='\t',dtype=str,keep_default_na=False)
orph=sorted(gm.loc[gm.dataset_symbol!='','dataset_symbol'].unique())
assert all(g in gs.index for g in orph)
gs['orphan']=gs.index.isin(orph)
pool=gs[(gs.n_detected>=MINN)&~gs.orphan&~gs.mt&~gs.ribo].copy()
qe=np.unique(np.quantile(pool.mean_lognorm,np.linspace(0,1,NB+1))); qd=np.unique(np.quantile(pool.det_rate,np.linspace(0,1,NB+1)))
binof=lambda x,e:int(np.clip(np.searchsorted(e,x,side='right')-1,0,len(e)-2))
pool['be']=[binof(x,qe) for x in pool.mean_lognorm]; pool['bd']=[binof(x,qd) for x in pool.det_rate]
grid={}
for g,i,j in zip(pool.index,pool.be,pool.bd): grid.setdefault((i,j),[]).append(g)
gs['in_pool']=gs.index.isin(pool.index)
gs['bin']=[f'E{binof(e,qe):02d}_D{binof(d,qd):02d}' for e,d in zip(gs.mean_lognorm,gs.det_rate)]
rng=np.random.default_rng(SEED); recs=[]; info=[]
for g in orph:
    s=gs.loc[g]; i,j=binof(s.mean_lognorm,qe),binof(s.det_rate,qd); r=0
    while True:
        cand=sorted(x for (bi,bj),l in grid.items() if max(abs(bi-i),abs(bj-j))<=r for x in l)
        if len(cand)>=NCTRL: break
        r+=1
    for c in rng.choice(cand,NCTRL,replace=False): recs.append((g,c,f'E{i:02d}_D{j:02d}'))
    info.append(dict(orphan_gene=g,bin=f'E{i:02d}_D{j:02d}',own_bin_n=len(grid.get((i,j),[])),widen_radius=r,n_candidates=len(cand),below_pool_min_nuclei=bool(s.n_detected<MINN)))
pd.DataFrame(recs,columns=['orphan_gene','control_gene','bin']).to_csv(f'{OUT}/matched_controls.tsv',sep='\t',index=False)
pd.DataFrame(info).to_csv(f'{OUT}/matched_controls_bin_assignment.tsv',sep='\t',index=False)
gs.reset_index().to_csv(f'{OUT}/genome_gene_stats.tsv',sep='\t',index=False)
json.dump(dict(input=f'data/anndata/{SKETCH}.h5ad',n_nuclei=int(N),n_genes=int(a.n_vars),n_bins_expr=len(qe)-1,n_bins_det=len(qd)-1,binning='quantile bins over the control pool',
  expr_metric='mean of lognorm layer over all nuclei',det_metric='fraction of nuclei with counts>0 (counts layer)',expr_edges=qe.tolist(),det_edges=qd.tolist(),
  bin_label='E{expr_bin:02d}_D{det_bin:02d}, 0-based',pool_filter=f'n_detected>={MINN} nuclei; excluding all {len(orph)} orphan dataset genes, var.mt and var.ribo genes',
  pool_size=int(len(pool)),n_controls_per_orphan=NCTRL,seed=SEED,rng=f'numpy.random.default_rng({SEED}), orphans processed in sorted order, sampling without replacement',
  widening=f'if own bin <{NCTRL} genes, union of bins within Chebyshev radius r=1,2,... until >={NCTRL} candidates',
  out_of_range=f'orphans outside pool range (e.g. <{MINN} nuclei) clipped to the nearest edge bin',
  slurm_job_id=os.environ.get('SLURM_JOB_ID','none'),script='workdir/07_bahler_gene_scan/scripts/01_matched_controls.py',
  bin_counts={f'E{i:02d}_D{j:02d}':len(v) for (i,j),v in sorted(grid.items())}),open(f'{OUT}/matched_controls_bins.json','w'),indent=1)
print(f'pool={len(pool)} orphans={len(orph)} rows={len(recs)} widened={sum(x["widen_radius"]>0 for x in info)} below_min={sum(x["below_pool_min_nuclei"] for x in info)} t={time.time()-t0:.0f}s')
