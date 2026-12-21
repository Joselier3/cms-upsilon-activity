import numpy as np, sys, json, glob
r = np.load(sys.argv[1]); c = np.load('red_cache.npz')
kr = r['run'].astype(np.int64)*10**11+r['event'].astype(np.int64); kc = c['run'].astype(np.int64)*10**11+c['event'].astype(np.int64)
runs = np.unique(r['run'])
# cache events belonging to the same input files: identify via per-file json of cache -> simply compare on event keys
inr = np.isin(kc, kr); inc = np.isin(kr, kc)
print('raw selected', len(kr), ' found in cache', inc.sum(), f'({inc.mean():.5f})')
# cache events in the same (run) set but not in raw: restrict to lumi-independent check using runs fully... report count among cache events with keys in raw runs
o = np.argsort(kc); pos = np.clip(np.searchsorted(kc[o], kr), 0, len(kc)-1); idx = o[pos]; ok = kc[idx] == kr
for k in ['m', 'pt', 'y', 'PV_ndof', 'PV_npvs', 'S_ups_norem', 'nj', 'nj_away', 'sumst']:
    dlt = np.abs(r[k][ok].astype(float)-c[k][idx][ok].astype(float)); print(f'  {k:12s} max|diff| {dlt.max():.2e}  frac differing>1e-4: {(dlt>1e-4).mean():.2e}')
