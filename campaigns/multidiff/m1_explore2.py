import numpy as np, awkward as ak
a = ak.from_parquet('pf_all.parquet')
pid = abs(a.pf_pdgId)
ch = ((pid == 211) | (pid == 11) | (pid == 13)) & (a.pf_pt > 0.4) & (abs(a.pf_eta) < 2.4)
dz = ak.to_numpy(ak.flatten(a.pf_dz[ch])); n = len(a)
h, e = np.histogram(dz, np.linspace(-3, 3, 61)); print(np.round(h / n / 0.1, 1))
v, c = np.unique(dz[(abs(dz) > 1) & (abs(dz) < 2)], return_counts=True); o = np.argsort(-c)[:8]; print(v[o], c[o], len(v))
# per event: is it few events with a close vertex?
adz = abs(a.pf_dz[ch]); k = ak.to_numpy(ak.sum((adz > 1) & (adz < 2), axis=1)); print(np.quantile(k, [.1, .5, .9, .99]), k.mean())
print('by file chunk', [round(float(np.mean(k[i:i+3000])), 1) for i in range(0, n, 3000)])
print('npvs by chunk', [round(float(np.mean(a.PV_npvs[i:i+3000])), 1) for i in range(0, n, 3000)])
