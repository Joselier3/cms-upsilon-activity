import numpy as np, awkward as ak
a = ak.from_parquet('pf_all.parquet')
pid = abs(a.pf_pdgId)
ch = ((pid == 211) | (pid == 11) | (pid == 13)) & (a.pf_pt > 0.4) & (abs(a.pf_eta) < 2.4)
dz = ak.to_numpy(ak.flatten(a.pf_dz[ch])); q = ak.to_numpy(ak.flatten(a.pf_pvAssocQuality[ch])); eta = ak.to_numpy(ak.flatten(a.pf_eta[ch]))
n = len(a)
edges = [0, .02, .05, .1, .15, .2, .3, .5, 1, 2, 4, 8, 20]
h, _ = np.histogram(abs(dz), edges); w = np.diff(edges)
print('per-event density (tracks/cm, both sides) by |dz| bin:')
for i in range(len(w)): print(f'  {edges[i]:5.2f}-{edges[i+1]:5.2f}  n/evt {h[i]/n:7.2f}  dens {h[i]/n/w[i]/2:8.2f}')
for lab, s in (('|eta|<1', abs(eta) < 1), ('1.8<|eta|<2.4', abs(eta) > 1.8)):
    h, _ = np.histogram(abs(dz[s]), edges); print(lab, np.round(h / n / w / 2, 2))
for qq in (0, 1, 4, 5, 6, 7):
    h, _ = np.histogram(abs(dz[q == qq]), edges); print('q', qq, np.round(h / n, 2))
print('PV_ndof mean', np.mean(a.PV_ndof), 'npvs mean', np.mean(a.PV_npvs), 'dimu pass t8', np.sum(a.HLT_Dimuon8_Upsilon_Barrel))
print('dz dtype/precision', np.unique(np.round(dz[:2000], 4))[:20])
