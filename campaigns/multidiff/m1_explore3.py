import numpy as np, awkward as ak
a = ak.from_parquet('pf_all.parquet')
pid = abs(a.pf_pdgId)
ch = ((pid == 211) | (pid == 11) | (pid == 13)) & (abs(a.pf_eta) < 2.4)
f = lambda k: ak.to_numpy(ak.flatten(a['pf_' + k][ch]))
dz, pt, q, pw = f('dz'), f('pt'), f('pvAssocQuality'), f('puppiWeight'); n = len(a)
d = dz == -1.0
print('dz==-1: n/evt', d.sum() / n, 'pt q', np.quantile(pt[d], [0, .1, .5, .9, 1]), 'others pt q', np.quantile(pt[~d], [0, .01, .1, .5]))
print('  quality', np.unique(q[d], return_counts=True), 'puppi', np.unique(np.round(pw[d], 2), return_counts=True))
print('puppi values overall', np.unique(np.round(pw, 1), return_counts=True))
for lab, s in (('pt>0.4, dz!=-1', (pt > 0.4) & ~d),):
    for lo, hi in ((0, .02), (.02, .05), (.05, .1), (.1, .2), (.2, .3), (.3, .5), (.5, 1), (1, 3), (3, 30)):
        t = s & (abs(dz) >= lo) & (abs(dz) < hi)
        print(f'  |dz| {lo}-{hi}: n/evt {t.sum()/n:6.2f}  frac puppi>0.5 {np.mean(pw[t]>0.5):.3f}  frac q>=5 {np.mean(q[t]>=5):.3f} q==7 {np.mean(q[t]==7):.3f}')
t = (pt > 0.4) & d; print('dz=-1 pt>0.4 n/evt', t.sum() / n, 'puppi>0.5', np.mean(pw[t] > 0.5))
