import numpy as np
from fitlib import *
from m3v_lib import sb_method, IV, yield_method
d = np.load('red_cache.npz'); m = d['m']; pt = d['pt']; nd = d['PV_ndof']; X = ntrk(nd)
rng = np.random.default_rng(21)
print('M2 permutation null (PV_ndof permuted among events of the slice):')
for lo, hi in ((8, 9), (20, 50)):
    s = np.where((pt >= lo) & (pt < hi))[0]; mm = m[s]; fr = shape_fit(hist(mm))
    for t in range(3):
        nn = rng.permutation(nd[s]); q = np.quantile(nn, np.linspace(0, 1, 13)); q[-1] += 1; b = np.clip(np.searchsorted(q, nn, side='right')-1, 0, 11); P = []
        for i in range(12):
            f = fit(hist(mm[b == i]), fr['sh'], s0=fr['s'], k0=fr['k']); R = ratios(f); P.append([ntrk(nn[b == i]).mean(), *R['R21'], *R['R31']])
        P = np.array(P); r2 = linfit(P[:, 0], P[:, 1], P[:, 2]); r3 = linfit(P[:, 0], P[:, 3], P[:, 4])
        print(f'  pT {lo}-{hi} perm {t}: b21 {1e3*r2[2]:+.2f}+-{1e3*r2[3]:.2f} chi2 {r2[4]:.0f} | b31 {1e3*r3[2]:+.2f}+-{1e3*r3[3]:.2f} chi2 {r3[4]:.0f}', flush=True)
print('M3 in topology classes (SB-matrix, fractions fitted inside the class):')
for k, bnd in (('S_incl', .532), ('S_ups', .537), ('S_rec', .55)):
    for lo, hi in ((8, 50), (11, 15), (20, 50)):
        s = (pt >= lo) & (pt < hi) & (d[k] < bnd) & (d[k] >= 0); fr = shape_fit(hist(m[s])); r = sb_method(m[s], X[s], fr, IV['nom']); r2 = sb_method(m[s], X[s], fr, IV['narrow'])
        print(f'  jet-like {k}<{bnd} pT {lo}-{hi}: means {r[0][:3].round(2)} d12 {r[1]:.2f}+-{r[2]:.2f} d13 {r[3]:.2f}+-{r[4]:.2f} (narrow intervals: {r2[1]:.2f}, {r2[3]:.2f}); mean pT 1S/3S windows {pt[s&(abs(m-9.45)<.1)].mean():.2f}/{pt[s&(abs(m-10.34)<.1)].mean():.2f}', flush=True)
s = (d['S_ups'] > .853); fr = shape_fit(hist(m[s])); r = sb_method(m[s], X[s], fr, IV['nom']); print(f'  isotropic S_ups>0.853 pT 8-50: d12 {r[1]:.2f}+-{r[2]:.2f} d13 {r[3]:.2f}+-{r[4]:.2f}')
print('M5: mean pT per state in first/last of 12 activity bins (8<pT<50):')
q = np.quantile(nd, np.linspace(0, 1, 13)); q[-1] += 1
for i in (0, 5, 11):
    s = (nd >= q[i]) & (nd < q[i+1]); fr = shape_fit(hist(m[s])); r = sb_method(m[s], pt[s], fr, IV['nom']); r2 = sb_method(m[s], pt[s], fr, IV['narrow'])
    print(f'  bin {i} <N>={X[s].mean():.1f}: mean pT {r[0][:3].round(2)}  2S-1S {-r[1]:.2f}+-{r[2]:.2f}  3S-1S {-r[3]:.2f}+-{r[4]:.2f}  (narrow: {-r2[1]:.2f}, {-r2[3]:.2f})', flush=True)
