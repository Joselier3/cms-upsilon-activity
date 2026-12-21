import numpy as np, sys
from fitlib import *
from m3v_lib import sb_method, IV
d = np.load('red_cache.npz'); m = d['m']; pt = d['pt']; nd = d['PV_ndof']; X = ntrk(nd); npv = d['PV_npvs']; mumin = np.minimum(d['mu1_pt'], d['mu2_pt']); run = d['run']
rng = np.random.default_rng(3)
def slope(sel, nb=12, xvar=None, lab='', nfix=None):
    mm = m[sel]; xx = (X if xvar is None else xvar)[sel]; nn = nd[sel]
    fr = shape_fit(hist(mm)); q = np.quantile(nn, np.linspace(0, 1, nb+1)) if nfix is None else nfix.copy(); q[-1] += 1
    b = np.clip(np.searchsorted(q, nn, side='right')-1, 0, nb-1); P = []
    for i in range(nb):
        f = fit(hist(mm[b == i]), fr['sh'], s0=fr['s'], k0=fr['k']); R = ratios(f); P.append([xx[b == i].mean(), *R['R21'], *R['R31']])
    P = np.array(P); a2, ea2, b2, e2, c2 = linfit(P[:, 0], P[:, 1], P[:, 2]); a3, ea3, b3, e3, c3 = linfit(P[:, 0], P[:, 3], P[:, 4])
    print(f'  {lab:46s} n={sel.sum():8d} a21 {a2:.3f} b21 {1e3*b2:.2f}+-{1e3*e2:.2f} b/a {1e3*b2/a2:.2f} chi2 {c2:.0f} | a31 {a3:.3f} b31 {1e3*b3:.2f}+-{1e3*e3:.2f} b/a {1e3*b3/a3:.2f} chi2 {c3:.0f}', flush=True)
    return P
print('M2 stability (cache):')
for lo, hi in ((8, 9), (9, 11), (20, 50)):
    s = (pt >= lo) & (pt < hi); med = np.median(npv[s]); h = rng.random(len(m)) < 0.5
    slope(s, lab=f'pT {lo}-{hi} nominal')
    slope(s & (npv <= med), lab=f'pT {lo}-{hi} low PU'); slope(s & (npv > med), lab=f'pT {lo}-{hi} high PU')
    slope(s & (run < 280919), lab=f'pT {lo}-{hi} Run G'); slope(s & (run >= 280919), lab=f'pT {lo}-{hi} Run H')
    slope(s & h, lab=f'pT {lo}-{hi} random half A'); slope(s & ~h, lab=f'pT {lo}-{hi} random half B')
    slope(s, xvar=rng.permutation(X), lab=f'pT {lo}-{hi} activity permuted (x only)')
    pm = rng.permutation(len(m)); 
    slope(s & (mumin > 4.5), lab=f'pT {lo}-{hi} both muons pT>4.5'); slope(s & (np.abs(d["y"]) < 0.6), lab=f'pT {lo}-{hi} |y|<0.6')
    slope(s, nb=6, lab=f'pT {lo}-{hi} 6 bins'); slope(s, nb=24, lab=f'pT {lo}-{hi} 24 bins')
    P = slope(s, lab=f'pT {lo}-{hi} repeat for N<50 fit')
    lowN = P[:, 0] < 50; a, _, b, e, c = linfit(P[lowN, 0], P[lowN, 1], P[lowN, 2]); a3, _, b3, e3, c3 = linfit(P[lowN, 0], P[lowN, 3], P[lowN, 4])
    print(f'      linear fit restricted to N<50: b21 {1e3*b:.2f}+-{1e3*e:.2f}, b31 {1e3*b3:.2f}+-{1e3*e3:.2f};  N>=50: b21 {1e3*linfit(P[~lowN,0],P[~lowN,1],P[~lowN,2])[2]:.2f} b31 {1e3*linfit(P[~lowN,0],P[~lowN,3],P[~lowN,4])[2]:.2f}')
print('muon pT acceptance: min muon pT quantiles (1%,5%) in 1S / 3S windows, pT 8-9:', [np.quantile(mumin[(pt < 9) & (np.abs(m-c0) < 0.1)], [.01, .05]).round(2) for c0 in (9.45, 10.34)])
print('M4(i): jet-like (S_ups<0.537) slopes in fine high-pT bins')
cU = np.digitize(d['S_ups'], [.537, .700, .853])
for lo, hi in ((20, 25), (25, 30), (30, 50), (20, 22), (22, 25)):
    s = (pt >= lo) & (pt < hi); slope(s & (cU == 0), lab=f'S1 pT {lo}-{hi}'); slope(s, lab=f'all pT {lo}-{hi}')
    print(f'      <pT> in S1 lowest/highest N third: {pt[s&(cU==0)&(X<25)].mean():.2f}/{pt[s&(cU==0)&(X>45)].mean():.2f}')
print('M3: pileup halves with separate fraction fits')
for lo, hi in ((8, 9), (9, 11), (11, 15)):
    s = (pt >= lo) & (pt < hi); med = np.median(npv[s]); out = []
    for sel in (s & (npv <= med), s & (npv > med)):
        fr = shape_fit(hist(m[sel])); r_ = sb_method(m[sel], X[sel], fr, IV['nom']); out.append(r_)
    fr = shape_fit(hist(m[s]))
    o2 = [sb_method(m[sel], X[sel], fr, IV['nom']) for sel in (s & (npv <= med), s & (npv > med))]
    print(f'  pT {lo}-{hi}: own fits low/high PU d12 {out[0][1]:.2f}+-{out[0][2]:.2f} / {out[1][1]:.2f}+-{out[1][2]:.2f}, d13 {out[0][3]:.2f}+-{out[0][4]:.2f} / {out[1][3]:.2f}+-{out[1][4]:.2f} ; common fractions: d13 {o2[0][3]:.2f}/{o2[1][3]:.2f}; S/B(1S window) low/high: ', end='')
    for sel in (s & (npv <= med), s & (npv > med)):
        w = sel & (m > 9.3) & (m < 9.6); sbn = sel & (((m > 8.7) & (m < 9.0)) | ((m > 10.7) & (m < 11.3)))
        print(f'{w.sum()/sbn.sum():.3f}', end=' ')
    print()
