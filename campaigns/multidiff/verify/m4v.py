import numpy as np, sys, json
from fitlib import *
src = sys.argv[1] if len(sys.argv) > 1 else 'red_cache.npz'
d = np.load(src); m = d['m']; pt = d['pt']; nd = d['PV_ndof']; X = ntrk(nd); y = np.abs(d['y'])
mumin = np.minimum(d['mu1_pt'], d['mu2_pt']); rest = d['rest']; npv = d['PV_npvs']
rng = np.random.default_rng(11)
FINE = [8, 9, 10, 11, 13, 15, 17, 20, 25, 30, 50]
NOM = [8, 9, 11, 15, 20, 50]
print('fractions with S<0 (undefined):', {k: float((d[k] < 0).mean()) for k in ['S_incl', 'S_ups', 'S_rec']})
for k, b in (('S_incl', [.55, .7, .85]), ('S_ups', [.55, .7, .85]), ('S_rec', [.55, .7, .85])):
    c = np.digitize(d[k], b); print(k, 'class fractions', np.bincount(c, minlength=4)/len(c), 'mean pT per class', [round(float(pt[c == i].mean()), 2) for i in range(4)], 'mean N', [round(float(X[c == i].mean()), 1) for i in range(4)])
# ---------- (i) slopes within classes
def slopes(sel, nb=12, label=''):
    mm = m[sel]; xx = X[sel]; nn = nd[sel]
    fr = shape_fit(hist(mm))
    q = np.quantile(nn, np.linspace(0, 1, nb+1)); q[-1] += 1
    b = np.clip(np.searchsorted(q, nn, side='right')-1, 0, nb-1)
    P = []
    for i in range(nb):
        f = fit(hist(mm[b == i]), fr['sh'], s0=fr['s'], k0=fr['k']); R = ratios(f)
        P.append([xx[b == i].mean(), *R['R21'], *R['R31'], pt[sel][b == i].mean()])
    P = np.array(P)
    a2, _, b2, e2, c2 = linfit(P[:, 0], P[:, 1], P[:, 2]); a3, _, b3, e3, c3 = linfit(P[:, 0], P[:, 3], P[:, 4])
    print(f'  {label:42s} n={sel.sum():8d} N {P[0,0]:.0f}-{P[-1,0]:.0f} <pT> first/last bin {P[0,5]:.1f}/{P[-1,5]:.1f}  b21 {1e3*b2:.2f}+-{1e3*e2:.2f} (b/a {1e3*b2/a2:.1f}, chi2 {c2:.0f})  b31 {1e3*b3:.2f}+-{1e3*e3:.2f} (b/a {1e3*b3/a3:.1f}, chi2 {c3:.0f})', flush=True)
    return P
print('(i) slopes [1e-3/track]')
for k, bnd in (('S_incl', [.532, .692, .848]), ('S_ups', [.537, .700, .853]), ('S_ups', [.55, .7, .85]), ('S_ups_sub', [.55, .7, .85]), ('S_rec', [.55, .7, .85])):
    c = np.digitize(d[k], bnd)
    for cl in (0, 3):
        slopes((c == cl), label=f'{k}{bnd[0]} S{cl+1} pT 8-50')
    for lo, hi in zip(NOM[:-1], NOM[1:]):
        s = (pt >= lo) & (pt < hi)
        slopes(s & (c == 0), label=f'{k}{bnd[0]} S1 pT {lo}-{hi}')
        if k == 'S_ups' and bnd[0] == .537:
            slopes(s, label=f'    all classes pT {lo}-{hi}')
            # same N range comparison: restrict inclusive to S1's ndof range handled by b/a; also S4
            if hi <= 20: slopes(s & (c == 3), label=f'{k} S4 pT {lo}-{hi}', nb=6)
# pT-flattened test of S1 pT-inclusive: narrow pT window inside the jet-like class
# ---------- (ii) double ratios at fixed pT and N
def double_ratio(cls, num, den, nact=6, ptb=FINE, actvar=nd, verbose=False, permute=False, extra=None, ymax=None, **kw):
    cells = []
    for lo, hi in zip(ptb[:-1], ptb[1:]):
        s = (pt >= lo) & (pt < hi)
        if ymax: s &= y < ymax
        if extra is not None: s &= extra
        fr = shape_fit(hist(m[s]))
        av = actvar[s]; q = np.quantile(av, np.linspace(0, 1, nact+1)); q[-1] += 1
        ab = np.clip(np.searchsorted(q, av, side='right')-1, 0, nact-1)
        idx = np.where(s)[0]
        for i in range(nact):
            ii = idx[ab == i]; cc = cls[ii]
            if permute: cc = rng.permutation(cc)
            A = ii[cc == num]; B = ii[cc == den]
            if min(len(A), len(B)) < 4000: continue
            fa = fit(hist(m[A]), fr['sh'], s0=fr['s'], k0=fr['k'], **kw); fb = fit(hist(m[B]), fr['sh'], s0=fr['s'], k0=fr['k'], **kw)
            if fa['N'].min() < 150 or fb['N'].min() < 150: continue
            ra = ratios(fa); rb = ratios(fb)
            row = dict(pt=(lo, hi), act=i, nA=len(A), nB=len(B), w=1/(1/fa['N'][2]+1/fb['N'][2]))
            for r in ('R21', 'R31', 'R32'):
                v = ra[r][0]/rb[r][0]; row[r] = (v, v*np.hypot(ra[r][1]/ra[r][0], rb[r][1]/rb[r][0]))
            sb = lambda I: ((m[I] > 10.7).sum()/(m[I] < 9.0).sum())
            row['sb'] = sb(A)/sb(B)
            # fitted background ratio under 3S vs 1S: skip; kinematic differences
            row['dpt'] = pt[A].mean()-pt[B].mean(); row['dN'] = X[A].mean()-X[B].mean(); row['dy'] = y[A].mean()-y[B].mean()
            row['dmu'] = mumin[A].mean()-mumin[B].mean(); row['drest'] = rest[A].mean()-rest[B].mean(); row['dnpv'] = npv[A].mean()-npv[B].mean()
            cells.append(row)
    out = {}
    if not cells: return None
    w = np.array([c['w'] for c in cells])
    for r in ('R21', 'R31', 'R32'):
        v = np.array([c[r][0] for c in cells]); e = np.array([c[r][1] for c in cells])
        mu = (w*v).sum()/w.sum(); er = np.sqrt((w*w*e*e).sum())/w.sum(); chi2 = (((v-mu)/e)**2).sum()
        wi = 1/e**2; mui = (wi*v).sum()/wi.sum()
        out[r] = (mu, er, chi2, len(v), mui)
    for kq in ('sb', 'dpt', 'dN', 'dy', 'dmu', 'drest', 'dnpv'):
        out[kq] = float((w*np.array([c[kq] for c in cells])).sum()/w.sum())
    out['cells'] = cells
    return out
def show(lbl, o):
    if o is None: print(f'  {lbl}: no cells'); return
    print(f'  {lbl:50s} cells {o["R21"][3]:2d} R21 {o["R21"][0]:.3f}+-{o["R21"][1]:.3f} (chi2 {o["R21"][2]:.0f}; ivw {o["R21"][4]:.3f}) R31 {o["R31"][0]:.3f}+-{o["R31"][1]:.3f} (chi2 {o["R31"][2]:.0f}) R32 {o["R32"][0]:.3f}+-{o["R32"][1]:.3f} | SBctl {o["sb"]:.3f} d<pT> {o["dpt"]:+.3f} d<N> {o["dN"]:+.2f} d|y| {o["dy"]:+.3f} d<muminpt> {o["dmu"]:+.3f} d<rest> {o["drest"]:+.1f} dnpv {o["dnpv"]:+.2f}', flush=True)
print('(ii) double ratios vs S1 (cells of 10 pT x 6 PV_ndof quantiles; weights = harmonic 3S yields)')
cU = np.digitize(d['S_ups'], [.537, .700, .853])
res = {}
for n in (1, 2, 3):
    res[n] = double_ratio(cU, n, 0); show(f'S_ups S{n+1}/S1 nominal', res[n])
show('S_ups S4/S1 labels permuted', double_ratio(cU, 3, 0, permute=True))
show('S_ups S4/S1 cubic bkg', double_ratio(cU, 3, 0, cubic=True))
show('S_ups S4/S1 free shape', double_ratio(cU, 3, 0, free_shape=True))
show('S_ups S4/S1 range 8.9-11.1', double_ratio(cU, 3, 0, rng=(8.9, 11.1)))
show('S_ups S4/S1 |y|<0.6', double_ratio(cU, 3, 0, ymax=0.6))
show('S_ups S4/S1 12 act bins', double_ratio(cU, 3, 0, nact=12))
show('S_ups S4/S1 20 pT bins', double_ratio(cU, 3, 0, ptb=[8, 8.5, 9, 9.5, 10, 10.5, 11, 12, 13, 14, 15, 16, 17, 18.5, 20, 22.5, 25, 30, 50]))
show('S_ups S4/S1 low PU', double_ratio(cU, 3, 0, extra=npv <= 19)); show('S_ups S4/S1 high PU', double_ratio(cU, 3, 0, extra=npv > 19))
h = rng.random(len(m)) < 0.5
show('S_ups S4/S1 random half A', double_ratio(cU, 3, 0, extra=h)); show('S_ups S4/S1 random half B', double_ratio(cU, 3, 0, extra=~h))
for k in ('S_ups_sub', 'S_rec', 'S_ups_norem', 'S_incl'):
    c = np.digitize(d[k], [.55, .7, .85]); show(f'{k} (0.55/0.70/0.85) S4/S1', double_ratio(c, 3, 0))
c = np.digitize(d['S_ups'], [.55, .7, .85]); show('S_ups (0.55/0.70/0.85) S4/S1', double_ratio(c, 3, 0))
# activity axis = rest-of-event track-jet HT instead of PV_ndof
show('S_ups S4/S1, cells in pT x REST-HT (not ndof)', double_ratio(cU, 3, 0, actvar=rest))
# two-dimensional activity: within (pT, ndof 4 bins, rest 4 bins) cells: split by S_ups at 0.70
print(' shape vs pT-flow: cells pT(5) x ndof(4) x rest(4): S_ups>0.70 vs <0.70 ; and x S-class: rest high vs low')
def tri(split_by, hold, lab):
    num = []; 
    for lo, hi in zip(NOM[:-1], NOM[1:]):
        s = (pt >= lo) & (pt < hi); fr = shape_fit(hist(m[s]))
        qa = np.quantile(nd[s], [0, .25, .5, .75, 1]); qa[-1] += 1
        for i in range(4):
            s2 = s & (nd >= qa[i]) & (nd < qa[i+1])
            qh = np.quantile(hold[s2], [0, .25, .5, .75, 1]); qh[-1] += 1
            for j in range(4):
                s3 = s2 & (hold >= qh[j]) & (hold < qh[j+1])
                med = np.median(split_by[s3]); A = s3 & (split_by > med); B = s3 & (split_by <= med)
                fa = fit(hist(m[A]), fr['sh'], s0=fr['s'], k0=fr['k']); fb = fit(hist(m[B]), fr['sh'], s0=fr['s'], k0=fr['k'])
                ra = ratios(fa); rb = ratios(fb)
                num.append([ra['R21'][0]/rb['R21'][0], np.hypot(ra['R21'][1]/ra['R21'][0], rb['R21'][1]/rb['R21'][0]), ra['R31'][0]/rb['R31'][0], np.hypot(ra['R31'][1]/ra['R31'][0], rb['R31'][1]/rb['R31'][0]),
                            split_by[A].mean()-split_by[B].mean(), hold[A].mean()-hold[B].mean(), X[A].mean()-X[B].mean(), pt[A].mean()-pt[B].mean()])
    a = np.array(num)
    for c0, nm in ((0, 'R21'), (2, 'R31')):
        w = 1/a[:, c0+1]**2; mu = (w*a[:, c0]).sum()/w.sum(); print(f'   {lab} {nm}: {mu:.4f}+-{1/np.sqrt(w.sum()):.4f} chi2 {(w*(a[:,c0]-mu)**2).sum():.0f}/{len(a)-1}', end='')
    print(f'  | d<split> {a[:,4].mean():+.3f} d<hold> {a[:,5].mean():+.3f} d<N> {a[:,6].mean():+.2f} d<pT> {a[:,7].mean():+.3f}', flush=True)
tri(d['S_ups'], rest, 'high-S/low-S at fixed (pT,ndof,rest-HT)')
tri(rest, d['S_ups'], 'high-rest/low-rest at fixed (pT,ndof,S_ups)')
tri(d['S_rec'], rest, 'high-S_rec/low-S_rec at fixed (pT,ndof,rest-HT)')
tri(d['ht'], nd*0+rng.random(len(nd)), 'high-HT/low-HT at fixed (pT,ndof) only')
# jets
print('jets')
for nm in ('', '_idxonly', '_nocln'):
    nj = d['nj'+nm]; na = d['nj_away'+nm]; cj = np.where(nj == 0, 0, np.where(na > 0, 1, 2))
    print(f'  cleaning "{nm}": J0/JA/JO fractions', (np.bincount(cj, minlength=3)/len(cj)).round(3))
    show(f'  JA/J0 cleaning{nm}', double_ratio(cj, 1, 0))
print('  fraction of events with mu jetIdx>=0:', float((d['mu1_jetIdx'] >= 0).mean()), float((d['mu2_jetIdx'] >= 0).mean()))
