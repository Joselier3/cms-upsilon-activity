import numpy as np, sys
from fitlib import *
import os
SRC = os.environ.get('SRC', 'red_cache.npz'); d = np.load(SRC)
I = np.load('iso_cache.npz') if SRC == 'red_cache.npz' else None
m = d['m']; pt = d['pt']; nd = d['PV_ndof']; X = ntrk(nd); rest = d['rest']; npv = d['PV_npvs']
rem = np.maximum(d['ht']-d['sumst'], 0)
isoB = ((I['mu1_pfRelIso03_chg'] > 0) | (I['mu2_pfRelIso03_chg'] > 0)) if I is not None else np.zeros(len(m), bool)
rng = np.random.default_rng(5)
FINE = [8, 9, 10, 11, 13, 15, 17, 20, 25, 30, 50]
def dr(A, B, ptb=FINE, nact=6, extra=None, minn=4000, hold=None, nhold=1, lab='', quiet=False):
    """double ratio R(A)/R(B) averaged over cells pT x ndof-quantile (x hold-quantile)."""
    rows = []
    base = np.ones(len(m), bool) if extra is None else extra
    for lo, hi in zip(ptb[:-1], ptb[1:]):
        s = base & (pt >= lo) & (pt < hi)
        if s.sum() < 20000: continue
        fr = shape_fit(hist(m[s]))
        q = np.quantile(nd[s], np.linspace(0, 1, nact+1)); q[-1] += 1
        for i in range(nact):
            s2 = s & (nd >= q[i]) & (nd < q[i+1])
            if hold is None: subs = [s2]
            else:
                qh = np.quantile(hold[s2], np.linspace(0, 1, nhold+1)); qh[-1] += 1e-6
                subs = [s2 & (hold >= qh[j]) & (hold < qh[j+1]) for j in range(nhold)]
            for s3 in subs:
                a = s3 & A; b = s3 & B
                if min(a.sum(), b.sum()) < minn: continue
                fa = fit(hist(m[a]), fr['sh'], s0=fr['s'], k0=fr['k']); fb = fit(hist(m[b]), fr['sh'], s0=fr['s'], k0=fr['k'])
                if min(fa['N'].min(), fb['N'].min()) < 150: continue
                ra = ratios(fa); rb = ratios(fb); row = [1/(1/fa['N'][2]+1/fb['N'][2])]
                for r in ('R21', 'R31', 'R32'):
                    v = ra[r][0]/rb[r][0]; row += [v, v*np.hypot(ra[r][1]/ra[r][0], rb[r][1]/rb[r][0])]
                row += [X[a].mean()-X[b].mean(), pt[a].mean()-pt[b].mean(), isoB[a].mean()-isoB[b].mean(), a.sum()/(a.sum()+b.sum())]
                rows.append(row)
    r = np.array(rows)
    if len(r) == 0: print(f'  {lab}: no cells'); return None
    w = r[:, 0]; res = []
    for c in (1, 3, 5):
        mu = (w*r[:, c]).sum()/w.sum(); e = np.sqrt((w*w*r[:, c+1]**2).sum())/w.sum(); chi = (((r[:, c]-mu)/r[:, c+1])**2).sum(); res.append((mu, e, chi))
    av = lambda c: (w*r[:, c]).sum()/w.sum()
    if not quiet: print(f'  {lab:58s} cells {len(r):3d} R21 {res[0][0]:.3f}+-{res[0][1]:.3f} (chi2 {res[0][2]:.0f}) R31 {res[1][0]:.3f}+-{res[1][1]:.3f} (chi2 {res[1][2]:.0f}) R32 {res[2][0]:.3f}+-{res[2][1]:.3f} (chi2 {res[2][2]:.0f}) | dN {av(7):+.2f} dpT {av(8):+.3f} d(frac hadron-near-mu) {av(9):+.3f} fracA {av(10):.2f}', flush=True)
    return res
cU = np.digitize(d['S_ups'], [.537, .700, .853]); S1 = cU == 0; S4 = cU == 3
which = sys.argv[1] if len(sys.argv) > 1 else 'all'
if which in ('all', 'iso'):
    print('M4(ii) vs muon-cone hadrons (lead 02b):')
    dr(S4, S1, lab='S4/S1 all events')
    dr(S4, S1, extra=~isoB, lab='S4/S1 both muons with zero charged PF iso (no hadron)')
    dr(S4, S1, extra=isoB, lab='S4/S1 at least one muon with a PV hadron in cone')
    dr(cU == 2, S1, extra=~isoB, lab='S3/S1 no hadron'); dr(cU == 1, S1, extra=~isoB, lab='S2/S1 no hadron')
    dr(cU == 2, S1, lab='S3/S1 all'); dr(cU == 1, S1, lab='S2/S1 all')
    print('M7-like: hadron-near-muon / none, 8<pT<28')
    P28 = [8, 9, 10, 11, 13, 15, 17, 20, 28]
    dr(isoB, ~isoB, ptb=P28, lab='B/A all'); 
    for i in range(4): dr(isoB, ~isoB, ptb=P28, extra=cU == i, lab=f'B/A in S{i+1}')
    qn = np.quantile(nd, [0, .25, .5, .75, 1]); qn[-1] += 1
    for i in range(4): dr(isoB, ~isoB, ptb=P28, nact=3, extra=(nd >= qn[i]) & (nd < qn[i+1]), lab=f'B/A ndof quartile {i+1} (<N>={X[(nd>=qn[i])&(nd<qn[i+1])].mean():.0f})')
    dr(isoB, ~isoB, ptb=P28, extra=rng.random(len(m)) < 0.5, lab='B/A random half'); 
    pm = rng.permutation(isoB); dr(pm, ~pm, ptb=P28, lab='B/A labels permuted (closure)')
if which in ('all', 'rem'):
    print('What drives (ii)? soft remainder vs shape of the leading objects')
    fr_rem = rem/np.maximum(rest, 1e-3)
    med = lambda v: v  # placeholders
    # split on remainder (scalar pT of track-jets beyond the six stored) at fixed pT, ndof
    for nm, v in (('rem (HT beyond 6 leading track-jets)', rem), ('rem/rest fraction', fr_rem), ('S_ups_norem', d['S_ups_norem']), ('S_ups', d['S_ups']), ('rest-HT', rest), ('nSoftAct2 (track-jets pT>2)', I['SoftActivityJetNjets2'].astype(float)+rng.random(len(m))*0.01)):
        # top vs bottom quartile within each pT bin
        A = np.zeros(len(m), bool); B = np.zeros(len(m), bool)
        for lo, hi in zip(FINE[:-1], FINE[1:]):
            s = (pt >= lo) & (pt < hi)
            q = np.quantile(nd[s], np.linspace(0, 1, 7)); q[-1] += 1
            for i in range(6):
                s2 = s & (nd >= q[i]) & (nd < q[i+1]); ql, qh = np.quantile(v[s2], [.25, .75]); A |= s2 & (v > qh); B |= s2 & (v <= ql)
        dr(A, B, lab=f'top/bottom quartile of {nm} in (pT,ndof) cell')
    # shape at fixed remainder: split S_ups_norem top/bottom half at fixed (pT, ndof, rem tercile)
    for nm, v, hold in (('S_ups_norem | rem', d['S_ups_norem'], rem), ('rem | S_ups_norem', rem, d['S_ups_norem']), ('S_ups | rem', d['S_ups'], rem), ('rem | S_ups', rem, d['S_ups'])):
        A = np.zeros(len(m), bool); B = np.zeros(len(m), bool)
        for lo, hi in zip(FINE[:-1], FINE[1:]):
            s = (pt >= lo) & (pt < hi)
            q = np.quantile(nd[s], np.linspace(0, 1, 5)); q[-1] += 1
            for i in range(4):
                s2 = s & (nd >= q[i]) & (nd < q[i+1]); qh = np.quantile(hold[s2], [0, 1/3, 2/3, 1]); qh[-1] += 1e-6
                for j in range(3):
                    s3 = s2 & (hold >= qh[j]) & (hold < qh[j+1])
                    if s3.sum() < 100: continue
                    md = np.median(v[s3]); A |= s3 & (v > md); B |= s3 & (v <= md)
        dr(A, B, nact=4, hold=hold, nhold=3, minn=3000, lab=f'upper/lower half of {nm} at fixed (pT,ndof,hold)')

if which == 'raw':
    both = (d['nmatch1'] > 0) & (d['nmatch2'] > 0)
    CO = [8, 9, 11, 15, 20, 50]
    print('source', SRC, 'events', len(m))
    for n in (1, 2, 3):
        dr(cU == n, S1, lab=f'S{n+1}/S1 fine cells (10 pT x 6)', minn=1500)
        dr(cU == n, S1, ptb=CO, nact=4, lab=f'S{n+1}/S1 coarse cells (5 pT x 4)', minn=1500)
    dr(S4, S1, extra=both, lab='S4/S1 both muons matched to a stored track-jet', minn=1500)
    dr(S4, S1, ptb=CO, nact=4, extra=both, lab='S4/S1 both matched, coarse', minn=1500)
    pm = rng.permutation(cU); dr(pm == 3, pm == 0, ptb=CO, nact=4, lab='S4/S1 labels permuted, coarse', minn=1500)
    cI = np.digitize(d['S_incl'], [.532, .692, .848])
    def slope(sel, lab, nb=12):
        mm = m[sel]; nn = nd[sel]; fr = shape_fit(hist(mm)); q = np.quantile(nn, np.linspace(0, 1, nb+1)); q[-1] += 1; b = np.clip(np.searchsorted(q, nn, side='right')-1, 0, nb-1); P = []
        for i in range(nb):
            f = fit(hist(mm[b == i]), fr['sh'], s0=fr['s'], k0=fr['k']); R = ratios(f); P.append([X[sel][b == i].mean(), *R['R21'], *R['R31']])
        P = np.array(P); r2 = linfit(P[:, 0], P[:, 1], P[:, 2]); r3 = linfit(P[:, 0], P[:, 3], P[:, 4])
        print(f'  slope {lab:44s} n={sel.sum():8d} b21 {1e3*r2[2]:+.2f}+-{1e3*r2[3]:.2f} (chi2 {r2[4]:.0f}) b31 {1e3*r3[2]:+.2f}+-{1e3*r3[3]:.2f} (chi2 {r3[4]:.0f})', flush=True)
    slope(cI == 0, 'jet-like S_incl, pT 8-50'); slope(cI == 3, 'isotropic S_incl, pT 8-50')
    slope(S1, 'jet-like S_ups, pT 8-50')
    for lo, hi in zip(CO[:-1], CO[1:]): slope(S1 & (pt >= lo) & (pt < hi), f'jet-like S_ups, pT {lo}-{hi}', nb=8)
    slope(S1 & (pt >= 20) & (pt < 30), 'jet-like S_ups, pT 20-30', nb=8)
