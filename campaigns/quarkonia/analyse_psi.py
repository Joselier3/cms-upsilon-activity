"""psi(2S)/J/psi trend vs activity. usage: analyse_psi.py <npz> <prefix>"""
import sys, json, numpy as np, psifit, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
d = dict(np.load(sys.argv[1])); pre = sys.argv[2]
key = (d['run'].astype(np.int64) - 270000) * 2**34 + d['event']; _, ui = np.unique(key, return_index=True)
print('rows', len(key), 'unique', len(ui)); NROWS = (int(len(key)), int(len(ui))); d = {k: v[np.sort(ui)] for k, v in d.items()}
PTMIN = 21.0
com = (d['pt'] > PTMIN) & (abs(d['y']) < 1.2) & d['soft'] & (d['dzmax'] < 0.1)
J = com & d['HLT_Dimuon20_Jpsi']; P = com & d['HLT_Dimuon13_PsiPrime']
m, nd, pt = d['m'], d['PV_ndof'], d['pt']
R = {}
aJ = psifit.fit1(m[J], 'J'); SH = {q: aJ['v'][q] for q in ('al', 'f', 'k')}
aP = psifit.fit1(m[P], 'P', shape=SH, s=aJ['v']['s']); SR = aP['v']['sig'] / aJ['v']['sig']
R['candle'] = dict(mJpsi=aJ['v']['s'] * psifit.MJ, sigJ=aJ['v']['sig'], NJ=aJ['v']['N'], chi2J=aJ['chi2'], ndfJ=aJ['ndf'], NP=aP['v']['N'], eNP=aP['e']['N'], sigP=aP['v']['sig'], chi2P=aP['chi2'], ndfP=aP['ndf'], sigratio=SR, mass_ratio=psifit.MP / psifit.MJ)
print(R['candle'])
fig, ax = plt.subplots(1, 2, figsize=(13, 5))
for a, f, t in ((ax[0], aJ, 'J/psi (HLT_Dimuon20_Jpsi): m=%.4f GeV, sigma=%.1f MeV, chi2/ndf=%.0f/%d' % (R['candle']['mJpsi'], 1e3 * aJ['v']['sig'], aJ['chi2'], aJ['ndf'])), (ax[1], aP, 'psi(2S) (HLT_Dimuon13_PsiPrime): N=%.0f, sigma=%.1f MeV, chi2/ndf=%.0f/%d' % (aP['v']['N'], 1e3 * aP['v']['sig'], aP['chi2'], aP['ndf']))):
    a.errorbar(f['cen'], f['h'], np.sqrt(f['h']), fmt='k.'); a.plot(f['cen'], f['mu'], 'r-'); a.plot(f['cen'], f['bkg'], 'b--'); a.set_title(t, fontsize=9); a.set_xlabel('m(mumu) [GeV]  (pT>21, |y|<1.2)')
fig.tight_layout(); fig.savefig(pre + '_candle.png', dpi=100)
CAT = {'all': np.ones(len(m), bool), 'prompt-like (max|dxy|/s<2)': d['dxysmax'] < 2, 'prompt-tight (max|dxy|/s<1)': d['dxysmax'] < 1, 'nonprompt (max|dxy|/s>5)': d['dxysmax'] > 5}
def scan(x, edges, sel, free_J=False):
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        c = sel & (x >= lo) & (x < hi)
        if (c & P).sum() < 3000: continue
        r, e, a, b = psifit.ratio(m[c & J], m[c & P], SH, SR, free_J=free_J)
        out.append(dict(lo=float(lo), hi=float(hi), mean=float(x[c & J].mean()), r=r, e=e, NJ=a['v']['N'], NP=b['v']['N'], chi2J=a['chi2'] / a['ndf'], chi2P=b['chi2'] / b['ndf'], sigJ=a['v']['sig'],
                        ptJ=float(pt[c & J].mean()), ptP=float(pt[c & P].mean()), valid=bool(a['valid'] and b['valid'])))
    return out
def line(sc):
    x = np.array([p['mean'] for p in sc]); y = np.array([p['r'] for p in sc]); e = np.array([p['e'] for p in sc]); w = 1 / e**2; xm = (w * x).sum() / w.sum()
    b = (w * (x - xm) * y).sum() / (w * (x - xm)**2).sum(); eb = 1 / np.sqrt((w * (x - xm)**2).sum()); a = (w * y).sum() / w.sum()
    return dict(mean=float(a), rel_slope_per100=float(100 * b / a), e_rel_slope_per100=float(100 * eb / a), z=float(b / eb), chi2=float((((y - a - b * (x - xm)) / e)**2).sum()), ndf=len(x) - 2,
                last_over_first=float(y[-1] / y[0]), e_lof=float(y[-1] / y[0] * np.hypot(e[0] / y[0], e[-1] / y[-1])))
qe = np.quantile(nd[J], np.linspace(0, 1, 9)); qe[0] = 0; qe[-1] = 1e5
S = {}; L = {}
for cn, cs in CAT.items():
    S['ndof | ' + cn] = scan(nd, qe, cs)
    for lo, hi in ((21, 26), (26, 34), (34, 500)):
        S['ndof | %s | pT %d-%d' % (cn, lo, hi)] = scan(nd, qe[::2], cs & (pt >= lo) & (pt < hi))
    pe = np.unique(np.quantile(d['PV_npvs'][J], np.linspace(0, 1, 7))).astype(float); pe[0] = 0; pe[-1] = 1e5
    S['npvs | ' + cn] = scan(d['PV_npvs'], pe, cs)
    S['ndof | ' + cn + ' | RunG'] = scan(nd, qe[::2], cs & ~d['isH']); S['ndof | ' + cn + ' | RunH'] = scan(nd, qe[::2], cs & d['isH'])
    S['pt | ' + cn] = scan(pt, np.array([21, 23, 26, 30, 36, 45, 500.]), cs)
    S['ndof | ' + cn + ' | free J/psi shape'] = scan(nd, qe, cs, free_J=True)
    # local activity at fixed ndof: iso>0 (<4) vs iso=0, in ndof quartiles and 3 pT bins
    rr = []
    for a_, b_ in zip(qe[::2][:-1], qe[::2][1:]):
        for lo, hi in ((21, 26), (26, 34), (34, 500)):
            c = cs & (nd >= a_) & (nd < b_) & (pt >= lo) & (pt < hi)
            A = c & (d['isoabs'] <= 0); B = c & (d['isoabs'] > 0) & (d['isoabs'] < 4)
            if (A & P).sum() < 2000 or (B & P).sum() < 2000: continue
            ra, ea, _, _ = psifit.ratio(m[A & J], m[A & P], SH, SR); rb, eb, _, _ = psifit.ratio(m[B & J], m[B & P], SH, SR)
            rr.append((rb / ra, rb / ra * np.hypot(ea / ra, eb / rb)))
    if rr:
        x = np.array([q[0] for q in rr]); e = np.array([q[1] for q in rr]); w = (x / e)**2
        R['local iso>0 vs 0 | ' + cn] = dict(rr=float((w * x).sum() / w.sum()), e=float(np.sqrt((w**2 * e**2).sum()) / w.sum()), chi2=float((((x - (w * x).sum() / w.sum()) / e)**2).sum()), ndf=len(rr) - 1)
        print('local', cn, R['local iso>0 vs 0 | ' + cn])
for k, sc in S.items():
    if len(sc) >= 3:
        L[k] = line(sc); print('%-48s slope/100 %+.3f+-%.3f (z=%+.1f) last/first %.3f+-%.3f chi2lin %.1f/%d' % (k, L[k]['rel_slope_per100'], L[k]['e_rel_slope_per100'], L[k]['z'], L[k]['last_over_first'], L[k]['e_lof'], L[k]['chi2'], L[k]['ndf']))
print('bad', [(k, p['lo'], round(p['chi2J'], 1), round(p['chi2P'], 1)) for k in S for p in S[k] if not p['valid'] or p['chi2P'] > 1.5])
print('ndof all:', [(round(p['mean'], 1), round(p['r'], 5), round(p['e'], 5), round(p['ptJ'], 2), round(p['ptP'], 2), round(p['chi2J'], 1)) for p in S['ndof | all']])
R['rows_unique'] = NROWS; R['n_J_sel'] = int(J.sum()); R['n_P_sel'] = int(P.sum()); R['scans'] = S; R['lines'] = L; json.dump(R, open(pre + '_results.json', 'w'), indent=1)
fig, ax = plt.subplots(1, 2, figsize=(13, 5))
for (cn, st) in zip(CAT, ('ko-', 'b^-', 'cv-', 'rs-')):
    sc = S['ndof | ' + cn]; y = np.array([p['r'] for p in sc]); e = np.array([p['e'] for p in sc]); w = 1 / e**2; mu = (w * y).sum() / w.sum()
    ax[0].errorbar([p['mean'] for p in sc], y / mu, e / mu, fmt=st, label='%s: slope %+.1f+-%.1f %% per 100 ndof' % (cn, 100 * L['ndof | ' + cn]['rel_slope_per100'], 100 * L['ndof | ' + cn]['e_rel_slope_per100']))
    sc = S['npvs | ' + cn]; y = np.array([p['r'] for p in sc]); e = np.array([p['e'] for p in sc]); w = 1 / e**2; mu = (w * y).sum() / w.sum()
    ax[1].errorbar([p['mean'] for p in sc], y / mu, e / mu, fmt=st, label=cn)
ax[0].axhline(1, c='gray'); ax[0].set_xlabel('PV_ndof'); ax[0].set_ylabel('N psi(2S) / N J/psi, normalised to its mean (different triggers: only the trend is meaningful)'[:60]); ax[0].set_title('psi(2S)/J/psi trend vs same-vertex activity, pT>21, |y|<1.2'); ax[0].legend(fontsize=8)
ax[1].axhline(1, c='gray'); ax[1].set_xlabel('PV_npvs (pileup control)'); ax[1].legend(fontsize=8); ax[1].set_title('control: pileup')
fig.tight_layout(); fig.savefig(pre + '_ratio_vs_activity.png', dpi=100)
