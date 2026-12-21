"""M6: psi(2S)/J/psi versus activity, prompt- and nonprompt-enriched, overall and in topology classes. Trend only.
Nominal (as campaigns/quarkonia, fixed there): pT>21 GeV, |y|<1.2, soft-ID muons with |dz|<0.1 cm; J/psi from HLT_Dimuon20_Jpsi, psi(2S) from
HLT_Dimuon13_PsiPrime (different prescales: the absolute ratio is meaningless, only its dependence on activity is used); prompt-enriched = both muons
|dxy|/sigma<2, nonprompt-enriched = a muon with |dxy|/sigma>5. Fit: J/psi floats width and scale, psi(2S) uses the scaled width (psifit.ratio).
(A) full Charmonium skim (cache/quarkonia_v1 -> campaigns/quarkonia/psi.npz): 8 PV_ndof bins; coarse topology from nJet only.
(B) partial re-skim with jets and track-jets (cache/multidiff_psi): same sphericity proxy and jet classes as for the Upsilon (boundaries NOT re-validated for
    charmonium events), 4 PV_ndof bins per class.
Variations: free J/psi shape; narrower mass windows; Run G/H; pileup halves; two random halves."""
import sys, csv, json, numpy as np
sys.path.insert(0, '../quarkonia'); import psifit, md
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from topo import sphericity
rng = np.random.default_rng(5)
def dedup(d):
    key = (d['run'].astype(np.int64) - 270000) * 2**34 + d['event']; _, ui = np.unique(key, return_index=True); return {k: v[np.sort(ui)] for k, v in d.items()}
def prep(d, J, P):
    aJ = psifit.fit1(d['m'][J], 'J'); SH = {q: aJ['v'][q] for q in ('al', 'f', 'k')}; aP = psifit.fit1(d['m'][P], 'P', shape=SH, s=aJ['v']['s']); return aJ, aP, SH, aP['v']['sig'] / aJ['v']['sig']
def scan(d, J, P, sel, edges, SH, SR, minP=1500, free_J=False):
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        c = sel & (d['PV_ndof'] >= lo) & (d['PV_ndof'] < hi)
        if (c & P).sum() < minP: continue
        r, e, a, b = psifit.ratio(d['m'][c & J], d['m'][c & P], SH, SR, free_J=free_J)
        if not (a['valid'] and b['valid']): continue
        out.append(dict(ndof_lo=float(lo), ndof_hi=float(hi), ndof=float(d['PV_ndof'][c & J].mean()), ntrk=float(md.ntrk(d['PV_ndof'][c & J]).mean()), r=r, e=e, NJ=a['v']['N'], NP=b['v']['N'], ptJ=float(d['pt'][c & J].mean()), ptP=float(d['pt'][c & P].mean())))
    return out
def line(sc, axis='ntrk'):
    if len(sc) < 3: return None
    q = md.linfit([p[axis] for p in sc], [p['r'] for p in sc], [p['e'] for p in sc]); y = np.array([p['r'] for p in sc]); w = 1 / np.array([p['e'] for p in sc])**2; mean = (w * y).sum() / w.sum()
    q['rel_b'] = 100 * q['b'] / mean; q['rel_eb'] = 100 * q['eb'] / mean; q['mean'] = mean; return q
CATS = (('all', lambda d: np.ones(len(d['m']), bool)), ('prompt-enriched', lambda d: d['dxysmax'] < 2), ('nonprompt-enriched', lambda d: d['dxysmax'] > 5))
def study(d, J, P, classes, nb, label, rows, pts, variations=True, minP=1500):
    aJ, aP, SH, SR = prep(d, J, P)
    print('%s: CANDLE J/psi m = %.4f GeV, sigma %.1f MeV, N = %.0f, chi2/ndf %.0f/%d ; psi(2S) N = %.0f, sigma %.1f MeV, chi2/ndf %.0f/%d' % (label, aJ['v']['s'] * psifit.MJ, 1e3 * aJ['v']['sig'], aJ['v']['N'], aJ['chi2'], aJ['ndf'], aP['v']['N'], 1e3 * aP['v']['sig'], aP['chi2'], aP['ndf']), flush=True)
    qe = np.quantile(d['PV_ndof'][J], np.linspace(0, 1, nb + 1)); qe[0] = 0; qe[-1] = 1e5; med = np.median(d['PV_npvs'][J]); half = rng.random(len(d['m'])) < 0.5
    for cname, cm in classes:
        for cat, cf in CATS:
            sel = cm & cf(d); sc = scan(d, J, P, sel, qe, SH, SR, minP)
            for p in sc: pts.append(dict(sample=label, cls=cname, category=cat, **p))
            for axis in ('ntrk', 'ndof'):
                q = line(sc, axis)
                if q is None: continue
                row = dict(sample=label, cls=cname, category=cat, axis='N_trk_approx' if axis == 'ntrk' else 'PV_ndof', n_points=len(sc), N_Jpsi=sum(p['NJ'] for p in sc), N_psi2S=sum(p['NP'] for p in sc), frac_of_Jpsi=float((sel & J).sum() / max(1, (J & cf(d)).sum())),
                           mean_ratio=q['mean'], slope_pct_per_unit=q['rel_b'], slope_pct_stat=q['rel_eb'], chi2=q['chi2'], ndf=q['ndf'], x_min=sc[0][axis], x_max=sc[-1][axis],
                           last_over_first=sc[-1]['r'] / sc[0]['r'], last_over_first_err=sc[-1]['r'] / sc[0]['r'] * np.hypot(sc[0]['e'] / sc[0]['r'], sc[-1]['e'] / sc[-1]['r']), ptJ=float(np.mean([p['ptJ'] for p in sc])))
                row['slope_pct_stat_scaled'] = row['slope_pct_stat'] * max(1, np.sqrt(q['chi2'] / max(1, q['ndf'])))
                if variations and axis == 'ntrk':
                    v = {}
                    v['free_Jpsi_shape'] = line(scan(d, J, P, sel, qe, SH, SR, minP, free_J=True))
                    W0 = dict(psifit.WIN); psifit.WIN['J'] = (2.99, 3.21, 44, psifit.MJ); psifit.WIN['P'] = (3.50, 3.90, 80, psifit.MP)
                    aJ2, aP2, SH2, SR2 = prep(d, J, P); v['narrow_windows'] = line(scan(d, J, P, sel, qe, SH2, SR2, minP)); psifit.WIN.update(W0)
                    for nm, s in (('Run2016G', ~d['isH']), ('Run2016H', d['isH']), ('lowPU', d['PV_npvs'] <= med), ('highPU', d['PV_npvs'] > med), ('randA', half), ('randB', ~half)):
                        v[nm] = line(scan(d, J, P, sel & s, qe[::2] if nb >= 8 else qe, SH, SR, minP // 2))
                    for nm, q2 in v.items():
                        if q2 is not None: row['slope_' + nm] = q2['rel_b']; row['slope_err_' + nm] = q2['rel_eb']
                    row['slope_sys_model'] = max([abs(v[k]['rel_b'] - q['rel_b']) for k in ('free_Jpsi_shape', 'narrow_windows') if v[k] is not None] or [np.nan])
                rows.append(row)
                if axis == 'ntrk': print('  %-30s %-20s slope %+.3f+-%.3f %%/track (scaled %.3f, sys %.3f) chi2 %.1f/%d last/first %.3f+-%.3f  frac %.3f NP %.0f <pT> %.1f' % (cname, cat, row['slope_pct_per_unit'], row['slope_pct_stat'], row['slope_pct_stat_scaled'], row.get('slope_sys_model', np.nan), q['chi2'], q['ndf'], row['last_over_first'], row['last_over_first_err'], row['frac_of_Jpsi'], row['N_psi2S'], row['ptJ']), flush=True)
    return aJ, aP
rows, pts = [], []
# ---------- (A) full sample
d = dedup(dict(np.load('../quarkonia/psi.npz'))); com = (d['pt'] > 21) & (abs(d['y']) < 1.2) & d['soft'] & (d['dzmax'] < 0.1); d = {k: v[com] for k, v in d.items()}
J, P = d['HLT_Dimuon20_Jpsi'], d['HLT_Dimuon13_PsiPrime']; print('full sample rows', len(d['m']), 'nJet distribution (J/psi trigger)', np.round(np.bincount(np.clip(d['nJet'][J], 0, 5)) / J.sum(), 3))
cls = [('all events', np.ones(len(d['m']), bool)), ('nJet<=1 (pT>15, incl. J/psi jet)', d['nJet'] <= 1), ('nJet==2', d['nJet'] == 2), ('nJet>=3', d['nJet'] >= 3)]
aJ, aP = study(d, J, P, cls, 8, 'A: full Charmonium skim', rows, pts)
fig, ax = plt.subplots(1, 3, figsize=(18, 5))
for a, f, t in ((ax[0], aJ, 'J/psi candle: m=%.4f GeV, sigma=%.1f MeV' % (aJ['v']['s'] * psifit.MJ, 1e3 * aJ['v']['sig'])), (ax[1], aP, 'psi(2S): N=%.0f' % aP['v']['N'])):
    a.errorbar(f['cen'], f['h'], np.sqrt(f['h']), fmt='k.'); a.plot(f['cen'], f['mu'], 'r-'); a.plot(f['cen'], f['bkg'], 'b--'); a.set_title(t, fontsize=9); a.set_xlabel('m(mu mu) [GeV], pT>21, |y|<1.2')
for cat, c in (('prompt-enriched', 'C0'), ('nonprompt-enriched', 'C3')):
    pp = [p for p in pts if p['cls'] == 'all events' and p['category'] == cat]; y0 = np.mean([p['r'] for p in pp])
    ax[2].errorbar([p['ntrk'] for p in pp], [p['r'] / y0 for p in pp], [p['e'] / y0 for p in pp], fmt='o-', color=c, label=cat)
ax[2].set_xlabel('approx. N_trk'); ax[2].set_ylabel('psi(2S)/J/psi, normalised to its mean (two triggers: trend only)'); ax[2].legend(); ax[2].grid(alpha=.3)
plt.tight_layout(); plt.savefig('plots/M6_charmonium.png', dpi=100)
# ---------- (B) partial re-skim with topology
try:
    d = dedup(dict(np.load('psi_md.npz'))); cnt = json.load(open('psi_md.counts.json'))
    J, P = d['tJ'], d['tP']; rem = np.maximum(d['SoftActivityJetHT'] - d['sa_all_sum'], 0); St = sphericity(d['sa_all_sum'], d['sa_all_xx'], d['sa_all_xy'], rem)
    St_rec = sphericity(d['sa_nomu_sum'], d['sa_nomu_xx'], d['sa_nomu_xy'], rem); B = md.CFG['st_bounds']; sc = np.digitize(St, B); jc = np.where(d['nj20'] == 0, 0, np.where(d['nj20_away'] > 0, 1, 2))
    print('partial re-skim: events read', cnt['n_read'], 'rows', len(d['m']), 'S class fractions (J/psi)', np.round(np.bincount(sc[J], minlength=4) / J.sum(), 3), 'J classes', np.round(np.bincount(jc[J], minlength=3) / J.sum(), 3), 'recoil-only S fractions', np.round(np.bincount(np.digitize(St_rec[J & (St_rec >= 0)], md.CFG['st_rec_bounds']), minlength=4) / J.sum(), 3))
    rc = np.where(St_rec >= 0, np.digitize(St_rec, md.CFG['st_rec_bounds']), -1)
    up, uf = d['pt'].astype(float), d['phi'].astype(float); St_on = sphericity(d['sa_nomu_sum'] + up, d['sa_nomu_xx'] + up * np.cos(uf)**2, d['sa_nomu_xy'] + up * np.cos(uf) * np.sin(uf), rem)
    uc = np.digitize(St_on, md.CFG['st_ups_bounds']); print('onium-as-one-object S fractions (J/psi)', np.round(np.bincount(uc[J], minlength=4) / J.sum(), 3), 'median', np.median(St_on[J]))
    t3 = np.quantile(St_on[J], [1 / 3, 2 / 3]); ut = np.digitize(St_on, t3); print('onium-as-one-object in-sample tercile boundaries', np.round(t3, 3))
    cls = [('all events', np.ones(len(d['m']), bool))] + [(md.SNAMES[c], sc == c) for c in range(4)] + [('S1+S2 (S_T<0.70)', sc <= 1), ('S3+S4 (S_T>0.70)', sc >= 2)] + [(md.JNAMES[c], jc == c) for c in range(3)] + [('recoil-only ' + md.SNAMES[c], rc == c) for c in range(4)] + [('onium-as-one-object ' + md.SNAMES[c], uc == c) for c in range(4)] + [('onium-as-one-object S3+S4 (S_T>0.70)', uc >= 2)] + [('onium-as-one-object tercile %d (in-sample boundaries)' % (c + 1), ut == c) for c in range(3)]
    study(d, J, P, cls, 4, 'B: partial re-skim with topology', rows, pts, variations=False, minP=400)
except FileNotFoundError: print('no psi_md.npz yet')
for path, rr in (('tables/M6_charmonium_slopes.csv', rows), ('tables/M6_charmonium_points.csv', pts)):
    keys = list(dict.fromkeys(k for r in rr for k in r))
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, keys); w.writeheader(); [w.writerow({k: (round(v, 5) if isinstance(v, (float, np.floating)) else v) for k, v in r.items()}) for r in rr]
