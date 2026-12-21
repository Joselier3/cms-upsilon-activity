"""Upsilon(nS)/Upsilon(1S) vs event activity. usage: analyse_ups.py <npz> <outprefix>"""
import sys, json, numpy as np, upsfit, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
d = dict(np.load(sys.argv[1])); pre = sys.argv[2]
# dedupe on (run, event)
key = (d['run'].astype(np.int64) - 270000) * 2**34 + d['event'].astype(np.int64)
_, ui = np.unique(key, return_index=True)
print('events', len(d['m']), 'unique', len(ui))
R0 = dict(n_rows=int(len(d['m'])), n_unique=int(len(ui)))
if len(ui) < len(d['m']):
    d = {k: v[np.sort(ui)] for k, v in d.items()}
del key, ui
trig = d['HLT_Dimuon8_Upsilon_Barrel']
kin = (abs(d['y']) < 1.2) & (d['pt'] > 8)
soft = d['soft']; dz = d['dzmax']
base = trig & kin & soft & (dz < 0.1)
R = {'n_base': int(base.sum()), 'n_trig': int(trig.sum()), **R0}
inc = upsfit.fit(d['m'][base])
SH = {q: inc['v'][q] for q in ('al', 'n', 'f', 'k')}
R['inclusive'] = dict(v=inc['v'], e=inc['e'], chi2=inc['chi2'], ndf=inc['ndf'], m1S=inc['v']['s'] * upsfit.M1)
print('inclusive', R['inclusive'])
fig, ax = plt.subplots(2, 1, figsize=(8, 7), sharex=True, gridspec_kw=dict(height_ratios=[3, 1]))
ax[0].errorbar(upsfit.CEN, inc['h'], np.sqrt(inc['h']), fmt='k.', ms=3, label='data (Dimuon8_Upsilon_Barrel, pT>8, |y|<1.2)')
ax[0].plot(upsfit.CEN, inc['mu'], 'r-', label='fit'); ax[0].plot(upsfit.CEN, inc['bkg'], 'b--', label='background')
ax[0].set_ylabel('events / 10 MeV'); ax[0].legend(); ax[0].set_title('Y(nS) candle: m(1S)=%.4f GeV, sigma=%.1f MeV, chi2/ndf=%.0f/%d' % (R['inclusive']['m1S'], 1e3 * inc['v']['sig'], inc['chi2'], inc['ndf']))
ax[1].plot(upsfit.CEN, (inc['h'] - inc['mu']) / np.sqrt(inc['mu']), 'k.'); ax[1].axhline(0, c='r'); ax[1].set_xlabel('m(mumu) [GeV]'); ax[1].set_ylabel('pull')
fig.savefig(pre + '_candle.png', dpi=100); plt.close(fig)

def scan(var, edges, sel=None, **kw):
    sel = base if sel is None else sel
    out = []
    x = d[var] if isinstance(var, str) else var
    for lo, hi in zip(edges[:-1], edges[1:]):
        s = sel & (x >= lo) & (x < hi)
        if s.sum() < 3000: continue
        q = upsfit.fit(d['m'][s], shape=SH, **kw)
        out.append(dict(lo=float(lo), hi=float(hi), mean=float(x[s].mean()), n=int(s.sum()), n1=q['v']['n1'], r21=q['v']['r21'], e21=q['e']['r21'], r31=q['v']['r31'], e31=q['e']['r31'],
                        sig=q['v']['sig'], chi2=q['chi2'], ndf=q['ndf'], valid=bool(q['valid']), meanpt=float(d['pt'][s].mean())))
    return out

def line(sc, key, ekey):
    x = np.array([p['mean'] for p in sc]); y = np.array([p[key] for p in sc]); e = np.array([p[ekey] for p in sc])
    w = 1 / e**2; xm = (w * x).sum() / w.sum()
    b = (w * (x - xm) * y).sum() / (w * (x - xm)**2).sum(); eb = 1 / np.sqrt((w * (x - xm)**2).sum())
    a = (w * y).sum() / w.sum()
    chi2 = (((y - a - b * (x - xm)) / e)**2).sum(); chi2flat = (((y - a) / e)**2).sum()
    return dict(mean=float(a), slope=float(b), eslope=float(eb), z=float(b / eb), chi2=float(chi2), chi2flat=float(chi2flat), ndf=len(x) - 2,
                rel_first_last=float(y[-1] / y[0]), e_rel=float(y[-1] / y[0] * np.hypot(e[0] / y[0], e[-1] / y[-1])))

nd = d['PV_ndof']
qe = np.quantile(nd[base], np.linspace(0, 1, 17)); qe[0] = 0; qe[-1] = 1e4
q5 = np.quantile(nd[base], np.linspace(0, 1, 6)); q5[0] = 0; q5[-1] = 1e4
q3 = np.quantile(nd[base], np.linspace(0, 1, 4)); q3[0] = 0; q3[-1] = 1e4
S = {}
S['ndof'] = scan('PV_ndof', qe)
# systematic variations of the headline scan
S['ndof_cubic'] = scan('PV_ndof', qe, cubic=True)
S['ndof_freeshape'] = scan('PV_ndof', qe, free_shape=True)
S['ndof_dz05'] = scan('PV_ndof', qe, sel=trig & kin & soft & (dz < 0.05))
S['ndof_nosoft_dz1'] = scan('PV_ndof', qe, sel=trig & kin & (dz < 1.0))
S['ndof_G'] = scan('PV_ndof', qe, sel=base & ~d['isH']); S['ndof_H'] = scan('PV_ndof', qe, sel=base & d['isH'])
npv_med = np.median(d['PV_npvs'][base])
S['ndof_lowPU'] = scan('PV_ndof', qe, sel=base & (d['PV_npvs'] < npv_med)); S['ndof_highPU'] = scan('PV_ndof', qe, sel=base & (d['PV_npvs'] >= npv_med))
S['ndof_trig13'] = scan('PV_ndof', qe, sel=d['HLT_Dimuon13_Upsilon'] & (d['pt'] > 13) & (abs(d['y']) < 1.2) & soft & (dz < 0.1))
S['ndof_trig13_fwd'] = scan('PV_ndof', qe, sel=d['HLT_Dimuon13_Upsilon'] & (d['pt'] > 13) & (abs(d['y']) >= 1.2) & (abs(d['y']) < 2.4) & soft & (dz < 0.1))
S['ndof_sip3'] = scan('PV_ndof', qe, sel=base & (d['sipmax'] < 3))
S['ndof_mu2pt4'] = scan('PV_ndof', qe, sel=base & (d['mu2_pt'] > 4.5))
# control: pileup must not matter
pe = np.quantile(d['PV_npvs'][base], np.linspace(0, 1, 9)); pe = np.unique(pe); pe[0] = 0; pe[-1] = 1e4
S['npvs'] = scan('PV_npvs', pe)
# other proxies
for v in ['SoftActivityJetNjets2', 'SoftActivityJetNjets5', 'SoftActivityJetHT', 'nJet']:
    e = np.unique(np.quantile(d[v][base], np.linspace(0, 1, 9))); e[-1] = 1e6
    S[v] = scan(v, e)
# pT dependence
PT = [(8, 10), (10, 13), (13, 18), (18, 26), (26, 200)]
for lo, hi in PT:
    S['ndof_pt%d_%d' % (lo, hi)] = scan('PV_ndof', q5, sel=base & (d['pt'] >= lo) & (d['pt'] < hi))
S['pt'] = scan('pt', np.array([8, 9, 10, 11.5, 13, 15, 18, 22, 28, 40, 200.]))
# local vs global, pT-controlled: within pT bin x ndof tercile, split by activity toward / transverse / away from the Upsilon
PT3 = [(8, 11), (11, 15), (15, 25)]
for (plo, phi_) in PT3:
    for i in range(3):
        t = base & (nd >= q3[i]) & (nd < q3[i + 1]) & (d['pt'] >= plo) & (d['pt'] < phi_)
        tg = 'pt%d_%d_t%d' % (plo, phi_, i)
        S['iso_' + tg] = scan('isoabs', np.array([-1, 1e-6, 1.5, 4.0, 1e4]), sel=t)
        for reg in ('tow', 'tra', 'awy'):
            S['jet20%s_%s' % (reg, tg)] = scan('Jet20_' + reg, np.array([0, 1, 100]), sel=t)
            S['saj5%s_%s' % (reg, tg)] = scan('SoftActivityJet5_' + reg, np.array([0, 1, 2, 100]), sel=t)
            S['saj2%s_%s' % (reg, tg)] = scan('SoftActivityJet2_' + reg, np.array([0, 1, 2, 3, 100]), sel=t)
# mean activity per state from yield-weighted bins
def state_means(sc):
    x = np.array([p['mean'] for p in sc]); n1 = np.array([p['n1'] for p in sc]); n2 = n1 * np.array([p['r21'] for p in sc]); n3 = n1 * np.array([p['r31'] for p in sc])
    return [float((x * n).sum() / n.sum()) for n in (n1, n2, n3)]
R['mean_ndof_1S_2S_3S'] = state_means(S['ndof'])
print('mean ndof per state', R['mean_ndof_1S_2S_3S'])
L = {}
for k, sc in S.items():
    if len(sc) >= 3:
        L[k] = dict(r21=line(sc, 'r21', 'e21'), r31=line(sc, 'r31', 'e31'))
R['scans'] = S; R['lines'] = L; R['shape'] = SH; R['ndof_edges10'] = list(map(float, qe)); R['ndof_edges3'] = list(map(float, q3))
json.dump(R, open(pre + '_results.json', 'w'), indent=1)
for k in L:
    print('%-22s r21 slope z=%6.1f last/first=%.3f+-%.3f | r31 z=%6.1f last/first=%.3f+-%.3f' % (k, L[k]['r21']['z'], L[k]['r21']['rel_first_last'], L[k]['r21']['e_rel'], L[k]['r31']['z'], L[k]['r31']['rel_first_last'], L[k]['r31']['e_rel']))
for k in S:
    if len(S[k]) < 3:
        print(k, [(p['lo'], round(p['r21'], 4), round(p['e21'], 4), round(p['r31'], 4), round(p['e31'], 4)) for p in S[k]])
print('bad fits', [(k, p['lo']) for k in S for p in S[k] if not p['valid'] or p['chi2'] / p['ndf'] > 1.4])
