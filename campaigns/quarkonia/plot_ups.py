import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = json.load(open('ups_results.json')); S = R['scans']; O = json.load(open('ups3_results.json')); O2 = json.load(open('ups2_results.json'))
def xy(sc, k, e): return [p['mean'] for p in sc], [p[k] for p in sc], [p[e] for p in sc]
fig, ax = plt.subplots(2, 2, figsize=(13, 10))
for a, (k, e, lab) in zip(ax[0], (('r21', 'e21', 'Y(2S)/Y(1S)'), ('r31', 'e31', 'Y(3S)/Y(1S)'))):
    for name, st, lb in (('ndof', 'ko', 'nominal (16.4 fb$^{-1}$, pT>8, |y|<1.2)'), ('ndof_G', 'b^', 'Run2016G'), ('ndof_H', 'rv', 'Run2016H'), ('ndof_lowPU', 'gs', 'PV_npvs < median'), ('ndof_highPU', 'mD', 'PV_npvs >= median'), ('ndof_cubic', 'c.', 'cubic background')):
        x, y, er = xy(S[name], k, e); a.errorbar(x, y, er, fmt=st, ms=4 if name != 'ndof' else 6, alpha=0.8, label=lb, ls='-' if name == 'ndof' else 'none')
    a.set_xlabel('PV_ndof of the dimuon vertex  (~2 x N tracks)'); a.set_ylabel(lab + ' yield ratio (x dimuon BR, uncorrected)'); a.legend(fontsize=8); a.set_title(lab + ' vs same-vertex track activity')
a = ax[1][0]
for name, c in zip(['ndof_pt8_10', 'ndof_pt10_13', 'ndof_pt13_18', 'ndof_pt18_26', 'ndof_pt26_200'], plt.cm.viridis(np.linspace(0, 0.9, 5))):
    for k, e, ls, mk in (('r21', 'e21', '-', 'o'), ('r31', 'e31', '--', 's')):
        x, y, er = xy(S[name], k, e); y = np.array(y); a.errorbar(x, y / y[0], np.array(er) / y[0], color=c, ls=ls, marker=mk, ms=4, label=(name[5:].replace('_', '-').replace('pt', 'pT ') + ' GeV') if k == 'r21' else None)
a.axhline(1, c='gray', lw=0.5); a.set_xlabel('PV_ndof'); a.set_ylabel('ratio / ratio in lowest-activity bin'); a.set_title('pT dependence (solid: 2S/1S, dashed: 3S/1S)'); a.legend(fontsize=8)
a = ax[1][1]
x, y, er = xy(S['npvs'], 'r21', 'e21'); y = np.array(y); a.errorbar(x, y / y.mean(), np.array(er) / y.mean(), fmt='ko-', label='2S/1S vs PV_npvs (pileup control)')
x, y, er = xy(S['npvs'], 'r31', 'e31'); y = np.array(y); a.errorbar(x, y / y.mean(), np.array(er) / y.mean(), fmt='rs--', label='3S/1S vs PV_npvs (pileup control)')
x, y, er = xy(S['ndof'], 'r21', 'e21'); y = np.array(y); a.errorbar(np.array(x) / 4, y / y.mean(), np.array(er) / y.mean(), fmt='b^:', alpha=0.5, label='2S/1S vs PV_ndof/4 (for scale)')
a.set_xlabel('PV_npvs  (or PV_ndof/4)'); a.set_ylabel('ratio / mean'); a.set_title('Control: pileup. Residual +4% slope tracks <pT> rising 14.1->15.2 GeV with lumi;\nat fixed ndof and pT: 1.013+-0.005, 1.003+-0.004, 0.996+-0.005'); a.legend(fontsize=8)
fig.tight_layout(); fig.savefig('ups_ratio_vs_activity.png', dpi=100)
fig, ax = plt.subplots(1, 2, figsize=(14, 5.5))
a = ax[0]; dose = ['dose: 0<iso<1', 'dose: 1<iso<2', 'dose: 2<iso<4', 'dose: 4<iso<8']; xs = np.arange(4)
for k, e, st, lb in (('rr21', 'e21', 'ko-', 'Y(2S)/Y(1S)'), ('rr31', 'e31', 'rs-', 'Y(3S)/Y(1S)'), ('rr32', 'e32', 'b^-', 'Y(3S)/Y(2S)')):
    a.errorbar(xs, [O[n][k] for n in dose], [O[n][e] for n in dose], fmt=st, label=lb)
a.axhline(1, c='gray'); a.set_xticks(xs); a.set_xticklabels(['0-1', '1-2', '2-4', '4-8']); a.set_xlabel('charged PF pT sum within dR<0.3 of the two muons [GeV]'); a.set_ylabel('ratio relative to events with zero nearby charged activity')
a.set_title('Local activity at fixed PV_ndof (8 bins) and pT (8 bins), 8<pT<28 GeV'); a.legend()
a = ax[1]; names = [n for n in O if not n.startswith('dose')]
ys = np.arange(len(names))[::-1]
a.errorbar([O[n]['rr32'] for n in names], ys, xerr=[O[n]['e32'] for n in names], fmt='b^', label='Y(3S)/Y(2S)'); a.errorbar([O[n]['rr21'] for n in names], ys, xerr=[O[n]['e21'] for n in names], fmt='ko', label='Y(2S)/Y(1S)')
a.axvline(1, c='gray'); a.set_yticks(ys); a.set_yticklabels(names, fontsize=8); a.set_xlabel('double ratio (B / A)'); a.set_title('Closure, robustness (iso>0 vs iso=0), and track-jet regions'); a.legend(fontsize=8)
fig.tight_layout(); fig.savefig('ups_local_activity.png', dpi=100)
