"""Test 2: shapes, residuals, S/B per isolation category; free vs cross-fixed shapes; sideband-subtracted counts."""
import json, numpy as np, l2
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
d = l2.load(['mu1_ichg', 'mu2_ichg'])
chg = d['mu1_ichg'] + d['mu2_ichg']
cats = {'iso=0': chg <= 0, 'iso>0': chg > 0, '0<iso<1': (chg > 0) & (chg < 1), '1<iso<2': (chg >= 1) & (chg < 2), '2<iso<4': (chg >= 2) & (chg < 4), 'iso>4': chg >= 4}
O = {}
print('--- inclusive (all cells merged) free-shape fits per category; pT 8-28')
for nm, s in cats.items():
    q = l2.fit(d['m'][s], shape=l2.shape0(), free_shape=True); v, e = q['v'], q['e']
    p1, p2, p3, b = q['parts']
    def sb(M, p):
        w = (abs(l2.CEN - M * v['s']) < 2 * v['sig'] * M / l2.M1); return p[w].sum() / b[w].sum()
    O[nm] = dict(v=v, e=e, chi2=q['chi2'], ndf=q['ndf'], sb=[sb(l2.M1, p1), sb(l2.M2, p2), sb(l2.M3, p3)])
    print('%-8s N %.2e  mass1S %.4f+-%.4f sig %.2f+-%.2f MeV  al %.3f+-%.3f f %.3f+-%.3f k %.3f+-%.3f  r21 %.4f r31 %.4f r32 %.4f  S/B(1S,2S,3S) %.2f %.2f %.2f chi2 %.0f/%d' % (
        nm, s.sum(), v['s'] * l2.M1, e['s'] * l2.M1, v['sig'] * 1e3, e['sig'] * 1e3, v['al'], e['al'], v['f'], e['f'], v['k'], e['k'], v['r21'], v['r31'], v['r31'] / v['r21'], *O[nm]['sb'], q['chi2'], q['ndf']), flush=True)
    O[nm]['h'] = q['h'].tolist(); O[nm]['mu'] = q['mu'].tolist(); O[nm]['parts'] = [x.tolist() for x in q['parts']]
A, B = cats['iso=0'], cats['iso>0']
print('--- cell-wise double ratios with shape variations')
R = {}
R['nominal (shape fixed from inclusive)'] = l2.dratio(d, A, B, label='nominal fixed shape')
R['free shape per fit'] = l2.dratio(d, A, B, label='free shape (al,f,k) per fit', free_shape=True)
shA = {k: O['iso=0']['v'][k] for k in ('al', 'n', 'f', 'k')}; shB = {k: O['iso>0']['v'][k] for k in ('al', 'n', 'f', 'k')}
R['shape from iso=0 for both'] = l2.dratio(d, A, B, label='shape fixed from iso=0 category', shape=shA)
R['shape from iso>0 for both'] = l2.dratio(d, A, B, label='shape fixed from iso>0 category', shape=shB)
R['cubic bkg'] = l2.dratio(d, A, B, label='cubic-exponent background', cubic=True)
R['cubic bkg + free shape'] = l2.dratio(d, A, B, label='cubic bkg + free shape', cubic=True, free_shape=True)
json.dump(dict(cat=O, dr=R), open('t2.json', 'w'), indent=1)
# residual plot: summed over cells, nominal fits
r = l2.dratio(d, A, B, label='(for residuals)', keep=True)
fig, ax = plt.subplots(3, 2, figsize=(13, 9), sharex=True)
for j, (nm, idx) in enumerate((('iso=0', 1), ('iso>0', 2))):
    h = sum(f[idx]['h'] for f in r['fits']); mu = sum(f[idx]['mu'] for f in r['fits']); bk = sum(f[idx]['parts'][3] for f in r['fits'])
    ax[0, j].step(l2.CEN, h, where='mid', color='k', lw=0.8); ax[0, j].plot(l2.CEN, mu, 'r', lw=0.8); ax[0, j].plot(l2.CEN, bk, 'b--', lw=0.8); ax[0, j].set_title(nm + ' (sum of 64 cell fits)'); ax[0, j].set_ylabel('events / 10 MeV')
    ax[1, j].plot(l2.CEN, (h - mu) / np.sqrt(mu), 'k.', ms=3); ax[1, j].axhline(0, color='r'); ax[1, j].set_ylabel('pull'); ax[1, j].set_ylim(-8, 8)
    ax[2, j].plot(l2.CEN, (h - mu) / mu * 100, 'k.', ms=3); ax[2, j].axhline(0, color='r'); ax[2, j].set_ylabel('(data-fit)/fit [%]'); ax[2, j].set_ylim(-4, 4); ax[2, j].set_xlabel('dimuon mass [GeV]')
    for a in ax[:, j]:
        for M in (l2.M1, l2.M2, l2.M3): a.axvline(M * 0.9988, color='g', lw=0.4)
    np.save('resid_%d.npy' % j, np.array([h, mu, bk]))
plt.tight_layout(); plt.savefig('t2_residuals.png', dpi=110)
