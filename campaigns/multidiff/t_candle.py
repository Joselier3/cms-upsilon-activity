"""Candle and per-pT-slice signal shapes (free-shape inclusive fits). Writes shapes.json and plots/candle.png"""
import time, json, numpy as np, md
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
d = md.load(); print('rows', len(d['m']))
out = {}
t0 = time.time(); h = np.bincount(d['ib'], minlength=md.NB).astype(float); q = md.fit(h, free_shape=True); print('inclusive fit time', time.time() - t0)
out['incl'] = {k: q['v'][k] for k in ('al', 'n', 'f', 'k', 'sig', 's')}
print('CANDLE inclusive pT 8-50: m(1S) = %.4f GeV (scale %.5f)  core sigma %.1f MeV  N(1S) = %.0f  r21 %.4f+-%.4f r31 %.4f+-%.4f  chi2/ndf %.0f/%d' % (q['v']['s'] * l2m if (l2m := 9.4604) else 0, q['v']['s'], 1e3 * q['v']['sig'], q['n1'], q['r21'], q['e21'], q['r31'], q['e31'], q['chi2'], q['ndf']))
out['candle'] = dict(mass=q['v']['s'] * 9.4604, sigma=q['v']['sig'], n1=q['n1'], r21=q['r21'], r31=q['r31'], chi2=q['chi2'], ndf=q['ndf'], rows=len(d['m']))
fig, ax = plt.subplots(2, 3, figsize=(16, 8)); ax = ax.ravel()
def draw(a, q, title):
    a.errorbar(md.CEN, q['mu'] * 0 + np.asarray(hh), np.sqrt(hh), fmt='k.', ms=2); a.plot(md.CEN, q['mu'], 'r-'); a.plot(md.CEN, q['parts'][3], 'b--'); a.set_title(title, fontsize=9); a.set_xlabel('m(mu mu) [GeV]')
hh = h; draw(ax[0], q, 'pT 8-50: m1S %.4f, sigma %.0f MeV, chi2/ndf %.0f/%d' % (q['v']['s'] * 9.4604, 1e3 * q['v']['sig'], q['chi2'], q['ndf']))
ip = np.digitize(d['pt'], md.PT_EDGES) - 1
for i in range(5):
    t0 = time.time(); hh = np.bincount(d['ib'][ip == i], minlength=md.NB).astype(float); q = md.fit(hh, free_shape=True)
    t1 = time.time(); q2 = md.fit(hh, shape={k: q['v'][k] for k in ('al', 'n', 'f', 'k', 'sig')}); t2 = time.time()
    out[f'pt{i}'] = {k: q['v'][k] for k in ('al', 'n', 'f', 'k', 'sig', 's')}
    print('pT %g-%g: N1S %.0f  m %.4f sig %.1f MeV  al %.2f f %.2f k %.2f  r21 %.4f+-%.4f r31 %.4f+-%.4f  chi2 %.0f/%d  S/B(1S +-2sig) %.2f  t_free %.1fs t_fixed %.2fs' % (md.PT_EDGES[i], md.PT_EDGES[i + 1], q['n1'], q['v']['s'] * 9.4604, 1e3 * q['v']['sig'], q['v']['al'], q['v']['f'], q['v']['k'], q['r21'], q['e21'], q['r31'], q['e31'], q['chi2'], q['ndf'],
          q['parts'][0][abs(md.CEN - 9.45) < 0.12].sum() / q['parts'][3][abs(md.CEN - 9.45) < 0.12].sum(), t1 - t0, t2 - t1))
    out[f'pt{i}'].update(n1=q['n1'], r21=q['r21'], r31=q['r31'], chi2=q['chi2'], ndf=q['ndf'])
    draw(ax[i + 1], q, 'pT %g-%g: m1S %.4f, sigma %.0f MeV, chi2/ndf %.0f/%d' % (md.PT_EDGES[i], md.PT_EDGES[i + 1], q['v']['s'] * 9.4604, 1e3 * q['v']['sig'], q['chi2'], q['ndf']))
plt.tight_layout(); plt.savefig('plots/candle_upsilon.png', dpi=100)
json.dump(out, open('shapes.json', 'w'), indent=1, default=float)
print('class fractions S', np.bincount(d['scls']) / len(d['m']), 'J', np.bincount(d['jcls']) / len(d['m']), 'npvs median', np.median(d['PV_npvs']), 'ndof mean', d['PV_ndof'].mean())
