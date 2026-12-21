import json, numpy as np, l2
d = l2.load(['mu1_ichg', 'mu2_ichg'])
print('nominal sample', len(d['m']))
q = l2.fit(d['m'], shape=dict(al=1.6, n=2.0, f=0.6, k=1.8), free_shape=True)
v = q['v']; print('inclusive fit', {k: round(x, 5) for k, x in v.items()}, 'chi2/ndf %.0f/%d' % (q['chi2'], q['ndf']))
print('Y1S mass %.4f width %.1f MeV  N1S %.0f r21 %.4f+-%.4f r31 %.4f+-%.4f' % (v['s'] * l2.M1, v['sig'] * 1e3, v['n1'], v['r21'], q['e']['r21'], v['r31'], q['e']['r31']))
json.dump({k: v[k] for k in ('al', 'n', 'f', 'k')}, open('shape0.json', 'w'))
iso = d['mu1_ichg'] + d['mu2_ichg']
print('P(iso>0)', (iso > 0).mean())
O = {}
O['nominal'] = l2.dratio(d, iso <= 0, iso > 0, label='NOMINAL iso>0 vs iso=0')
rng = np.random.default_rng(7); coin = rng.random(len(iso)) < 0.5
O['closure'] = l2.dratio(d, coin, ~coin, label='closure random halves')
json.dump(O, open('t0.json', 'w'), indent=1)
