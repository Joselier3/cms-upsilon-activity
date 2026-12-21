"""Geometry check for the local-activity effect: how fast does P(iso>0) of each Upsilon state vary with pT (opening angle ~ 2m/pT)?"""
import json, numpy as np, upsfit
d = dict(np.load('ups.npz'))
base = d['HLT_Dimuon8_Upsilon_Barrel'] & (abs(d['y']) < 1.2) & d['soft'] & (d['dzmax'] < 0.1) & (d['isoabs'] < 4)
SH = json.load(open('ups_results.json'))['shape']; m, pt, iso = d['m'], d['pt'], d['isoabs']
rows = []
for lo, hi in zip([8, 9, 10, 11.5, 13, 15, 18, 22], [9, 10, 11.5, 13, 15, 18, 22, 28]):
    c = base & (pt >= lo) & (pt < hi); out = []
    for s in (c & (iso <= 0), c & (iso > 0)):
        q = upsfit.fit(m[s], shape=SH); v = q['v']; out.append(np.array([v['n1'], v['n1'] * v['r21'], v['n1'] * v['r31']]))
    f = out[1] / (out[0] + out[1]); rows.append(dict(pt=float(pt[c].mean()), f1S=f[0], f2S=f[1], f3S=f[2]))
    print('pT %.1f  P(iso>0): 1S %.4f  2S %.4f  3S %.4f' % (rows[-1]['pt'], *f))
x = np.log([r['pt'] for r in rows])
for k in ('f1S', 'f2S', 'f3S'):
    y = np.log([r[k] for r in rows]); print(k, 'dln f/dln pT = %.3f' % np.polyfit(x, y, 1)[0])
json.dump(rows, open('ups4_results.json', 'w'), indent=1)
