import numpy as np, sys, json, time
from fitlib import *
src = sys.argv[1] if len(sys.argv) > 1 else 'red_cache.npz'
d = np.load(src); m = d['m']; pt = d['pt']; nd = d['PV_ndof']; N = ntrk(nd)
print('events', len(m))
h = hist(m); r = shape_fit(h)
print('CANDLE incl: N', r['N'].round(0), 'mass1S', M1S*r['k'], 'sigma', r['s'], 'shape', np.round(r['sh'], 3), 'chi2', r['chi2'], r['ndf'], r['valid'])
SL = [(8, 9), (9, 11), (11, 15), (15, 20), (20, 50), (30, 50), (8, 50)]
out = {}
for lo, hi in SL:
    s = (pt >= lo) & (pt < hi)
    hs = hist(m[s]); rs = shape_fit(hs); sh = rs['sh']
    q = np.quantile(nd[s], np.linspace(0, 1, 13)); q[-1] += 1
    b = np.clip(np.searchsorted(q, nd[s], side='right')-1, 0, 11)
    pts = []
    for i in range(12):
        mm = m[s][b == i]; x = N[s][b == i].mean()
        row = [x]
        for tag, kw in (('nom', {}), ('cubic', dict(cubic=True)), ('poly', dict(kind='poly', cubic=True)), ('rng', dict(rng=(8.9, 11.1))), ('free', dict(free_shape=True))):
            f = fit(hist(mm), sh, s0=rs['s'], k0=rs['k'], **kw); R = ratios(f)
            row += [R['R21'][0], R['R21'][1], R['R31'][0], R['R31'][1], f['chi2']/f['ndf']]
        pts.append(row)
    P = np.array(pts); out[f'{lo}-{hi}'] = P.tolist()
    print(f'pT {lo}-{hi}: n={s.sum()} shape {np.round(sh,2)} sig {rs["s"]:.4f} chi2 {rs["chi2"]:.0f}/{rs["ndf"]}  N range {P[0,0]:.1f}-{P[-1,0]:.1f}')
    for j, tag in enumerate(['nom', 'cubic', 'poly3', 'range8.9-11.1', 'freeshape']):
        c = 1+5*j
        a21, ea, b21, eb, c21 = linfit(P[:, 0], P[:, c], P[:, c+1]); a31, ea3, b31, eb3, c31 = linfit(P[:, 0], P[:, c+2], P[:, c+3])
        print(f'   {tag:14s} a21 {a21:.3f} b21 {1e3*b21:.2f}+-{1e3*eb:.2f} chi2 {c21:.0f} | a31 {a31:.3f} b31 {1e3*b31:.2f}+-{1e3*eb3:.2f} chi2 {c31:.0f} | last/first R21 {P[-1,c]/P[0,c]:.3f} R31 {P[-1,c+2]/P[0,c+2]:.3f} | fitchi2/ndf max {P[:,c+4].max():.2f}', flush=True)
json.dump(out, open(src.replace('.npz', '')+'_m2.json', 'w'))
