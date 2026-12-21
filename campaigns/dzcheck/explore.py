import numpy as np, dz
d = dz.load(['m','pt','PV_ndof','PV_npvs','dz1','dz2','PV_z','opvz','nOtherPV','isH'])
n = len(d['m']); print('rows', n, 'pass 0.1', (d['dzmax'] < 0.1).mean())
pk = abs(d['m'] - 9.45) < 0.13
for c in dz.CUTS: print('cut', c, 'frac all %.4f  1S window %.4f' % ((d['dzmax'] < c).mean(), (d['dzmax'][pk] < c).mean()))
print('ddz<0.1: %.4f ; among fail %.4f ; ddz<0.03 among pass %.4f among fail %.4f' % ((d['ddz'] < 0.1).mean(), (d['ddz'][d['dzmax'] >= 0.1] < 0.1).mean(), (d['ddz'][d['dzmax'] < 0.1] < 0.03).mean(), (d['ddz'][d['dzmax'] >= 0.1] < 0.03).mean()))
print('dzmax quantiles pass', np.quantile(d['dzmax'][d['dzmax'] < 0.1], [.5, .9, .99]), ' ddz quantiles all', np.quantile(d['ddz'], [.5, .8, .9, .95, .99]))
h, e = np.histogram(d['dzmax'], [0, .005, .01, .02, .03, .05, .1, .2, .5, 1, 2, 5, 10, 30]); print('dzmax hist', list(zip(e[1:], h)))
# does the muon z match one of the stored other PVs?
f = (d['dzmax'] >= 0.1) & (d['ddz'] < 0.1); zmu = d['PV_z'] + 0.5 * (d['dz1'] + d['dz2'])
dm = np.min(np.abs(d['opvz'] - zmu[:, None]), axis=1)
print('fail & pair-consistent: fraction with a stored OtherPV within 0.1 cm of the dimuon z: %.3f (nOtherPV mean %.2f); any of 3 stored' % ((dm[f] < 0.1).mean(), d['nOtherPV'][f].mean()))
for j in range(3): print('  matches OtherPV[%d]: %.3f' % (j, (np.abs(d['opvz'][f, j] - zmu[f]) < 0.1).mean()))
print('npvs quantiles', np.quantile(d['PV_npvs'], [.02, .05, .1, .25, .5, .75, .9]), 'frac npvs<=10 %.4f <=8 %.4f <=12 %.4f' % ((d['PV_npvs'] <= 10).mean(), (d['PV_npvs'] <= 8).mean(), (d['PV_npvs'] <= 12).mean()))
print('sign of dz1*dz2 >0 among fail', ((d['dz1'] * d['dz2']) > 0)[d['dzmax'] >= 0.1].mean())
print('mean PV_ndof pass %.1f fail %.1f (1S window)' % (d['PV_ndof'][pk & (d['dzmax'] < 0.1)].mean(), d['PV_ndof'][pk & (d['dzmax'] >= 0.1)].mean()))
