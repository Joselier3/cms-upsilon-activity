import numpy as np, dz
d = dz.load(['m','pt','PV_ndof','PV_npvs','PV_npvsGood','dz1','dz2','PV_z','opvz','nOtherPV','PV_score','mu1_pt','mu2_pt'])
print('|opvz0 - PV_z| quantiles', np.quantile(np.abs(d['opvz'][:, 0] - d['PV_z']), [.01, .1, .5, .9]))
print('|opvz1 - PV_z| quantiles', np.quantile(np.abs(d['opvz'][:, 1] - d['PV_z']), [.01, .1, .5, .9]))
f = (d['dzmax'] >= 0.1) & (d['ddz'] < 0.1); p = d['dzmax'] < 0.1
print('PV_score quantiles pass', np.quantile(d['PV_score'][p], [.1, .5, .9]), 'fail', np.quantile(d['PV_score'][f], [.1, .5, .9]))
s2 = d['mu1_pt'].astype(float)**2 + d['mu2_pt'].astype(float)**2
print('mu pt2 sum median pass', np.median(s2[p]), 'fail', np.median(s2[f]))
print('frac of pass with PV_score < s2 :', (d['PV_score'][p] < 0.98 * s2[p]).mean(), ' ratio score/s2 quantiles pass', np.quantile(d['PV_score'][p] / s2[p], [.01, .1, .5, .9]))
print('fail: PV_score/s2 quantiles', np.quantile(d['PV_score'][f] / s2[f], [.01, .1, .5, .9]), ' frac fail with score < s2: %.3f' % (d['PV_score'][f] < s2[f]).mean())
for lo, hi in ((8, 9), (11, 15), (20, 50)):
    s = (d['pt'] >= lo) & (d['pt'] < hi) & (abs(d['m'] - 9.45) < 0.13)
    print(lo, hi, 'window pass frac by npvs:', [(a, round(float((d['dzmax'][s & (d['PV_npvs'] >= a) & (d['PV_npvs'] < b)] < 0.1).mean()), 3)) for a, b in ((0, 9), (9, 11), (11, 13), (13, 16), (16, 20), (20, 25), (25, 30), (30, 99))])
print('npvsGood vs npvs', np.mean(d['PV_npvsGood']), np.mean(d['PV_npvs']))
