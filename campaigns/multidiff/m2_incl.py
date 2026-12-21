"""M2 addendum: pT-inclusive (8-50 GeV) ratios in the 12 activity bins, for the comparison with the CMS 7 TeV pT>7 GeV first-to-last-bin change."""
import csv, numpy as np, md
d = md.load(); AE = md.qedges(d['PV_ndof'], 12); PT1 = np.array([8., 50.])
V = {'nominal': md.scan(d, PT1, AE), 'cubic_bkg': md.scan(d, PT1, AE, cubic=True), 'range': md.scan(d, PT1, AE, rng=(8.9, 11.1)), 'free_shape': md.scan(d, PT1, AE, free_shape=True)}
R = V['nominal']
with open('tables/M2_ratios_pt_inclusive.csv', 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['pt_lo', 'pt_hi', 'ndof_lo', 'ndof_hi', 'ndof_mean', 'ntrk_approx_mean', 'pt_mean', 'N_Y1S', 'R21', 'R21_stat', 'R21_sys', 'R31', 'R31_stat', 'R31_sys', 'R32', 'R32_stat', 'R32_sys'])
    for j in range(12):
        sy = [max(abs(V[v][r][0, j] - R[r][0, j]) for v in V) for r in ('r21', 'r31', 'r32')]
        w.writerow([8, 50, round(max(AE[j], 0), 1), round(min(AE[j + 1], 400), 1), round(R['ndof'][0, j], 2), round(R['ntrk'][0, j], 2), round(R['ptmean'][0, j], 2), round(R['n1'][0, j]), *[round(x, 5) for x in (R['r21'][0, j], R['e21'][0, j], sy[0], R['r31'][0, j], R['e31'][0, j], sy[1], R['r32'][0, j], R['e32'][0, j], sy[2])]])
for r, e in (('r21', 'e21'), ('r31', 'e31'), ('r32', 'e32')):
    x = R[r][0]; s = R[e][0]; lf = x[-1] / x[0]; var = [V[v][r][0, -1] / V[v][r][0, 0] for v in V]
    q = md.slopes(R, 0)[r]
    print(r, 'first %.4f+-%.4f (N %.1f) last %.4f+-%.4f (N %.1f) last/first %.4f+-%.4f (variants %s) | linear a %.4f b %.3f+-%.3f e-3/track chi2 %.0f/%d' % (x[0], s[0], R['ntrk'][0, 0], x[-1], s[-1], R['ntrk'][0, -1], lf, lf * np.hypot(s[0] / x[0], s[-1] / x[-1]), np.round(var, 4), q['a'], 1e3 * q['b'], 1e3 * q['eb'], q['chi2'], q['ndf']))
print('mean pT first/last bin', R['ptmean'][0, 0], R['ptmean'][0, -1])
