"""M4 addendum: how much of the class double ratio at 'fixed' activity is residual multiplicity inside the six activity bins?
For every (fine pT, activity) cell: dN = <N_trk>(class) - <N_trk>(reference class); expected ratio = 1 + (b/a) * dN with b/a the relative slope of the same
fine pT slice from M2 (linear fits). Same cell weights as the measured double ratio."""
import csv, numpy as np, md
res = {tuple(int(x) if x.isdigit() else x for x in k.split('|')): v for k, v in np.load('m4_res.npy', allow_pickle=True).item().items()}
ba = {}
for r in csv.DictReader(open('tables/M2_linear_fits.csv')):
    if r['binning'] == 'fine' and r['axis'] == 'N_trk_approx': ba[float(r['pt_lo']), r['ratio']] = float(r['b_over_a_1e3']) * 1e-3
FI = [(0, 1), (1, 3), (3, 5), (5, 7), (7, 10), (0, 10)]; rows = []
for cname, names in (('Upsilon-as-one-object sphericity', md.SNAMES), ('recoil-only sphericity', md.SNAMES), ('jets', md.JNAMES), ('sphericity', md.SNAMES)):
    for c in range(1, len(names)):
        N, D = res[cname, c, 'fine']['nominal'], res[cname, 0, 'fine']['nominal']
        for i0, i1 in FI:
            row = dict(classifier=cname, numerator=names[c], denominator=names[0], pt_lo=md.PT_FINE[i0], pt_hi=md.PT_FINE[i1])
            for r, R in (('r21', 'R21'), ('r31', 'R31'), ('r32', 'R32')):
                e = 'e' + r[1:]; x = N[r][i0:i1] / D[r][i0:i1]; s = x * np.hypot(N[e][i0:i1] / N[r][i0:i1], D[e][i0:i1] / D[r][i0:i1]); g = np.isfinite(x) & np.isfinite(s) & (s > 0) & (N['nev'][i0:i1] >= 8000) & (D['nev'][i0:i1] >= 8000); g &= np.where(g, s / np.where(g, x, 1), 1) < 0.3
                if g.sum() < 2: continue
                w = (N['nev'][i0:i1] * D['nev'][i0:i1] / (N['nev'][i0:i1] + D['nev'][i0:i1]))[g]; dN = (N['ntrk'][i0:i1] - D['ntrk'][i0:i1])[g]; dpt = (N['ptmean'][i0:i1] - D['ptmean'][i0:i1])[g]
                k = np.array([[ba[md.PT_FINE[i], R]] * 6 for i in range(i0, i1)])[g]
                mu = (w * x[g]).sum() / w.sum(); er = np.sqrt((w**2 * s[g]**2).sum()) / w.sum(); exp = (w * (1 + k * dN)).sum() / w.sum()
                row.update({'DR_' + R: mu, 'DR_' + R + '_stat': er, 'expected_from_residual_multiplicity_' + R: exp, 'DR_corrected_' + R: mu / exp})
                row['mean_dN_trk'] = float((w * dN).sum() / w.sum()); row['mean_dpT_GeV'] = float((w * dpt).sum() / w.sum())
            rows.append(row)
            if (i0, i1) == (0, 10) or cname.startswith('Upsilon'): print('%-34s %-22s pT %2g-%-2g dN %+.2f dpT %+.3f | R21 %.4f+-%.4f exp %.4f -> %.4f | R31 %.4f+-%.4f exp %.4f -> %.4f | R32 %.4f+-%.4f exp %.4f -> %.4f' % (cname, names[c][:22], row['pt_lo'], row['pt_hi'], row.get('mean_dN_trk', np.nan), row.get('mean_dpT_GeV', np.nan),
                  *[row.get(k, np.nan) for R in ('R21', 'R31', 'R32') for k in ('DR_' + R, 'DR_' + R + '_stat', 'expected_from_residual_multiplicity_' + R, 'DR_corrected_' + R)]))
keys = list(dict.fromkeys(k for r in rows for k in r))
with open('tables/M4_topology_double_ratio_residual_multiplicity.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, keys); w.writeheader(); [w.writerow({k: (round(v, 5) if isinstance(v, (float, np.floating)) else v) for k, v in r.items()}) for r in rows]
