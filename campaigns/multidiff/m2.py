"""M2: R21, R31, R32 versus activity in Upsilon pT slices, |y|<1.2, with linear fits R = a + b N.
Nominal (fixed before running): HLT_Dimuon8_Upsilon_Barrel, soft-ID muons with |dz|<0.1 cm, 8.7<m<11.3 GeV; 12 equal-population PV_ndof bins defined on
the whole 8<pT<50 sample and used unchanged in every slice; one three-peak fit per cell with the tail shape fixed from the free-shape fit of the pT slice,
width and scale free, exp(quadratic) background; x = mean of the mapped N_trk (and of PV_ndof) of events in the Upsilon(1S) window of the cell.
Variations: cubic background; fit range 8.9-11.1; free signal shape per cell; Run2016G / Run2016H; low / high PV_npvs half.
Null tests: two random halves; PV_ndof permuted among events inside each pT slice (slope must vanish)."""
import json, csv, numpy as np, md
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
d = md.load(); n = len(d['m']); rng = np.random.default_rng(20261220)
AE = md.qedges(d['PV_ndof'], 12); print('ndof edges', np.round(AE, 1))
med = np.median(d['PV_npvs']); half = rng.random(n) < 0.5
VARS = {'nominal': (None, {}), 'cubic_bkg': (None, dict(cubic=True)), 'range_8.9_11.1': (None, dict(rng=(8.9, 11.1))), 'free_shape': (None, dict(free_shape=True)),
        'Run2016G': (~d['isH'], {}), 'Run2016H': (d['isH'], {}), 'lowPU': (d['PV_npvs'] <= med, {}), 'highPU': (d['PV_npvs'] > med, {}), 'randA': (half, {}), 'randB': (~half, {})}
res = {}
for tag, pte in (('nom', md.PT_EDGES), ('fine', md.PT_FINE)):
    for v, (mask, kw) in VARS.items():
        if tag == 'fine' and v not in ('nominal', 'cubic_bkg', 'free_shape'): continue
        res[tag, v] = md.scan(d, pte, AE, mask=mask, **kw); print(tag, v, 'done', flush=True)
# permuted-activity null: shuffle PV_ndof within each pT slice
dp = dict(d); ip = np.digitize(d['pt'], md.PT_EDGES); nd = d['PV_ndof'].copy()
for i in np.unique(ip):
    s = np.where(ip == i)[0]; nd[s] = nd[rng.permutation(s)]
dp['PV_ndof'] = nd; res['nom', 'permuted'] = md.scan(dp, md.PT_EDGES, AE)
np.save('m2_res.npy', {f'{a}|{b}': v for (a, b), v in res.items()}, allow_pickle=True)
MODEL = ('cubic_bkg', 'range_8.9_11.1', 'free_shape')
# ---- binned table
with open('tables/M2_ratios_binned.csv', 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['binning', 'pt_lo', 'pt_hi', 'pt_mean', 'ndof_lo', 'ndof_hi', 'ndof_mean', 'ntrk_approx_mean', 'N_Y1S', 'R21', 'R21_stat', 'R21_sys', 'R31', 'R31_stat', 'R31_sys', 'R32', 'R32_stat', 'R32_sys', 'fit_chi2', 'fit_ndf'])
    for tag, pte in (('nom', md.PT_EDGES), ('fine', md.PT_FINE)):
        R = res[tag, 'nominal']
        for i in range(len(pte) - 1):
            for j in range(12):
                if not np.isfinite(R['r21'][i, j]): continue
                sy = [np.nanmax([abs(res[tag, v][r][i, j] - R[r][i, j]) for v in MODEL if (tag, v) in res]) for r in ('r21', 'r31', 'r32')]
                w.writerow([tag, pte[i], pte[i + 1], round(R['ptmean'][i, j], 2), round(max(AE[j], 0), 1), round(min(AE[j + 1], 400), 1), round(R['ndof'][i, j], 2), round(R['ntrk'][i, j], 2), round(R['n1'][i, j]),
                            *[round(x, 5) for x in (R['r21'][i, j], R['e21'][i, j], sy[0], R['r31'][i, j], R['e31'][i, j], sy[1], R['r32'][i, j], R['e32'][i, j], sy[2])], round(R['chi2'][i, j], 1), int(R['ndf'][i, j])])
# ---- linear fits
rows = []
for tag, pte in (('nom', md.PT_EDGES), ('fine', md.PT_FINE)):
    for i in range(len(pte) - 1):
        for axis in ('ntrk', 'ndof'):
            S = {v: md.slopes(res[tag, v], i, axis) for (t, v) in res if t == tag}
            for r in ('r21', 'r31', 'r32'):
                q = S['nominal'][r]
                if q is None: continue
                row = dict(binning=tag, pt_lo=pte[i], pt_hi=pte[i + 1], ratio='R' + r[1:], axis='N_trk_approx' if axis == 'ntrk' else 'PV_ndof', a=q['a'], a_stat=q['ea'],
                           b_1e3=1e3 * q['b'], b_1e3_stat=1e3 * q['eb'], chi2=q['chi2'], ndf=q['ndf'], b_over_a_1e3=1e3 * q['b'] / q['a'],
                           x_min=float(np.nanmin(res[tag, 'nominal'][axis][i])), x_max=float(np.nanmax(res[tag, 'nominal'][axis][i])))
                row['a_sys_model'] = max(abs(S[v][r]['a'] - q['a']) for v in MODEL if v in S); row['b_1e3_sys_model'] = 1e3 * max(abs(S[v][r]['b'] - q['b']) for v in MODEL if v in S)
                # a stat-scaled error when the straight line is a poor description
                row['b_1e3_stat_scaled'] = row['b_1e3_stat'] * max(1, np.sqrt(q['chi2'] / q['ndf']))
                for v in S:
                    if v != 'nominal' and S[v][r] is not None: row['b_1e3_' + v] = 1e3 * S[v][r]['b']; row['b_1e3_err_' + v] = 1e3 * S[v][r]['eb']
                rows.append(row)
keys = list(dict.fromkeys(k for r in rows for k in r))
with open('tables/M2_linear_fits.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, keys); w.writeheader(); [w.writerow({k: (round(v, 5) if isinstance(v, float) else v) for k, v in r.items()}) for r in rows]
print('\nLinear fits vs N_trk(approx), nominal slices  [b in 1e-3 per track]')
for r in rows:
    if r['binning'] == 'nom' and r['axis'] == 'N_trk_approx':
        print('pT %4g-%-4g %s  a %.4f+-%.4f(+-%.4f)  b %+.3f+-%.3f(sys %.3f)  chi2 %.1f/%d  b/a %+.2f | G %+.3f H %+.3f | loPU %+.3f hiPU %+.3f | randA %+.3f randB %+.3f | permuted %+.3f+-%.3f' % (
            r['pt_lo'], r['pt_hi'], r['ratio'], r['a'], r['a_stat'], r['a_sys_model'], r['b_1e3'], r['b_1e3_stat'], r['b_1e3_sys_model'], r['chi2'], r['ndf'], r['b_over_a_1e3'], r['b_1e3_Run2016G'], r['b_1e3_Run2016H'], r['b_1e3_lowPU'], r['b_1e3_highPU'], r['b_1e3_randA'], r['b_1e3_randB'], r['b_1e3_permuted'], r['b_1e3_err_permuted']))
print('\nfine slices, vs N_trk')
for r in rows:
    if r['binning'] == 'fine' and r['axis'] == 'N_trk_approx' and r['ratio'] != 'R32':
        print('pT %4g-%-4g %s  a %.4f+-%.4f  b %+.3f+-%.3f(sys %.3f)  chi2 %.1f/%d  b/a %+.2f' % (r['pt_lo'], r['pt_hi'], r['ratio'], r['a'], r['a_stat'], r['b_1e3'], r['b_1e3_stat'], r['b_1e3_sys_model'], r['chi2'], r['ndf'], r['b_over_a_1e3']))
# ---- plot
fig, ax = plt.subplots(1, 3, figsize=(18, 5.5)); R = res['nom', 'nominal']; col = plt.cm.viridis(np.linspace(0, .9, 5))
for k, (r, lab) in enumerate((('r21', 'Y(2S)/Y(1S)'), ('r31', 'Y(3S)/Y(1S)'), ('r32', 'Y(3S)/Y(2S)'))):
    for i in range(5):
        x = R['ntrk'][i]; ax[k].errorbar(x, R[r][i], R['e' + r[1:]][i], fmt='o', ms=3, color=col[i], label='%g < pT < %g GeV' % (md.PT_EDGES[i], md.PT_EDGES[i + 1]))
        q = md.slopes(R, i)[r]; ax[k].plot(x, q['a'] + q['b'] * x, '-', color=col[i], lw=1)
    ax[k].set_xlabel('approx. detector-level N_trk (pT>0.4 GeV, |eta|<2.4), from PV_ndof'); ax[k].set_ylabel(lab + ' yield ratio (not acceptance corrected)'); ax[k].grid(alpha=.3)
    sec = ax[k].secondary_xaxis('top', functions=(lambda t: (t - md.CFG['map_lin'][0]) / md.CFG['map_lin'][1], lambda u: md.CFG['map_lin'][0] + md.CFG['map_lin'][1] * u)); sec.set_xlabel('PV_ndof (linear map)')
ax[0].legend(fontsize=8); fig.suptitle('M2: CMS Open Data 2016G+H, 13 TeV, |y|<1.2, HLT_Dimuon8_Upsilon_Barrel; lines: weighted fits R = a + b N', y=1.0)
plt.tight_layout(); plt.savefig('plots/M2_ratios_vs_activity.png', dpi=110)
