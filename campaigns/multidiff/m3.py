"""M3 (mean activity per state vs pT), the per-topology means of M4, and M5 (mean pT per state vs activity).
Nominal (fixed before running): five mass intervals (low sideband 8.70-9.00, three peak windows of +-0.12 GeV, high sideband 10.70-11.30), signal-fraction
matrix from the three-peak fit of the same selection, background mean linear in mass between the sidebands.
Variations: cubic background in the fit; narrower peak windows; other sidebands; sixth interval (9.66-9.84 valley, least squares); Run G/H; pileup halves.
Null tests: PV_npvs as the variable (differences must vanish), the activity permuted among events, two random halves."""
import csv, json, numpy as np, md
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
d = md.load(); n = len(d['m']); rng = np.random.default_rng(7)
d['ntrk'] = md.ntrk(d['PV_ndof']).astype(np.float32); d['npvs'] = d['PV_npvs'].astype(np.float32)
med = np.median(d['PV_npvs']); half = rng.random(n) < 0.5
VARS = ['PV_ndof', 'ntrk', 'npvs', 'pt']
def one(mask, label, rows, extra=None, do_var=True):
    o = md.unfold_means(d, mask, VARS)
    alt = {}
    if do_var:
        alt['cubic_bkg'] = md.unfold_means(d, mask, VARS, cubic=True); alt['narrow_windows'] = md.unfold_means(d, mask, VARS, intervals='narrow')
        alt['other_sidebands'] = md.unfold_means(d, mask, VARS, intervals='sidebands2'); alt['with_valley'] = md.unfold_means(d, mask, VARS, intervals='with_valley')
        for nm, s in (('Run2016G', ~d['isH']), ('Run2016H', d['isH']), ('lowPU', d['PV_npvs'] <= med), ('highPU', d['PV_npvs'] > med), ('randA', half), ('randB', ~half)):
            alt[nm] = md.unfold_means(d, mask & s, VARS)
        alt['permuted'] = md.unfold_means(d, mask, VARS, perm=rng.permutation(int(mask.sum())))
    for v in VARS:
        if v == 'pt': continue
        u, C = o[v]['mu'], o[v]['cov']; D = md.diffs(o[v])
        r = dict(label=label, variable={'PV_ndof': 'PV_ndof', 'ntrk': 'N_trk_approx', 'npvs': 'PV_npvs (null)'}[v], n_events=int(mask.sum()), pt_mean=float(d['pt'][mask].mean()),
                 mean_1S=u[0], err_1S=np.sqrt(C[0, 0]), mean_2S=u[1], err_2S=np.sqrt(C[1, 1]), mean_3S=u[2], err_3S=np.sqrt(C[2, 2]), mean_bkg_lo=u[3], mean_bkg_hi=u[4],
                 d12=D[0][0], d12_stat=D[0][1], d13=D[1][0], d13_stat=D[1][1], d23=D[2][0], d23_stat=D[2][1])
        if extra: r.update(extra)
        if do_var:
            for k, nm in enumerate(('d12', 'd13', 'd23')):
                r[nm + '_sys'] = max(abs(md.diffs(alt[a][v])[k][0] - D[k][0]) for a in ('cubic_bkg', 'narrow_windows', 'other_sidebands', 'with_valley'))
                for a in ('Run2016G', 'Run2016H', 'lowPU', 'highPU', 'permuted'): r[f'{nm}_{a}'] = md.diffs(alt[a][v])[k][0]
                r[f'{nm}_highPU_minus_lowPU'] = md.diffs(alt['highPU'][v])[k][0] - md.diffs(alt['lowPU'][v])[k][0]; r[f'{nm}_highPU_minus_lowPU_err'] = float(np.hypot(md.diffs(alt['highPU'][v])[k][1], md.diffs(alt['lowPU'][v])[k][1]))
                r[f'{nm}_randA_minus_randB'] = md.diffs(alt['randA'][v])[k][0] - md.diffs(alt['randB'][v])[k][0]; r[f'{nm}_rand_err'] = float(np.hypot(md.diffs(alt['randA'][v])[k][1], md.diffs(alt['randB'][v])[k][1]))
                r[f'{nm}_permuted_err'] = md.diffs(alt['permuted'][v])[k][1]
            r['valley_chi2_1dof'] = alt['with_valley'][v]['chi2']
        rows.append(r)
    return o
def write(path, rows):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, keys); w.writeheader(); [w.writerow({k: (round(v, 4) if isinstance(v, (float, np.floating)) else v) for k, v in r.items()}) for r in rows]
# ---------- M3: versus pT
rows = []
bins = [('incl', 8, 50)] + [('nom', md.PT_EDGES[i], md.PT_EDGES[i + 1]) for i in range(5)] + [('fine', md.PT_FINE[i], md.PT_FINE[i + 1]) for i in range(10)]
for tag, lo, hi in bins:
    one((d['pt'] >= lo) & (d['pt'] < hi), f'pT {lo:g}-{hi:g}', rows, extra=dict(binning=tag, pt_lo=lo, pt_hi=hi)); print('M3', tag, lo, hi, flush=True)
write('tables/M3_mean_activity_per_state.csv', rows)
print('\nM3: mean approx N_trk per state (detector level)')
for r in rows:
    if r['variable'] == 'N_trk_approx' and r['binning'] != 'fine':
        print('%-11s 1S %.2f+-%.2f 2S %.2f+-%.2f 3S %.2f+-%.2f | 1S-2S %.2f+-%.2f(sys %.2f) 1S-3S %.2f+-%.2f(sys %.2f) 2S-3S %.2f+-%.2f(sys %.2f) | hiPU-loPU d12 %+.2f+-%.2f d13 %+.2f+-%.2f | rand d12 %+.2f+-%.2f d13 %+.2f+-%.2f | perm d12 %+.2f d13 %+.2f | valley chi2 %.1f' % (
            r['label'], r['mean_1S'], r['err_1S'], r['mean_2S'], r['err_2S'], r['mean_3S'], r['err_3S'], r['d12'], r['d12_stat'], r['d12_sys'], r['d13'], r['d13_stat'], r['d13_sys'], r['d23'], r['d23_stat'], r['d23_sys'],
            r['d12_highPU_minus_lowPU'], r['d12_highPU_minus_lowPU_err'], r['d13_highPU_minus_lowPU'], r['d13_highPU_minus_lowPU_err'], r['d12_randA_minus_randB'], r['d12_rand_err'], r['d13_randA_minus_randB'], r['d13_rand_err'], r['d12_permuted'], r['d13_permuted'], r['valley_chi2_1dof']))
print('null variable PV_npvs:')
for r in rows:
    if r['variable'].startswith('PV_npvs') and r['binning'] != 'fine': print('  %-11s d12 %+.3f+-%.3f d13 %+.3f+-%.3f d23 %+.3f+-%.3f' % (r['label'], r['d12'], r['d12_stat'], r['d13'], r['d13_stat'], r['d23'], r['d23_stat']))
M3rows = rows
# ---------- M4 part: means per topology class
rows = []
for cname, key, names in (('sphericity', 'scls', md.SNAMES), ('Upsilon-as-one-object sphericity', 'ucls', md.SNAMES), ('jets', 'jcls', md.JNAMES), ('recoil-only sphericity', 'rcls', md.SNAMES)):
    for c in range(len(names)):
        for tag, lo, hi in [('incl', 8, 50)] + [('nom', md.PT_EDGES[i], md.PT_EDGES[i + 1]) for i in range(5)]:
            mask = (d[key] == c) & (d['pt'] >= lo) & (d['pt'] < hi)
            one(mask, f'{names[c]} pT {lo:g}-{hi:g}', rows, extra=dict(classifier=cname, cls=names[c], binning=tag, pt_lo=lo, pt_hi=hi), do_var=(tag == 'incl' or cname != 'recoil-only sphericity'))
    print('M4 means', cname, flush=True)
write('tables/M4_mean_activity_per_state_by_topology.csv', rows)
print('\nM4: mean approx N_trk per state by topology class')
for r in rows:
    if r['variable'] == 'N_trk_approx':
        print('%-48s 1S %.2f 2S %.2f 3S %.2f | 1S-2S %+.2f+-%.2f(sys %.2f) 1S-3S %+.2f+-%.2f(sys %.2f) 2S-3S %+.2f+-%.2f' % (r['label'], r['mean_1S'], r['mean_2S'], r['mean_3S'], r['d12'], r['d12_stat'], r.get('d12_sys', np.nan), r['d13'], r['d13_stat'], r.get('d13_sys', np.nan), r['d23'], r['d23_stat']))
M4rows = rows
# ---------- M5: mean pT per state versus activity
AE = md.qedges(d['PV_ndof'], 12); ia = np.clip(np.searchsorted(AE, d['PV_ndof'], side='right') - 1, 0, 11)
rows = []; alls = {}
for cut, lab in ((50, 'pT 8-50'), (30, 'pT 8-30')):
    for j in range(12):
        mask = (ia == j) & (d['pt'] < cut)
        o = md.unfold_means(d, mask, ['pt']); alt = {a: md.unfold_means(d, mask, ['pt'], **kw) for a, kw in (('cubic_bkg', dict(cubic=True)), ('narrow_windows', dict(intervals='narrow')), ('other_sidebands', dict(intervals='sidebands2')), ('with_valley', dict(intervals='with_valley')), ('free_shape', dict(free_shape=True)))}
        halves = {a: md.unfold_means(d, mask & s, ['pt']) for a, s in (('Run2016G', ~d['isH']), ('Run2016H', d['isH']), ('lowPU', d['PV_npvs'] <= med), ('highPU', d['PV_npvs'] > med), ('randA', half), ('randB', ~half))}
        u, C = o['pt']['mu'], o['pt']['cov']; D = md.diffs(o['pt']); pk = mask & (abs(d['m'] - 9.45) < 0.13)
        r = dict(range=lab, ndof_lo=max(AE[j], 0), ndof_hi=min(AE[j + 1], 400), ndof_mean=float(d['PV_ndof'][pk].mean()), ntrk_approx_mean=float(d['ntrk'][pk].mean()),
                 meanpt_1S=u[0], err_1S=np.sqrt(C[0, 0]), meanpt_2S=u[1], err_2S=np.sqrt(C[1, 1]), meanpt_3S=u[2], err_3S=np.sqrt(C[2, 2]), meanpt_bkg_lo=u[3], meanpt_bkg_hi=u[4],
                 d21=-D[0][0], d21_stat=D[0][1], d31=-D[1][0], d31_stat=D[1][1], d32=-D[2][0], d32_stat=D[2][1])
        for k in range(3):
            r[f'sys_{k + 1}S'] = max(abs(alt[a]['pt']['mu'][k] - u[k]) for a in alt)
            for a in halves: r[f'meanpt_{k + 1}S_{a}'] = halves[a]['pt']['mu'][k]
        r['d31_randA_minus_randB'] = -(md.diffs(halves['randA']['pt'])[1][0] - md.diffs(halves['randB']['pt'])[1][0]); r['d31_rand_err'] = float(np.hypot(md.diffs(halves['randA']['pt'])[1][1], md.diffs(halves['randB']['pt'])[1][1]))
        r['d31_sys'] = max(abs(-md.diffs(alt[a]['pt'])[1][0] - r['d31']) for a in alt); r['d21_sys'] = max(abs(-md.diffs(alt[a]['pt'])[0][0] - r['d21']) for a in alt)
        rows.append(r)
write('tables/M5_mean_pt_per_state.csv', rows)
print('\nM5: mean pT per state vs activity (pT 8-50)')
for r in rows:
    print('%s ntrk %.1f: 1S %.3f+-%.3f(sys %.3f) 2S %.3f+-%.3f(%.3f) 3S %.3f+-%.3f(%.3f) | 2S-1S %+.3f+-%.3f 3S-1S %+.3f+-%.3f(sys %.3f) | rand d31 %+.3f+-%.3f | G/H 1S %.3f/%.3f lo/hiPU %.3f/%.3f' % (r['range'], r['ntrk_approx_mean'], r['meanpt_1S'], r['err_1S'], r['sys_1S'], r['meanpt_2S'], r['err_2S'], r['sys_2S'], r['meanpt_3S'], r['err_3S'], r['sys_3S'],
          r['d21'], r['d21_stat'], r['d31'], r['d31_stat'], r['d31_sys'], r['d31_randA_minus_randB'], r['d31_rand_err'], r['meanpt_1S_Run2016G'], r['meanpt_1S_Run2016H'], r['meanpt_1S_lowPU'], r['meanpt_1S_highPU']))
lf = []
for lab in ('pT 8-50', 'pT 8-30'):
    rr = [r for r in rows if r['range'] == lab]; x = [r['ntrk_approx_mean'] for r in rr]
    for k, nm in (('meanpt_1S', 'err_1S'), ('meanpt_2S', 'err_2S'), ('meanpt_3S', 'err_3S'), ('d21', 'd21_stat'), ('d31', 'd31_stat'), ('d32', 'd32_stat')):
        q = md.linfit(x, [r[k] for r in rr], [r[nm] for r in rr]); lf.append(dict(range=lab, quantity=k, intercept=q['a'], intercept_err=q['ea'], slope_GeV_per_track=q['b'], slope_err=q['eb'], chi2=q['chi2'], ndf=q['ndf']))
        print(lab, k, 'slope %.5f+-%.5f GeV/track  icpt %.3f  chi2 %.1f/%d' % (q['b'], q['eb'], q['a'], q['chi2'], q['ndf']))
write('tables/M5_mean_pt_linear_fits.csv', lf)
# ---------- plots
fig, ax = plt.subplots(1, 3, figsize=(18, 5.3))
rr = [r for r in M3rows if r['variable'] == 'N_trk_approx' and r['binning'] == 'fine']; x = [r['pt_mean'] for r in rr]
for k, c, lab in (('mean_1S', 'k', 'Y(1S)'), ('mean_2S', 'C0', 'Y(2S)'), ('mean_3S', 'C3', 'Y(3S)')): ax[0].errorbar(x, [r[k] for r in rr], [r['err' + k[4:]] for r in rr], fmt='o-', color=c, ms=3, label=lab)
ax[0].plot(x, [r['mean_bkg_lo'] for r in rr], 'g:', label='background (low sideband)'); ax[0].set_xlabel('Upsilon pT [GeV]'); ax[0].set_ylabel('mean approx. N_trk (detector level)'); ax[0].legend(); ax[0].set_title('M3: mean activity per state')
for k, c, lab in (('d12', 'C0', '1S - 2S'), ('d13', 'C3', '1S - 3S'), ('d23', 'C2', '2S - 3S')):
    ax[1].errorbar(x, [r[k] for r in rr], [np.hypot(r[k + '_stat'], r[k + '_sys']) for r in rr], fmt='o-', color=c, ms=3, label=lab)
ax[1].axhline(0, color='gray', lw=.8); ax[1].set_xlabel('Upsilon pT [GeV]'); ax[1].set_ylabel('difference of mean approx. N_trk'); ax[1].legend(); ax[1].set_title('M3: differences (stat + model sys)')
rr = [r for r in rows if r['range'] == 'pT 8-50']; x = [r['ntrk_approx_mean'] for r in rr]
for k, c, lab in (('1S', 'k', 'Y(1S)'), ('2S', 'C0', 'Y(2S)'), ('3S', 'C3', 'Y(3S)')): ax[2].errorbar(x, [r['meanpt_' + k] for r in rr], [np.hypot(r['err_' + k], r['sys_' + k]) for r in rr], fmt='o-', color=c, ms=3, label=lab)
ax[2].set_xlabel('approx. N_trk'); ax[2].set_ylabel('<pT> [GeV], 8 < pT < 50 GeV'); ax[2].legend(); ax[2].set_title('M5: mean pT per state (truncated at the trigger threshold)')
plt.tight_layout(); plt.savefig('plots/M3_M5_means.png', dpi=110)
