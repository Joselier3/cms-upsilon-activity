import numpy as np, json, csv, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from fitlib import linfit
C = json.load(open('red_cache_m2.json')); R = json.load(open('red_raw12_m2.json'))
prod = list(csv.DictReader(open('../tables/M2_ratios_binned.csv')))
fig, ax = plt.subplots(2, 2, figsize=(11, 8), sharex=True)
for j, (key, lo, hi) in enumerate((('8-9', 8., 9.), ('20-50', 20., 50.))):
    pr = [r for r in prod if r['binning'] == 'nom' and float(r['pt_lo']) == lo and float(r['pt_hi']) == hi]
    for i, (rn, c) in enumerate((('R21', 1), ('R31', 3))):
        a = ax[i, j]; P = np.array(C[key]); Q = np.array(R[key])
        a.errorbar([float(r['ntrk_approx_mean']) for r in pr], [float(r[rn]) for r in pr], [float(r[rn+'_stat']) for r in pr], fmt='s', mfc='none', color='#888', label='producer table (full cache)')
        a.errorbar(P[:, 0], P[:, c], P[:, c+1], fmt='o', ms=4, color='#1f5fa8', label='verifier fit, same cache (38 files)')
        a.errorbar(Q[:, 0]+0.8, Q[:, c], Q[:, c+1], fmt='^', ms=4, color='#c4502e', label='verifier own raw skim (12 files, 24%), shifted +0.8')
        for PP, col in ((P, '#1f5fa8'), (Q, '#c4502e')):
            A, _, B, eB, chi = linfit(PP[:, 0], PP[:, c], PP[:, c+1]); xx = np.array([10, 95]); a.plot(xx, A+B*xx, color=col, lw=1)
            a.text(0.97, 0.95-0.07*(col == '#c4502e'), f'b = {1e3*B:.2f} $\\pm$ {1e3*eB:.2f} (chi2 {chi:.0f}/10)', transform=a.transAxes, ha='right', va='top', color=col, fontsize=9)
        a.set_ylabel(('Y(2S)/Y(1S)' if rn == 'R21' else 'Y(3S)/Y(1S)')+' raw yield ratio'); a.set_title(f'{key} GeV' if i == 0 else '', fontsize=10)
        if i == 1: a.set_xlabel('approx. N_trk (from PV_ndof)')
ax[0, 0].legend(fontsize=8, loc='lower left'); fig.tight_layout(); fig.savefig('plots/V_M2_slopes.png', dpi=130); plt.close(fig)
# M3
pc = [8.5, 10, 13, 17.5, 28]
prod12 = [2.52, 2.35, 1.92, 1.22, 0.58]; prod13 = [4.44, 4.35, 3.43, 2.32, 1.19]
y12 = [(2.46, .12), (2.32, .08), (1.91, .05), (1.19, .06), (0.53, .06)]; y13 = [(4.32, .17), (4.32, .11), (3.37, .07), (2.28, .07), (1.14, .07)]
s12 = [(2.43, .09), (2.31, .06), (1.88, .04), (1.18, .05), (0.56, .05)]; s13 = [(4.34, .15), (4.20, .10), (3.38, .06), (2.27, .06), (1.16, .06)]
r12 = [(2.40, .19), (2.30, .13), (1.84, .09), (1.17, .10), (0.45, .10)]; r13 = [(4.34, .32), (4.40, .21), (3.32, .13), (2.23, .12), (1.24, .12)]
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
for a, pr, yy, ss, rr, t in ((ax[0], prod12, y12, s12, r12, '<N_trk>(1S) - <N_trk>(2S)'), (ax[1], prod13, y13, s13, r13, '<N_trk>(1S) - <N_trk>(3S)')):
    a.plot(pc, pr, 's', mfc='none', color='#888', ms=9, label='producer (five-interval matrix)')
    a.errorbar(np.array(pc)*0.98, [v[0] for v in yy], [v[1] for v in yy], fmt='o', color='#1f5fa8', ms=4, label='verifier: fitted yields in 24 activity bins (no sideband model)')
    a.errorbar(np.array(pc)*1.02, [v[0] for v in ss], [v[1] for v in ss], fmt='D', color='#2a8a57', ms=4, label='verifier: interval matrix, own code')
    a.errorbar(np.array(pc)*1.05, [v[0] for v in rr], [v[1] for v in rr], fmt='^', color='#c4502e', ms=4, label='verifier: own raw skim (12 files, 24%)')
    a.set_xscale('log'); a.minorticks_off(); a.set_xticks(pc); a.set_xticklabels(['8-9', '9-11', '11-15', '15-20', '20-50']); a.set_xlabel('Upsilon pT slice [GeV]'); a.set_ylabel(t+' [tracks]'); a.axhline(0, color='k', lw=0.5)
ax[0].legend(fontsize=7.5); fig.tight_layout(); fig.savefig('plots/V_M3_differences.png', dpi=130); plt.close(fig)
# M4
fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
a = ax[0]; pcs = [8.5, 10, 13, 17.5, 28]
a.errorbar(pcs, [-2.71, -2.44, -2.02, -1.12, -0.13], [.31, .20, .13, .13, .11], fmt='s', mfc='none', color='#888', ms=9, label='producer, jet-like (muon-free proxy)')
a.errorbar(np.array(pcs)*1.02, [-2.79, -2.52, -2.05, -1.10, -0.13], [.29, .19, .12, .12, .11], fmt='o', color='#1f5fa8', ms=4, label='verifier, jet-like, same slices')
a.errorbar(np.array(pcs)*0.97, [-1.97, -1.87, -1.66, -1.20, -0.62], [.07, .05, .04, .05, .06], fmt='D', color='#2a8a57', ms=4, label='verifier, all classes')
a.errorbar([22.5, 27.5, 37], [-0.53, -0.50, -0.38], [.16, .21, .20], fmt='^', color='#c4502e', ms=5, label='verifier, jet-like, finer bins 20-25, 25-30, 30-50')
a.axhline(0, color='k', lw=0.5); a.axhline(-0.00, color='#888', ls=':'); a.text(8.2, 0.08, 'pT-inclusive jet-like (muon-inclusive proxy): 0.00 $\\pm$ 0.08', fontsize=8, color='#555')
a.set_xscale('log'); a.set_xticks(pcs); a.minorticks_off(); a.set_xticklabels(['8-9', '9-11', '11-15', '15-20', '20-50']); a.set_xlabel('Upsilon pT slice [GeV]'); a.set_ylabel('slope b21 [1e-3 per track]'); a.legend(fontsize=7.5, loc='lower right'); a.set_title('(i) multiplicity slope of Y(2S)/Y(1S) in jet-like events', fontsize=10)
a = ax[1]
V = [('producer nominal', .919, .011, .885, .018), ('verifier, same definition, own code', .941, .008, .910, .011), ('  own raw skim (9 files, 20%), coarse cells', .929, .017, .896, .023), ('  same cache, coarse cells (5 pT x 4)', .931, .007, .886, .010), ('  12 activity bins', .948, .009, .923, .012), ('  |y| < 0.6', .942, .011, .924, .017), ('  random half A', .950, .012, .929, .018), ('  random half B', .930, .012, .891, .017),
     ('  no hadron near either muon', .925, .013, .898, .017), ('recoil-only proxy', .937, .005, .920, .006), ('muon momentum subtracted from jet', .972, .008, .958, .012), ('no isotropic remainder term', .985, .009, .990, .014), ('labels permuted (closure)', .998, .007, 1.016, .011)]
yy = np.arange(len(V))[::-1]
a.errorbar([v[1] for v in V], yy+0.12, xerr=[v[2] for v in V], fmt='o', color='#1f5fa8', ms=4, label='R21')
a.errorbar([v[3] for v in V], yy-0.12, xerr=[v[4] for v in V], fmt='D', color='#c4502e', ms=4, label='R31')
a.set_yticks(yy); a.set_yticklabels([v[0] for v in V], fontsize=8); a.axvline(1, color='k', lw=0.5); a.set_xlabel('double ratio isotropic / jet-like at fixed pT and PV_ndof'); a.legend(fontsize=8); a.set_title('(ii) classifier dependence of the double ratio', fontsize=10)
fig.tight_layout(); fig.savefig('plots/V_M4_topology.png', dpi=130); plt.close(fig)
