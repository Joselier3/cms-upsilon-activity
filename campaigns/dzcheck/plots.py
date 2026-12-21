import numpy as np, pickle, csv, dz, md
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
rd = lambda f: list(csv.DictReader(open(f)))
# D1
T = rd('tables/D1_pass_fraction_per_state.csv'); fig, ax = plt.subplots(1, 3, figsize=(18, 5))
F = [r for r in T if r['binning'] == 'fine' and r['split'] == 'all']; x = [0.5 * (float(r['pt_lo']) + min(float(r['pt_hi']), 40)) for r in F]
for s, c in (('1S', 'k'), ('2S', 'C0'), ('3S', 'C3')): ax[0].errorbar(x, [float(r['eff_' + s]) for r in F], [float(r['eff_%s_err' % s]) for r in F], fmt='o-', color=c, ms=3, label='Y(%s)' % s)
ax[0].set_xlabel('Upsilon pT [GeV]'); ax[0].set_ylabel('fraction with both muons |dz| < 0.1 cm'); ax[0].legend(); ax[0].set_title('D1: pass fraction per state (fits to pass and fail)')
C = [r for r in T if r['binning'] == 'fine' and r['split'].startswith('CLOSURE')]
for k, c, lab in (('eff2_over_eff1', 'C0', 'eff(2S)/eff(1S)'), ('eff3_over_eff1', 'C3', 'eff(3S)/eff(1S)')):
    ax[1].errorbar(x, [float(r[k]) for r in F], [float(r[k + '_err']) for r in F], fmt='o-', color=c, ms=3, label=lab); ax[1].errorbar(np.array(x) + 0.2, [float(r[k]) for r in C], [float(r[k + '_err']) for r in C], fmt='s', color=c, ms=3, alpha=.35, label=lab + ' (pass label permuted)')
ax[1].axhline(1, color='gray', lw=.8); ax[1].set_xlabel('Upsilon pT [GeV]'); ax[1].legend(fontsize=8); ax[1].set_title('ratio of pass fractions, integrated over activity')
for sl, c in (('8.0-9.0', 'C0'), ('11.0-15.0', 'C2'), ('20.0-50.0', 'C3')):
    P = [r for r in T if r['binning'] == 'nom' and r['split'] == 'pileup bin' and '%s-%s' % (r['pt_lo'], r['pt_hi']) == sl]
    ax[2].errorbar([float(r['npvs_mean']) for r in P], [float(r['eff_1S']) for r in P], fmt='o-', color=c, label='Y(1S) pass fraction, pT ' + sl); ax[2].errorbar([float(r['npvs_mean']) for r in P], [float(r['eff2_over_eff1']) for r in P], [float(r['eff2_over_eff1_err']) for r in P], fmt='s--', color=c, ms=3, label='eff(2S)/eff(1S)')
ax[2].set_xlabel('PV_npvs'); ax[2].legend(fontsize=7); ax[2].set_title('versus pileup'); plt.tight_layout(); plt.savefig('plots/D1_pass_fraction.png', dpi=110); plt.close()
# D2
P2 = pickle.load(open('d2.pkl', 'rb')); keep = P2['keep']; fig, ax = plt.subplots(1, 3, figsize=(18, 5))
for k, (r, e, lab) in enumerate((('r21', 'e21', 'Y(2S)/Y(1S)'), ('r31', 'e31', 'Y(3S)/Y(1S)'))):
    for cn, c in (('0.03', 'C0'), ('0.1', 'k'), ('0.5', 'C1'), ('none', 'C3'), ('FAIL dz>=0.1', 'C2')):
        R = keep[cn][0]; ax[k].errorbar(R['ntrk'][0], R[r][0], R[e][0], fmt='o-', ms=3, color=c, label={'none': 'no cut', 'FAIL dz>=0.1': 'failing events only (activity of another collision)'}.get(cn, '|dz| < %s cm' % cn))
    ax[k].set_xlabel('approx. N_trk of the chosen PV'); ax[k].set_ylabel(lab + ', pT 8-50 GeV'); ax[k].legend(fontsize=8); ax[k].grid(alpha=.3)
M = P2['mrows']; mm = [r for r in M if r['cut'] == 'none']; xx = np.arange(len(mm))
ax[2].errorbar(xx, [r['lastfirst_measured'] for r in mm], [r['lastfirst_meas_err'] for r in mm], fmt='ko', label='no cut, measured'); ax[2].plot(xx, [r['lastfirst_predicted'] for r in mm], 'r_', ms=14, mew=2, label='mixture model prediction'); ax[2].plot(xx, [r['lastfirst_nominal'] for r in mm], 'b_', ms=14, label='nominal |dz|<0.1')
ax[2].set_xticks(xx); ax[2].set_xticklabels(['%s\n%s' % (r['pt'], r['ratio']) for r in mm], fontsize=7); ax[2].set_ylabel('last / first activity bin'); ax[2].legend(fontsize=8); ax[2].set_title('dilution when the cut is dropped')
plt.tight_layout(); plt.savefig('plots/D2_cut_scan_and_dilution.png', dpi=110); plt.close()
# D3
E = rd('tables/D3_extrapolation_to_pass_fraction_1.csv'); sel = ['R21 last/first bin, pT 8-50', 'R31 last/first bin, pT 8-50', 'b21/a21 [1e-3/track], pT 8-9', 'b21/a21 [1e-3/track], pT 11-15', 'M3 1S-2S [tracks], pT 8-50', 'M3 1S-3S [tracks], pT 8-50', 'lead-02b double ratio Y(3S)/Y(2S)', 'b31/a31 [1e-3/track], pT 8-9']
fig, ax = plt.subplots(2, 4, figsize=(20, 8))
for a, nm in zip(ax.flat, sel):
    r = [q for q in E if q['quantity'] == nm][0]; x = [float(r['failfrac_' + p]) for p in dz.PUN]; y = [float(r['value_' + p]) for p in dz.PUN]; e = [float(r['err_' + p]) for p in dz.PUN]
    a.errorbar(x, y, e, fmt='ko', label='pileup bins (npvs <=10 ... >=24)'); xs = np.linspace(0, max(x) * 1.05, 10); a.plot(xs, float(r['extrap_to_pass1']) + float(r['slope_vs_failfrac']) * xs, 'r-', lw=1, label='line: extrapolation %.3f +- %.3f' % (float(r['extrap_to_pass1']), float(r['extrap_err'])))
    a.errorbar([float(r['fail_fraction_nominal'])], [float(r['nominal_here'])], [float(r['nominal_stat'])], fmt='bs', label='nominal, all pileup'); a.set_title(nm, fontsize=9); a.set_xlabel('fraction of Y(1S) failing the cut'); a.legend(fontsize=7)
plt.tight_layout(); plt.savefig('plots/D3_pileup_lever.png', dpi=110); plt.close()
# D4 mechanism
Mx = pickle.load(open('mech2.pkl', 'rb')); P3 = pickle.load(open('d3.pkl', 'rb')); Rs = P3['keep']['all'][1]; fig, ax = plt.subplots(1, 3, figsize=(18, 5)); col = plt.cm.viridis(np.linspace(0, .9, 5))
for i in range(5):
    K = Mx['KAP'][i]; lab = '%g-%g GeV' % (md.PT_EDGES[i], md.PT_EDGES[i + 1]); ax[0].errorbar(K['x6'], 1e3 * K['K'][:, 0], 1e3 * K['K'][:, 1], fmt='o', color=col[i], ms=3, label=lab); ax[0].plot(K['x12'], 1e3 * K['k12'], '-', color=col[i], lw=1)
    ax[1].plot(K['x12'], Mx['BIAS'][i]['r21'][0], '-', color=col[i], label='R21 ' + lab); ax[1].plot(K['x12'], Mx['BIAS'][i]['r31'][0], '--', color=col[i])
ax[0].set_xlabel('approx. N_trk (own vertex)'); ax[0].set_ylabel('kappa = d ln(P_highPU / P_lowPU) / d(pT1^2 + pT2^2)  [1e-3 / GeV^2]'); ax[0].legend(fontsize=8); ax[0].set_title('Y(1S): pileup sensitivity of the pass probability vs muon pT^2 sum')
ax[1].axhline(1, color='gray', lw=.8); ax[1].set_xlabel('approx. N_trk'); ax[1].set_ylabel('predicted selection bias of the ratio (solid R21, dashed R31)'); ax[1].legend(fontsize=7); ax[1].set_title('predicted bias of the nominal sample')
for i, c in ((0, 'C0'), (2, 'C2')):
    x = Rs['ntrk'][i]; ax[2].errorbar(x, Rs['r31'][i], Rs['e31'][i], fmt='o', color=c, ms=3, label='R31 nominal, pT %g-%g' % (md.PT_EDGES[i], md.PT_EDGES[i + 1])); ax[2].plot(x, Rs['r31'][i] / Mx['BIAS'][i]['r31'][0], 's--', color=c, ms=3, mfc='none', label='after dividing out the predicted bias')
ax[2].set_xlabel('approx. N_trk'); ax[2].set_ylabel('Y(3S)/Y(1S)'); ax[2].legend(fontsize=8); plt.tight_layout(); plt.savefig('plots/D4_mechanism.png', dpi=110); plt.close()
# D4(i) and D5
T4 = rd('tables/D4_ratio_vs_activity_low_vs_high_pileup.csv'); T5 = rd('tables/D5_jetlike_slopes.csv'); fig, ax = plt.subplots(1, 2, figsize=(14, 5))
for cmp_, c in (('high / low pileup half', 'k'), ('highest quartile / (11-15)', 'C3'), ('CLOSURE permuted halves', 'gray')):
    q = [r for r in T4 if r['comparison'] == cmp_ and r['ratio'] == 'R21']; ax[0].errorbar(np.arange(len(q)) + {'k': -.15, 'C3': 0, 'gray': .15}[c], [float(r['slope_per_track_1e3']) for r in q], [float(r['slope_err_1e3']) for r in q], fmt='o', color=c, label=cmp_)
ax[0].set_xticks(range(len(q))); ax[0].set_xticklabels([r['pt'] for r in q]); ax[0].axhline(0, color='gray', lw=.8); ax[0].set_ylabel('slope of R21(high PU)/R21(low PU) vs N_trk [1e-3/track]'); ax[0].set_xlabel('pT slice [GeV]'); ax[0].legend(fontsize=8); ax[0].set_title('D4(i): same activity bin, different pileup')
pts = ['8-9', '9-11', '11-15', '15-20', '20-50']
for k, (s, c) in enumerate((('dz<0.05', 'C0'), ('dz<0.1', 'k'), ('dz<0.2', 'C1'), ('no cut', 'C3'), ('dz<0.1 lowPU half', 'C2'), ('dz<0.1 highPU half', 'C4'))):
    q = {r['pt']: r for r in T5 if r['sample'] == s}; ax[1].errorbar(np.arange(5) + 0.1 * (k - 2.5), [float(q[p]['b21']) for p in pts], [float(q[p]['b21_err']) for p in pts], fmt='o', color=c, ms=4, label=s)
ax[1].set_xticks(range(5)); ax[1].set_xticklabels(pts); ax[1].axhline(0, color='gray', lw=.8); ax[1].set_ylabel('b21 in jet-like events (S1, muon-free proxy) [1e-3/track]'); ax[1].set_xlabel('pT slice [GeV]'); ax[1].legend(fontsize=8); ax[1].set_title('D5: jet-like slopes at fixed pT')
plt.tight_layout(); plt.savefig('plots/D4_D5_pileup_halves_and_jetlike.png', dpi=110)
