"""M4: R21, R31, R32 versus activity in event-topology classes; triple-differential table R(N, topology, pT).
Classes (fixed before any ratio was looked at, see m1_final.py and md.py):
  sphericity proxy S_T = 2 l2/(l1+l2) of the linearised transverse-momentum tensor of the <=6 stored SoftActivityJet track-jets (they contain the muons)
     plus an isotropic term carrying SoftActivityJetHT - sum(stored pT); classes S1..S4 with boundaries 0.532/0.692/0.848, which are the quantile images of
     0.55/0.70/0.85 in the true charged-particle S_T on the PF-candidate slice;
  jets: J0 = no jet pT>20 GeV, |eta|<2.4 outside dR 0.4 of both muons; JA = at least one such jet with |dphi(jet, Upsilon)| > 2pi/3; JO = jets, none away;
  cross-check 'recoil-only' sphericity: track-jets within 0.4 of a muon dropped.
  ADDED AFTER THE FIRST PASS (the muon-inclusive S_T turned out to be biased by the decay opening angle, which depends on the Upsilon mass):
  'Upsilon-as-one-object' sphericity = track-jets >0.4 from the muons + one vector (pT, phi) of the dimuon + isotropic remainder; boundaries 0.537/0.700/0.853.
  Kinematic control: class populations of background dimuons in the mass sidebands, interpolated log-linearly in mass, predict the double ratio that
  pure decay kinematics would give between the Upsilon(1S) mass and the 2S/3S masses.
Activity bins: the 12 PV_ndof bins of M2 (inclusive pT), merged in pairs (6 bins) for the triple-differential table.
Topology effect at fixed pT and activity: double ratio R(class)/R(S1 or J0) per (fine pT bin, 6 activity bins) cell, weighted mean within each pT slice.
Variations: cubic background, fit range 8.9-11.1, free signal shape; Run G/H; pileup halves. Closure: class labels permuted inside each (pT, activity) cell."""
import csv, sys, numpy as np, md
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
d = md.load(); n = len(d['m']); rng = np.random.default_rng(11)
AE12 = md.qedges(d['PV_ndof'], 12); AE6 = AE12[::2]
med = np.median(d['PV_npvs'])
MODEL = {'cubic_bkg': dict(cubic=True), 'range_8.9_11.1': dict(rng=(8.9, 11.1)), 'free_shape': dict(free_shape=True)}
HALF = {'Run2016G': ~d['isH'], 'Run2016H': d['isH'], 'lowPU': d['PV_npvs'] <= med, 'highPU': d['PV_npvs'] > med}
CL = [('sphericity', 'scls', md.SNAMES), ('Upsilon-as-one-object sphericity', 'ucls', md.SNAMES), ('jets', 'jcls', md.JNAMES), ('recoil-only sphericity', 'rcls', md.SNAMES)]
PT1 = np.array([8., 50.])
def allvars(mask, pte, ae, full=True):
    o = {'nominal': md.scan(d, pte, ae, mask=mask)}
    if full:
        for v, kw in MODEL.items(): o[v] = md.scan(d, pte, ae, mask=mask, **kw)
        for v, s in HALF.items(): o[v] = md.scan(d, pte, ae, mask=mask & s)
    return o
if len(sys.argv) > 1 and sys.argv[1] == 'post':
    res = {tuple(int(x) if x.isdigit() else x for x in k.split('|')): v for k, v in np.load('m4_res.npy', allow_pickle=True).item().items()}
else:
    res = {}
    for cname, key, names in CL:
        for c in range(len(names)):
            m = d[key] == c; full = cname != 'recoil-only sphericity'
            res[cname, c, 'incl'] = allvars(m, PT1, AE12, full); res[cname, c, 'nom'] = allvars(m, md.PT_EDGES, AE6, full); res[cname, c, 'fine'] = allvars(m, md.PT_FINE, AE6, full)
            print(cname, names[c], 'done', flush=True)
    # closure: permute sphericity labels inside (fine pT, 6 activity) cells
    ip = np.searchsorted(md.PT_FINE, d['pt'], side='right') - 1; ia = np.clip(np.searchsorted(AE6, d['PV_ndof'], side='right') - 1, 0, 5); cell = ip * 6 + ia
    o = np.argsort(cell, kind='stable'); perm = d['scls'].copy(); bounds = np.searchsorted(cell[o], np.arange(cell.max() + 2))
    for a, b in zip(bounds[:-1], bounds[1:]):
        seg = o[a:b]; perm[seg] = d['scls'][seg][rng.permutation(len(seg))]
    for c in range(4): res['closure', c, 'fine'] = {'nominal': md.scan(d, md.PT_FINE, AE6, mask=perm == c)}
    perm2 = d['ucls'].copy()
    for a, b in zip(bounds[:-1], bounds[1:]):
        seg = o[a:b]; perm2[seg] = d['ucls'][seg][rng.permutation(len(seg))]
    for c in range(4): res['closure2', c, 'fine'] = {'nominal': md.scan(d, md.PT_FINE, AE6, mask=perm2 == c)}
    np.save('m4_res.npy', {'|'.join(map(str, k)): v for k, v in res.items()}, allow_pickle=True)
# ---------- tables
with open('tables/M4_ratios_triple_differential.csv', 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['classifier', 'class', 'binning', 'pt_lo', 'pt_hi', 'pt_mean', 'ndof_lo', 'ndof_hi', 'ndof_mean', 'ntrk_approx_mean', 'N_Y1S', 'R21', 'R21_stat', 'R21_sys', 'R31', 'R31_stat', 'R31_sys', 'R32', 'R32_stat', 'R32_sys', 'fit_chi2', 'fit_ndf'])
    for cname, key, names in CL:
        for c in range(len(names)):
            for tag, pte, ae in (('incl', PT1, AE12), ('nom', md.PT_EDGES, AE6), ('fine', md.PT_FINE, AE6)):
                V = res[cname, c, tag]; R = V['nominal']
                for i in range(len(pte) - 1):
                    for j in range(len(ae) - 1):
                        if not np.isfinite(R['r21'][i, j]): continue
                        sy = [np.nanmax([abs(V[v][r][i, j] - R[r][i, j]) for v in MODEL]) if 'cubic_bkg' in V else np.nan for r in ('r21', 'r31', 'r32')]
                        w.writerow([cname, names[c], tag, pte[i], pte[i + 1], round(R['ptmean'][i, j], 2), round(max(ae[j], 0), 1), round(min(ae[j + 1], 400), 1), round(R['ndof'][i, j], 2), round(R['ntrk'][i, j], 2), round(R['n1'][i, j]),
                                    *[round(x, 5) for x in (R['r21'][i, j], R['e21'][i, j], sy[0], R['r31'][i, j], R['e31'][i, j], sy[1], R['r32'][i, j], R['e32'][i, j], sy[2])], round(R['chi2'][i, j], 1), int(R['ndf'][i, j])])
rows = []
for cname, key, names in CL:
    for c in range(len(names)):
        for tag, pte in (('incl', PT1), ('nom', md.PT_EDGES)):
            V = res[cname, c, tag]
            for i in range(len(pte) - 1):
                for axis in ('ntrk', 'ndof'):
                    S = {v: md.slopes(V[v], i, axis) for v in V}
                    for r in ('r21', 'r31', 'r32'):
                        q = S['nominal'][r]
                        if q is None: continue
                        row = dict(classifier=cname, cls=names[c], pt_lo=pte[i], pt_hi=pte[i + 1], ratio='R' + r[1:], axis='N_trk_approx' if axis == 'ntrk' else 'PV_ndof', n_points=q['ndf'] + 2, a=q['a'], a_stat=q['ea'], b_1e3=1e3 * q['b'], b_1e3_stat=1e3 * q['eb'],
                                   chi2=q['chi2'], ndf=q['ndf'], b_over_a_1e3=1e3 * q['b'] / q['a'], x_min=float(np.nanmin(V['nominal'][axis][i])), x_max=float(np.nanmax(V['nominal'][axis][i])), pt_mean=float(np.nanmean(V['nominal']['ptmean'][i])))
                        if 'cubic_bkg' in S:
                            ok = [v for v in MODEL if S[v][r] is not None]
                            row['a_sys_model'] = max(abs(S[v][r]['a'] - q['a']) for v in ok); row['b_1e3_sys_model'] = 1e3 * max(abs(S[v][r]['b'] - q['b']) for v in ok)
                            for v in HALF:
                                if S[v][r] is not None: row['b_1e3_' + v] = 1e3 * S[v][r]['b']; row['b_1e3_err_' + v] = 1e3 * S[v][r]['eb']
                        rows.append(row)
keys = list(dict.fromkeys(k for r in rows for k in r))
with open('tables/M4_linear_fits_by_topology.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, keys); w.writeheader(); [w.writerow({k: (round(v, 5) if isinstance(v, float) else v) for k, v in r.items()}) for r in rows]
print('\nSlopes vs N_trk by class [b in 1e-3/track]')
for r in rows:
    if r['axis'] == 'N_trk_approx' and r['ratio'] != 'R32':
        print('%-22s %-26s pT %2g-%-2g %s a %.4f+-%.4f b %+.3f+-%.3f(sys %.3f) chi2 %.1f/%d b/a %+.2f <pT> %.1f | G %+.2f H %+.2f lo %+.2f hi %+.2f' % (r['classifier'], r['cls'], r['pt_lo'], r['pt_hi'], r['ratio'], r['a'], r['a_stat'], r['b_1e3'], r['b_1e3_stat'], r.get('b_1e3_sys_model', np.nan), r['chi2'], r['ndf'], r['b_over_a_1e3'], r['pt_mean'],
              r.get('b_1e3_Run2016G', np.nan), r.get('b_1e3_Run2016H', np.nan), r.get('b_1e3_lowPU', np.nan), r.get('b_1e3_highPU', np.nan)))
# ---------- topology double ratio at fixed (fine pT, activity)
def dr(num, den, i0, i1, minn=8000):
    """mean over fine-pT bins i0..i1 and activity bins of R(num)/R(den) for r21, r31, r32; weights from the cell populations n_num n_den/(n_num+n_den) (independent of the fitted values); cells with >= minn dimuons
    in both classes -> (mean, err, chi2, ncell) x3"""
    out = []
    for r in ('r21', 'r31', 'r32'):
        e = 'e' + r[1:]; x = num[r][i0:i1] / den[r][i0:i1]; s = x * np.hypot(num[e][i0:i1] / num[r][i0:i1], den[e][i0:i1] / den[r][i0:i1])
        g = np.isfinite(x) & np.isfinite(s) & (s > 0) & (num['nev'][i0:i1] >= minn) & (den['nev'][i0:i1] >= minn)
        g &= np.where(g, s / np.where(g, x, 1), 1) < 0.3                                  # drop failed cell fits
        if g.sum() < 2: out.append((np.nan, np.nan, np.nan, int(g.sum()))); continue
        nn, nd_ = num['nev'][i0:i1][g], den['nev'][i0:i1][g]; x, s = x[g], s[g]; w = nn * nd_ / (nn + nd_); mu = (w * x).sum() / w.sum(); er = np.sqrt((w**2 * s**2).sum()) / w.sum(); out.append((mu, er, float((((x - mu) / s)**2).sum()), int(g.sum())))
    return out
def kin_control(key, c, ref, lo, hi):
    """decay-kinematics prediction of the class double ratio from background dimuons in the sidebands (log-linear in mass)"""
    s = (d['pt'] >= lo) & (d['pt'] < hi); m = d['m']; g = []
    for a, b in ((8.70, 9.00), (10.70, 11.30)):
        w = s & (m > a) & (m < b); g.append((np.sum(w & (d[key] == c)) / max(1, np.sum(w & (d[key] == ref))), m[w].mean()))
    k = (np.log(g[1][0]) - np.log(g[0][0])) / (g[1][1] - g[0][1]); return float(np.exp(k * (10.0233 - 9.4603))), float(np.exp(k * (10.3552 - 9.4603))), float(np.exp(k * (10.3552 - 10.0233)))
FI = [(0, 1), (1, 3), (3, 5), (5, 7), (7, 10), (0, 10)]   # fine-bin index ranges of the nominal slices 8-9, 9-11, 11-15, 15-20, 20-50, and all
rows2 = []
KEY = {'sphericity': 'scls', 'Upsilon-as-one-object sphericity': 'ucls', 'jets': 'jcls', 'recoil-only sphericity': 'rcls'}
for cname, ref, names in (('sphericity', 0, md.SNAMES), ('Upsilon-as-one-object sphericity', 0, md.SNAMES), ('jets', 0, md.JNAMES), ('recoil-only sphericity', 0, md.SNAMES), ('closure', 0, md.SNAMES), ('closure2', 0, md.SNAMES)):
    for c in range(1, len(names)):
        for (i0, i1) in FI:
            N, D = res[cname, c, 'fine'], res[cname, ref, 'fine']; nom = dr(N['nominal'], D['nominal'], i0, i1)
            row = dict(classifier={'closure': 'closure (sphericity labels permuted in cell)', 'closure2': 'closure (Upsilon-as-one-object labels permuted in cell)'}.get(cname, cname), numerator=names[c], denominator=names[ref], pt_lo=md.PT_FINE[i0], pt_hi=md.PT_FINE[i1], n_cells=nom[0][3])
            for k, r in enumerate(('R21', 'R31', 'R32')):
                row['DR_' + r] = nom[k][0]; row['DR_' + r + '_stat'] = nom[k][1]; row['DR_' + r + '_chi2'] = nom[k][2]
                if 'cubic_bkg' in N:
                    row['DR_' + r + '_sys_model'] = max(abs(dr(N[v], D[v], i0, i1)[k][0] - nom[k][0]) for v in MODEL)
                    for v in HALF: row['DR_' + r + '_' + v] = dr(N[v], D[v], i0, i1)[k][0]
            if cname in KEY:
                kc = kin_control(KEY[cname], c, ref, md.PT_FINE[i0], md.PT_FINE[i1]); row['kinematic_control_R21'], row['kinematic_control_R31'], row['kinematic_control_R32'] = kc
            rows2.append(row)
keys = list(dict.fromkeys(k for r in rows2 for k in r))
with open('tables/M4_topology_double_ratio_fixed_pt.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, keys); w.writeheader(); [w.writerow({k: (round(v, 5) if isinstance(v, float) else v) for k, v in r.items()}) for r in rows2]
print('\nTopology double ratios at fixed fine pT and activity')
for r in rows2:
    print('%-24s %-22s / %-10s pT %2g-%-2g: R21 %.4f+-%.4f(sys %.4f) R31 %.4f+-%.4f(sys %.4f) R32 %.4f+-%.4f  chi2(31) %.0f/%d | kin.control %.3f %.3f %.3f' % (r['classifier'][:24], r['numerator'][:22], r['denominator'][:10], r['pt_lo'], r['pt_hi'], r['DR_R21'], r['DR_R21_stat'], r.get('DR_R21_sys_model', np.nan), r['DR_R31'], r['DR_R31_stat'], r.get('DR_R31_sys_model', np.nan), r['DR_R32'], r['DR_R32_stat'], r['DR_R31_chi2'], r['n_cells'] - 1, r.get('kinematic_control_R21', np.nan), r.get('kinematic_control_R31', np.nan), r.get('kinematic_control_R32', np.nan)))
# ---------- plots
fig, ax = plt.subplots(2, 3, figsize=(18, 10)); col = ['C3', 'C1', 'C2', 'C0']
for row, (cname, names) in enumerate((('Upsilon-as-one-object sphericity', md.SNAMES), ('jets', md.JNAMES))):
    for k, (r, lab) in enumerate((('r21', 'Y(2S)/Y(1S)'), ('r31', 'Y(3S)/Y(1S)'), ('r32', 'Y(3S)/Y(2S)'))):
        for c in range(len(names)):
            R = res[cname, c, 'incl']['nominal']; x = R['ntrk'][0]; ax[row, k].errorbar(x, R[r][0], R['e' + r[1:]][0], fmt='o', ms=3, color=col[c], label=names[c]); q = md.slopes(R, 0)[r]; ax[row, k].plot(x, q['a'] + q['b'] * x, '-', color=col[c], lw=1)
        ax[row, k].set_xlabel('approx. N_trk'); ax[row, k].set_ylabel(lab + ', 8 < pT < 50 GeV'); ax[row, k].grid(alpha=.3)
    ax[row, 0].legend(fontsize=8)
fig.suptitle('M4: ratios versus activity by topology class (pT-inclusive; top: Upsilon-as-one-object sphericity proxy; see table for fixed pT)'); plt.tight_layout(); plt.savefig('plots/M4_ratios_by_topology.png', dpi=100)
fig, ax = plt.subplots(2, 5, figsize=(24, 9))
for k, r in enumerate(('r21', 'r31')):
    for i in range(5):
        for c in range(4):
            R = res['Upsilon-as-one-object sphericity', c, 'nom']['nominal']; ax[k, i].errorbar(R['ntrk'][i], R[r][i], R['e' + r[1:]][i], fmt='o-', ms=3, color=col[c], label=md.SNAMES[c])
        ax[k, i].set_title('%s, %g < pT < %g GeV' % ('Y(2S)/Y(1S)' if k == 0 else 'Y(3S)/Y(1S)', md.PT_EDGES[i], md.PT_EDGES[i + 1])); ax[k, i].set_xlabel('approx. N_trk'); ax[k, i].grid(alpha=.3)
ax[0, 0].legend(fontsize=8); plt.tight_layout(); plt.savefig('plots/M4_triple_differential.png', dpi=90)
