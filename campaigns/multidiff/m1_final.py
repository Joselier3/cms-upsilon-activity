"""M1 (activity axis) and the sphericity-proxy validation of M4, on the PF-candidate slice (record 31310, one Run2016G file).
Definitions fixed here, before any quarkonium ratio is looked at:
  N_trk(det) = charged PF candidates (h, e, mu; the two Upsilon muons excluded), |eta|<2.4, pT>0.4 GeV, from the primary vertex:
      pT>0.5: |dz(PV0)|<0.2 cm, minus the pileup expected in that window from the 0.5<|dz|<1.0 cm sideband;
      0.4<pT<0.5 (no dz stored in MiniAOD-derived candidates): puppiWeight==1, scaled by the dz/puppi ratio measured at 0.5-0.6 GeV.
  S_T(true)  = 2*l2/(l1+l2) of sum_i pT_i n_i n_i^T over charged candidates pT>0.5, |eta|<2.4, puppiWeight==1 (vertex-associated; 98% lie within
      |dz|<0.2 cm), muons included. The |dz|<0.2 version (15% pileup tracks on average) is kept as a cross-check.
  Spread of N_trk at fixed PV_ndof: from the puppi-associated count (pileup-free), scaled to the mean of the dz-window count.
  S_T(proxy) = same from the <=6 stored SoftActivityJet track-jets plus an isotropic term (SoftActivityJetHT - sum stored)/2 * 1.
"""
import numpy as np, json, csv
from scipy.stats import spearmanr, pearsonr
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from topo import sphericity
z = dict(np.load('pf_ev.npz')); n = len(z['m']); nd = z['PV_ndof'].astype(float); npv = z['PV_npvs']
R = {w: (z[f'n0506_dz{w}'].mean() - 2 * w * z['n0506_sb'].mean()) / z['n0506_pup'].mean() for w in (0.1, 0.2, 0.3)}
def nev(w=0.2, lowpt=True): return z[f'n05_dz{w}'] - 2 * w * z['n05_sb'] + (R[w] * z['n0405_pup'] if lowpt else 0)
N = nev(); f45 = N.mean() / nev(lowpt=False).mean()
NB = 12
q = np.quantile(nd, np.linspace(0, 1, NB + 1)); ib = np.clip(np.searchsorted(q, nd, side='right') - 1, 0, NB - 1); lo = npv <= np.median(npv)
rows = []
for b in range(NB):
    s = ib == b
    raw = z['n05_dz0.2'][s] + R[0.2] * z['n0405_pup'][s]
    var_pu = 0.4 * z['n05_sb'][s].var()                      # pileup variance inside the |dz|<0.2 window (compound Poisson, scales with width)
    intr = z['n05_pup'][s].std() * N[s].mean() / z['n05_pup'][s].mean()
    err = raw.std() / np.sqrt(s.sum())
    rows.append(dict(ndof_lo=q[b], ndof_hi=q[b + 1], ndof_mean=nd[s].mean(), n_events=int(s.sum()), Ntrk04=N[s].mean(), Ntrk04_err=err, rms_raw=raw.std(), rms_pileup_subtracted=intr,
                     Ntrk05=nev(lowpt=False)[s].mean(), Ntrk04_dz01=nev(0.1)[s].mean(), Ntrk04_dz03=nev(0.3)[s].mean(), Ntrk04_lowPU=N[s & lo].mean(), Ntrk04_highPU=N[s & ~lo].mean(),
                     pileup_in_window=0.4 * z['n05_sb'][s].mean(), npvs_mean=npv[s].mean()))
with open('tables/M1_ndof_to_ntrack.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, rows[0].keys()); w.writeheader(); [w.writerow({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()}) for r in rows]
X = np.array([r['ndof_mean'] for r in rows]); E = np.array([r['Ntrk04_err'] for r in rows])
def poly(y, e, deg):
    A = np.vander(X, deg + 1, increasing=True); w = 1 / e**2; C = np.linalg.inv(A.T @ (A * w[:, None])); p = C @ (A.T @ (w * y)); return p, np.sqrt(np.diag(C)), float((((y - A @ p) / e)**2).sum())
fr = []
for k in ('Ntrk04', 'Ntrk05', 'Ntrk04_dz01', 'Ntrk04_dz03', 'Ntrk04_lowPU', 'Ntrk04_highPU'):
    y = np.array([r[k] for r in rows]); e = E * (1.41 if 'PU' in k else 1)
    for deg in (1, 2):
        p, pe, c = poly(y, e, deg); fr.append(dict(quantity=k, degree=deg, c0=p[0], c0_err=pe[0], c1=p[1], c1_err=pe[1], c2=p[2] if deg == 2 else 0, c2_err=pe[2] if deg == 2 else 0, chi2=c, ndf=NB - deg - 1))
        print(k, deg, np.round(p, 5), np.round(pe, 5), round(c, 1), NB - deg - 1)
with open('tables/M1_mapping_fits.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fr[0].keys()); w.writeheader(); [w.writerow({k: (round(v, 6) if isinstance(v, float) else v) for k, v in r.items()}) for r in fr]
nom = [r for r in fr if r['quantity'] == 'Ntrk04' and r['degree'] == 2][0]; lin = [r for r in fr if r['quantity'] == 'Ntrk04' and r['degree'] == 1][0]
print('rms at fixed ndof (raw, PU-subtracted):', [(round(r['rms_raw'], 1), round(r['rms_pileup_subtracted'], 1)) for r in rows])
# pileup dependence at fixed ndof (event-wise slope vs npvs)
pu = []
for a, b in ((30, 60), (60, 90), (90, 130)):
    s = (nd > a) & (nd < b); c = np.cov(npv[s], N[s]); sl = c[0, 1] / c[0, 0]; se = np.sqrt((c[1, 1] / c[0, 0] - sl**2) / (s.sum() - 2)); pu.append((a, b, sl, se, N[s].mean()))
    print(f'ndof {a}-{b}: dN/dnpvs = {sl:.3f} +- {se:.3f} (mean N {N[s].mean():.1f})')
# ---------- sphericity
St = z['St_pup']; ht, st = z['SoftActivityJetHT'], z['sa_all_sum']; rem = np.maximum(ht - st, 0)
Sp = sphericity(st, z['sa_all_xx'], z['sa_all_xy'], rem)
Sp_rec = sphericity(z['sa_nomu_sum'], z['sa_nomu_xx'], z['sa_nomu_xy'], rem); Ste = z['St_pup_excmu']
CMS = [0.55, 0.70, 0.85]
# third variant, added AFTER the first M4 pass showed that any sphericity containing the two decay muons is biased by the decay opening angle (mass dependent):
# the muons are replaced by one vector, the dimuon (pT, phi). Truth: vertex-associated non-muon tracks + dimuon. Proxy: track-jets >0.4 from the muons + dimuon + isotropic remainder.
up, uf = z['pt'].astype(float), z['uphi'].astype(float); Stu = z['St_pup_ups']
Sp_ups = sphericity(z['sa_nomu_sum'] + up, z['sa_nomu_xx'] + up * np.cos(uf)**2, z['sa_nomu_xy'] + up * np.cos(uf) * np.sin(uf), rem)
fr_u = [np.mean(Stu < c) for c in CMS]; bnd_ups = [float(np.quantile(Sp_ups, f)) for f in fr_u]
ctu = np.digitize(Stu, CMS); cpu = np.digitize(Sp_ups, bnd_ups); Mu = np.array([[np.sum((ctu == i) & (cpu == j)) for j in range(4)] for i in range(4)], float)
print('UPS-as-one-object: truth fractions', np.round(np.bincount(ctu) / n, 3), 'proxy bounds', np.round(bnd_ups, 3), 'spearman', spearmanr(Sp_ups, Stu)[0], 'purity', np.round(np.diag(Mu) / Mu.sum(0), 3), 'vs pt true/proxy', spearmanr(Stu, z['pt'])[0], spearmanr(Sp_ups, z['pt'])[0], 'vs ndof', spearmanr(Stu, nd)[0], spearmanr(Sp_ups, nd)[0])
print(' mean true S in proxy class', [round(float(Stu[cpu == j].mean()), 3) for j in range(4)], 'mean ndof', [round(float(nd[cpu == j].mean()), 1) for j in range(4)], 'mean pT', [round(float(z['pt'][cpu == j].mean()), 2) for j in range(4)])
fr_true = [np.mean(St < c) for c in CMS]; bnd = [float(np.quantile(Sp, f)) for f in fr_true]
ok = Sp_rec >= 0; fr_e = [np.mean(Ste < c) for c in CMS]; bnd_rec = [float(np.quantile(Sp_rec[ok], f)) for f in fr_e]
ct = np.digitize(St, CMS); cp = np.digitize(Sp, bnd); M = np.array([[np.sum((ct == i) & (cp == j)) for j in range(4)] for i in range(4)], float)
print('truth fractions', np.round(np.bincount(ct) / n, 3), 'proxy boundaries (quantile-matched)', np.round(bnd, 3))
print('migration: rows = true class, cols = proxy class, row-normalised\n', np.round(M / M.sum(1, keepdims=True), 3)); print('purity (col-normalised diag)', np.round(np.diag(M) / M.sum(0), 3))
print('mean true S_T in each proxy class', [round(float(St[cp == j].mean()), 3) for j in range(4)], ' mean ndof', [round(float(nd[cp == j].mean()), 1) for j in range(4)], ' mean pT', [round(float(z['pt'][cp == j].mean()), 2) for j in range(4)])
val = dict(spearman=float(spearmanr(Sp, St)[0]), pearson=float(pearsonr(Sp, St)[0]),
           spearman_pt_8_11=float(spearmanr(Sp[z['pt'] < 11], St[z['pt'] < 11])[0]), spearman_pt_15up=float(spearmanr(Sp[z['pt'] > 15], St[z['pt'] > 15])[0]),
           spearman_lowPU=float(spearmanr(Sp[lo], St[lo])[0]), spearman_highPU=float(spearmanr(Sp[~lo], St[~lo])[0]),
           recoil_variant_spearman=float(spearmanr(Sp_rec[ok], Ste[ok])[0]),
           true_vs_pt=float(spearmanr(St, z['pt'])[0]), proxy_vs_pt=float(spearmanr(Sp, z['pt'])[0]), true_vs_ndof=float(spearmanr(St, nd)[0]), proxy_vs_ndof=float(spearmanr(Sp, nd)[0]),
           trueexc_vs_pt=float(spearmanr(Ste, z['pt'])[0]), recoil_vs_pt=float(spearmanr(Sp_rec[ok], z['pt'][ok])[0]), recoil_vs_ndof=float(spearmanr(Sp_rec[ok], nd[ok])[0]))
val['spearman_vs_dz_window_truth'] = float(spearmanr(Sp, z['St_incmu'])[0]); val['truth_puppi_vs_truth_dz'] = float(spearmanr(St, z['St_incmu'])[0]); val['upsilon_as_one_object_spearman'] = float(spearmanr(Sp_ups, Stu)[0]); val['upsilon_as_one_object_true_vs_pt'] = float(spearmanr(Stu, z['pt'])[0]); val['upsilon_as_one_object_proxy_vs_pt'] = float(spearmanr(Sp_ups, z['pt'])[0]); val['recoil_true_vs_ndof'] = float(spearmanr(Ste, nd)[0]); print(val)
# jet classes vs truth
j0 = z['nj20'] == 0; ja = z['nj20_away'] > 0; jo = ~j0 & ~ja
print('jet classes frac', j0.mean(), ja.mean(), jo.mean(), ' mean true S_T', St[j0].mean(), St[ja].mean(), St[jo].mean(), 'excmu', Ste[j0].mean(), Ste[ja].mean(), Ste[jo].mean())
with open('tables/M4_sphericity_validation.csv', 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['item', 'key', 'value'])
    for k, v in val.items(): w.writerow(['correlation', k, round(v, 4)])
    for i, c in enumerate(CMS): w.writerow(['boundary', f'true S_T {c} -> proxy', round(bnd[i], 4)]); w.writerow(['boundary_recoil_variant', f'true(excl. muons) S_T {c} -> recoil proxy', round(bnd_rec[i], 4)])
    names = ['S1 (<0.55)', 'S2 (0.55-0.70)', 'S3 (0.70-0.85)', 'S4 (>0.85)']
    for i in range(4):
        w.writerow(['true_fraction', names[i], round(float(np.mean(ct == i)), 4)])
        for j in range(4): w.writerow(['migration P(proxy class | true class)', f'true {names[i]} -> proxy {names[j]}', round(M[i, j] / M[i].sum(), 4)])
    for i, c in enumerate(CMS): w.writerow(['boundary_upsilon_as_one_object', f'true S_T {c} -> proxy', round(bnd_ups[i], 4)])
    for j in range(4): w.writerow(['upsilon_as_one_object purity P(true class | proxy class)', names[j], round(Mu[j, j] / Mu[:, j].sum(), 4)]); w.writerow(['upsilon_as_one_object true fraction', names[j], round(float(np.mean(ctu == j)), 4)])
    for j in range(4): w.writerow(['purity P(true class | proxy class)', names[j], round(M[j, j] / M[:, j].sum(), 4)]); w.writerow(['mean true S_T in proxy class', names[j], round(float(St[cp == j].mean()), 4)])
    for nm, s in (('J0 no jet', j0), ('JA away jet', ja), ('JO other jet', jo)): w.writerow(['jet class fraction', nm, round(float(s.mean()), 4)]); w.writerow(['jet class mean true S_T', nm, round(float(St[s].mean()), 4)])
json.dump(dict(map_quad=[nom['c0'], nom['c1'], nom['c2']], map_lin=[lin['c0'], lin['c1']], map_lin_err=[lin['c0_err'], lin['c1_err']], ratio_04_over_05=float(f45), st_bounds=bnd, st_rec_bounds=bnd_rec, st_ups_bounds=bnd_ups, cms_bounds=CMS,
               rms_frac=float(np.mean([r['rms_pileup_subtracted'] / r['Ntrk04'] for r in rows])), n_pf_events=n), open('md_config.json', 'w'), indent=1)
# ---------- plots
fig, ax = plt.subplots(1, 3, figsize=(17, 5))
ax[0].hist2d(nd, N, bins=(60, 60), range=((0, 220), (-5, 140)), cmap='Blues', norm=matplotlib.colors.LogNorm())
ax[0].errorbar(X, [r['Ntrk04'] for r in rows], [r['rms_pileup_subtracted'] for r in rows], fmt='o', color='k', ms=4, label='mean, bar = spread at fixed PV_ndof\n(vertex-associated tracks)')
xx = np.linspace(5, 200, 100); ax[0].plot(xx, nom['c0'] + nom['c1'] * xx + nom['c2'] * xx**2, 'r-', label='quadratic map'); ax[0].plot(xx, lin['c0'] + lin['c1'] * xx, 'r--', lw=1, label='N = %.2f + %.3f ndof' % (lin['c0'], lin['c1']))
ax[0].set_xlabel('PV_ndof'); ax[0].set_ylabel('detector-level N_trk (pT>0.4 GeV, |eta|<2.4, PV), event-wise'); ax[0].legend(fontsize=8); ax[0].set_title('M1: PV_ndof to track count (PF slice, %d events)' % n)
ax[1].errorbar(X, [r['Ntrk04_lowPU'] for r in rows], E * 1.41, fmt='o', label='PV_npvs <= %d' % np.median(npv)); ax[1].errorbar(X + 1, [r['Ntrk04_highPU'] for r in rows], E * 1.41, fmt='s', label='PV_npvs > %d' % np.median(npv))
ax[1].plot(X, [r['Ntrk04_dz01'] for r in rows], 'k:', label='|dz|<0.1 cm'); ax[1].plot(X, [r['Ntrk04_dz03'] for r in rows], 'k--', label='|dz|<0.3 cm'); ax[1].plot(X, [r['Ntrk05'] for r in rows], 'g-.', label='pT>0.5 GeV')
ax[1].set_xlabel('PV_ndof'); ax[1].set_ylabel('<N_trk>'); ax[1].legend(fontsize=8); ax[1].set_title('pileup halves and definition variants')
ax[2].hist2d(St, Sp, bins=(40, 40), range=((0, 1), (0, 1)), cmap='Greens')
for c, b in zip(CMS, bnd): ax[2].axvline(c, color='k', lw=.8); ax[2].axhline(b, color='r', lw=.8)
ax[2].set_xlabel('true charged-particle S_T (PF candidates)'); ax[2].set_ylabel('proxy S_T (track-jets + isotropic remainder)'); ax[2].set_title('M4 validation: Spearman %.2f' % val['spearman'])
plt.tight_layout(); plt.savefig('plots/M1_calibration_M4_validation.png', dpi=110)
