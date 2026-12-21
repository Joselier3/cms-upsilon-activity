"""M4 addendum: at fixed PV_ndof (and Upsilon pT), how different is the *true* track count between topology classes?  PF sample (19k events).
N = puppi-associated charged candidates pT>0.4 (n05_pup + n0405_pup; pileup-free count, as used for the spread in M1).  For each classifier: residual of N
with respect to a linear fit N(PV_ndof), averaged per class; then the same within pT slices.  Expected effect on the double ratio = 1 + (b/a)*dN with
the pT-inclusive relative slopes of M2 (per approx. N_trk, which has the same scale as N by construction of the mapping)."""
import csv, json, numpy as np
from topo import sphericity
z = dict(np.load('pf_ev.npz')); CFG = json.load(open('md_config.json'))
s = (z['pt'] >= 8) & (z['pt'] < 50) & (z['m'] > 8.7) & (z['m'] < 11.3); z = {k: v[s] for k, v in z.items()}
N = (z['n05_pup'] + z['n0405_pup']).astype(float); x = z['PV_ndof'].astype(float)
rem = np.maximum(z['SoftActivityJetHT'] - z['sa_all_sum'], 0); up, uf = z['pt'].astype(float), z['uphi'].astype(float)
S_all = sphericity(z['sa_all_sum'], z['sa_all_xx'], z['sa_all_xy'], rem); S_rec = sphericity(z['sa_nomu_sum'], z['sa_nomu_xx'], z['sa_nomu_xy'], rem)
S_ups = sphericity(z['sa_nomu_sum'] + up, z['sa_nomu_xx'] + up * np.cos(uf)**2, z['sa_nomu_xy'] + up * np.cos(uf) * np.sin(uf), rem)
CL = {'Upsilon-as-one-object sphericity': np.digitize(S_ups, CFG['st_ups_bounds']), 'sphericity (muon-inclusive)': np.digitize(S_all, CFG['st_bounds']),
      'recoil-only sphericity': np.where(S_rec >= 0, np.digitize(S_rec, CFG['st_rec_bounds']), -1), 'jets': np.where(z['nj20'] == 0, 0, np.where(z['nj20_away'] > 0, 1, 2))}
# residual with respect to a quadratic N(ndof) fitted per pT slice (so pT is held fixed too)
PT = [8, 9, 11, 15, 20, 50]; res = np.zeros(len(N)); 
for lo, hi in zip(PT[:-1], PT[1:]):
    m = (z['pt'] >= lo) & (z['pt'] < hi); p = np.polyfit(x[m], N[m], 2); res[m] = N[m] - np.polyval(p, x[m])
ba = {}
for r in csv.DictReader(open('tables/M2_ratios_pt_inclusive.csv')): pass
BA = {'R21': -1.483e-3 / 0.4140, 'R31': -1.596e-3 / 0.2811}      # pT-inclusive a, b of M2 (m2_incl.log)
rows = []
for cname, c in CL.items():
    n0 = c == 0
    for k in range(int(c.max()) + 1):
        m = c == k; dn = res[m].mean() - res[n0].mean(); e = np.hypot(res[m].std() / np.sqrt(m.sum()), res[n0].std() / np.sqrt(n0.sum()))
        # also within narrow ndof bins (non-parametric): weighted mean of class-minus-reference differences in 8 ndof quantile bins
        q = np.quantile(x, np.linspace(0, 1, 9)); q[-1] += 1; dd, ww = [], []
        for a, b in zip(q[:-1], q[1:]):
            i = (x >= a) & (x < b)
            if (i & m).sum() > 20 and (i & n0).sum() > 20: dd.append(N[i & m].mean() - N[i & n0].mean()); ww.append((i & m).sum() * (i & n0).sum() / ((i & m).sum() + (i & n0).sum()))
        dnb = np.average(dd, weights=ww) if dd else np.nan
        rows.append(dict(classifier=cname, cls=k, n_events=int(m.sum()), mean_N_true=round(N[m].mean(), 2), mean_PV_ndof=round(x[m].mean(), 2), dN_true_at_fixed_ndof_and_pt=round(dn, 2), dN_err=round(e, 2), dN_true_in_ndof_bins=round(dnb, 2),
                         expected_DR_R21=round(1 + BA['R21'] * dn, 4), expected_DR_R31=round(1 + BA['R31'] * dn, 4)))
        print('%-34s class %d n %5d <N> %.1f <ndof> %.1f | dN(true) at fixed ndof,pT vs class 0: %+.2f +- %.2f (binned %+.2f) -> expected DR R21 %.4f R31 %.4f' % (cname, k, m.sum(), N[m].mean(), x[m].mean(), dn, e, dnb, 1 + BA['R21'] * dn, 1 + BA['R31'] * dn))
with open('tables/M4_true_multiplicity_at_fixed_ndof.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, list(rows[0])); w.writeheader(); w.writerows(rows)
