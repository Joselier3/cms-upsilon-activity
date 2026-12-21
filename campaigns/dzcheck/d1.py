"""D1: pass fraction of 'both muons |dz|<0.1 cm' per state from separate mass fits of the passing and failing samples, vs pT, vs pileup, vs PV_ndof of the chosen vertex.
D4(ii): pair-consistent events (|dz1-dz2|<0.1) split into PV-associated and other-vertex: R21, R31 at the same pT. Closure: pass label permuted inside each fine pT slice."""
import numpy as np, pickle, dz, md
d = dz.load(['m', 'pt', 'PV_ndof', 'PV_npvs', 'dz1', 'dz2']); n = len(d['m']); rng = np.random.default_rng(101)
pas = d['dzmax'] < 0.1; pu = dz.pubin(d)
ipf = np.searchsorted(md.PT_FINE, d['pt'], side='right') - 1
perm = pas.copy()
for i in range(10):
    s = np.where(ipf == i)[0]; perm[s] = pas[s][rng.permutation(len(s))]
nom = pas & True
AE = md.qedges(d['PV_ndof'][pas], 12); ia = np.clip(np.searchsorted(AE, d['PV_ndof'], side='right') - 1, 0, 11)
SL = [('incl', 8, 50)] + [('nom', md.PT_EDGES[i], md.PT_EDGES[i + 1]) for i in range(5)] + [('fine', md.PT_FINE[i], md.PT_FINE[i + 1]) for i in range(10)]
rows = []
def rec(tag, lo, hi, split, bname, sel, P, extra=None, **kw):
    o = dz.effs(d, sel, P, md.slice_shape(lo, hi), **kw)
    r = dict(binning=tag, pt_lo=lo, pt_hi=hi, split=split, bin=bname, n_dimuons=int(sel.sum()), eff_1S=o['eff'][0], eff_1S_err=o['eeff'][0], eff_2S=o['eff'][1], eff_2S_err=o['eeff'][1], eff_3S=o['eff'][2], eff_3S_err=o['eeff'][2],
             eff2_over_eff1=o['E21'], eff2_over_eff1_err=o['eE21'], eff3_over_eff1=o['E31'], eff3_over_eff1_err=o['eE31'], eff3_over_eff2=o['E32'], eff3_over_eff2_err=o['eE32'],
             R21_fail_over_pass=o['x21'], R21_fp_err=o['ex21'], R31_fail_over_pass=o['x31'], R31_fp_err=o['ex31'],
             R21_pass=o['qp']['r21'], R21_fail=o['qf']['r21'], R31_pass=o['qp']['r31'], R31_fail=o['qf']['r31'],
             m1S_pass=o['mass'][0], m1S_fail=o['mass'][1], sigma_pass=o['sig'][0], sigma_fail=o['sig'][1], chi2ndf_pass=o['chi2'][0], chi2ndf_fail=o['chi2'][1], valid=o['valid'])
    if extra: r.update(extra)
    rows.append(r); return r
for tag, lo, hi in SL:
    sel = (d['pt'] >= lo) & (d['pt'] < hi)
    r = rec(tag, lo, hi, 'all', 'all', sel, pas)
    print('%s %g-%g eff 1S %.4f+-%.4f 2S %.4f 3S %.4f | E21 %.4f+-%.4f E31 %.4f+-%.4f | m1S %.4f/%.4f sig %.1f/%.1f MeV chi2 %.2f/%.2f' % (tag, lo, hi, r['eff_1S'], r['eff_1S_err'], r['eff_2S'], r['eff_3S'], r['eff2_over_eff1'], r['eff2_over_eff1_err'], r['eff3_over_eff1'], r['eff3_over_eff1_err'], r['m1S_pass'], r['m1S_fail'], 1e3 * r['sigma_pass'], 1e3 * r['sigma_fail'], r['chi2ndf_pass'], r['chi2ndf_fail']), flush=True)
    r = rec(tag, lo, hi, 'all, free signal shape', 'all', sel, pas, free_shape=True); print('    free shape E21 %.4f+-%.4f E31 %.4f+-%.4f' % (r['eff2_over_eff1'], r['eff2_over_eff1_err'], r['eff3_over_eff1'], r['eff3_over_eff1_err']))
    r = rec(tag, lo, hi, 'all, cubic background', 'all', sel, pas, cubic=True); print('    cubic      E21 %.4f+-%.4f E31 %.4f+-%.4f' % (r['eff2_over_eff1'], r['eff2_over_eff1_err'], r['eff3_over_eff1'], r['eff3_over_eff1_err']))
    r = rec(tag, lo, hi, 'CLOSURE pass label permuted', 'all', sel, perm); print('    closure    E21 %.4f+-%.4f E31 %.4f+-%.4f' % (r['eff2_over_eff1'], r['eff2_over_eff1_err'], r['eff3_over_eff1'], r['eff3_over_eff1_err']))
    # D4(ii): pair-consistent
    pc = d['ddz'] < 0.1
    r = rec(tag, lo, hi, 'pair-consistent |dz1-dz2|<0.1: PV-associated vs other vertex', 'all', sel & pc, pas); print('    pair-consistent: R21 other/PV %.4f+-%.4f R31 %.4f+-%.4f  (E21 %.4f E31 %.4f)' % (r['R21_fail_over_pass'], r['R21_fp_err'], r['R31_fail_over_pass'], r['R31_fp_err'], r['eff2_over_eff1'], r['eff3_over_eff1']))
    if tag == 'fine': continue
    for k in range(5):
        r = rec(tag, lo, hi, 'pileup bin', dz.PUN[k], sel & (pu == k), pas, extra=dict(npvs_mean=float(d['PV_npvs'][sel & (pu == k)].mean())))
        print('    PU %-9s eff1S %.4f E21 %.4f+-%.4f E31 %.4f+-%.4f' % (dz.PUN[k], r['eff_1S'], r['eff2_over_eff1'], r['eff2_over_eff1_err'], r['eff3_over_eff1'], r['eff3_over_eff1_err']), flush=True)
    for j in range(12):
        s = sel & (ia == j)
        r = rec(tag, lo, hi, 'PV_ndof bin of the CHOSEN vertex (not the Upsilon activity for failing events)', str(j + 1), s, pas, extra=dict(ndof_mean=float(d['PV_ndof'][s].mean())))
    rr = rows[-12:]; print('    by chosen-PV ndof: eff1S', np.round([r['eff_1S'] for r in rr], 3), 'E21', np.round([r['eff2_over_eff1'] for r in rr], 3), 'E31', np.round([r['eff3_over_eff1'] for r in rr], 3), flush=True)
dz.wcsv('tables/D1_pass_fraction_per_state.csv', rows)
