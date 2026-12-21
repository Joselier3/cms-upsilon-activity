"""Mechanism estimate. At fixed Upsilon pT and own activity N the only handle by which the vertex ranking can tell the states apart is the muon pT^2 sum s2 (heavier state -> harder muons).
Measure, on Y(1S) alone, how the pass probability depends on s2 in bins of N, using the pileup lever:
  L(N, s2) = ln [ n_pass,hiPU(N, s2) / n_all,hiPU(s2) ] - ln [ n_pass,loPU(N, s2) / n_all,loPU(s2) ] = ln P_hi(N, s2) - ln P_lo(N, s2)     (the true N distribution at given s2 cancels)
kappa(N) = dL/ds2. Predicted bias of R_n1 in activity bin N of the nominal sample: exp(F * kappa(N) * ds2_n1), F = (<npvs>_nominal - 1) / (<npvs>_hi - <npvs>_lo) (pass probability taken as exp(-(npvs-1) h(N, s2))).
Counts: Y(1S) window 9.33-9.57 minus the linear interpolation of the sidebands 8.70-9.00 and 10.70-11.30. Also the pass probability versus the Upsilon's OWN activity, P(N) = exp(-(npvs-1) h(N))."""
import numpy as np, dz, md
d = dz.load(['m', 'pt', 'PV_ndof', 'PV_npvs', 'dz1', 'dz2', 'mu1_pt', 'mu2_pt']); pas = d['dzmax'] < 0.1
s2 = d['mu1_pt'].astype(float)**2 + d['mu2_pt'].astype(float)**2; m = d['m']
AE = md.qedges(d['PV_ndof'][pas], 12); ia = np.clip(np.searchsorted(AE, d['PV_ndof'], side='right') - 1, 0, 11); ntrk = md.ntrk(d['PV_ndof'])
W = [(9.33, 9.57), (9.89, 10.13), (10.22, 10.46)]; SB = [(8.70, 9.00), (10.70, 11.30)]
inw = [(m > a) & (m < b) for a, b in W]; insb = [(m > a) & (m < b) for a, b in SB]; msb = [np.mean(x) for x in SB]
def nsig(sel, j=0, idx=None, nb=1):
    """sideband-subtracted counts of state j, optionally histogrammed in idx (nb bins) -> value, variance"""
    if idx is None: idx = np.zeros(len(m), np.int64)
    c = lambda s: np.bincount(idx[sel & s], minlength=nb).astype(float)
    nw = c(inw[j]); nl = c(insb[0]) / 0.30; nh = c(insb[1]) / 0.60; t = (np.mean(W[j]) - msb[0]) / (msb[1] - msb[0]); w = W[j][1] - W[j][0]
    return nw - w * ((1 - t) * nl + t * nh), nw + w**2 * ((1 - t)**2 * nl / 0.30 + t**2 * nh / 0.60)
lo = d['PV_npvs'] <= 15; hi = d['PV_npvs'] >= 24
rows = []; prow = []
for plo, phi in ((8, 9), (9, 11), (11, 15), (15, 20), (20, 50)):
    sl = (d['pt'] >= plo) & (d['pt'] < phi)
    # s2 shift between the states at the same pT: mean s2 in the three windows (pass+fail), sub-binned in pT to remove the spectrum difference
    pe = np.linspace(plo, phi, 5) if phi < 50 else np.array([20, 23, 27, 33, 50.]); ds = []; wts = []
    for a, b in zip(pe[:-1], pe[1:]):
        ss = sl & (d['pt'] >= a) & (d['pt'] < b); mm = [s2[ss & w].mean() for w in inw]; ds.append([mm[1] - mm[0], mm[2] - mm[0]]); wts.append((ss & inw[0]).sum())
    ds21, ds31 = np.average(np.array(ds), axis=0, weights=wts); s2m = s2[sl & inw[0]].mean()
    F = (d['PV_npvs'][sl & pas].mean() - 1) / (d['PV_npvs'][sl & hi].mean() - d['PV_npvs'][sl & lo].mean())
    qs = np.quantile(s2[sl & inw[0]], np.linspace(0, 1, 6)); qs[0] = 0; qs[-1] = 1e9; ib = np.clip(np.searchsorted(qs, s2, side='right') - 1, 0, 4)
    ia4 = ia // 3; idx = ia4 * 5 + ib
    out = {}
    for tag, pu in (('hi', hi), ('lo', lo)):
        out[tag] = (nsig(sl & pu & pas, 0, idx, 20), nsig(sl & pu, 0, ib, 5))
    xs = np.array([s2[sl & inw[0] & (ib == b)].mean() for b in range(5)]); kap = []
    for a in range(4):
        L = np.zeros(5); eL = np.zeros(5)
        for b in range(5):
            v = []; e2 = 0
            for tag, sg in (('hi', 1), ('lo', -1)):
                (n, vn), (t, vt) = out[tag]; v.append(sg * np.log(n[a * 5 + b] / t[b])); e2 += vn[a * 5 + b] / n[a * 5 + b]**2      # denominators are common to all N bins; their error cancels in kappa differences between N bins
            L[b] = sum(v); eL[b] = np.sqrt(e2)
        q = md.linfit(xs, L, eL); kap.append((q['b'], q['eb'], q['chi2']))
        nt = float(ntrk[sl & pas & inw[0] & (ia4 == a)].mean())
        rows.append(dict(pt='%g-%g' % (plo, phi), activity_bins='%d-%d' % (3 * a + 1, 3 * a + 3), ntrk_mean=nt, lnPhi_minus_lnPlo_by_s2_quintile=' '.join('%.3f' % x for x in L), s2_quintile_means=' '.join('%.0f' % x for x in xs),
                         kappa_per_GeV2=q['b'], kappa_err=q['eb'], chi2_lin=q['chi2'], ds2_2S_minus_1S=ds21, ds2_3S_minus_1S=ds31, s2_mean_1S=s2m, F_extrapolation=F,
                         predicted_bias_R21=np.exp(F * q['b'] * ds21), predicted_bias_R21_err=F * q['eb'] * ds21, predicted_bias_R31=np.exp(F * q['b'] * ds31), predicted_bias_R31_err=F * q['eb'] * ds31))
    k = np.array(kap); dk = k[3, 0] - k[0, 0]; edk = np.hypot(k[3, 1], k[0, 1])
    print('pT %g-%g: <s2> %.0f GeV2, ds2 2S-1S %.1f 3S-1S %.1f, F %.2f | kappa [1e-3/GeV2] by N: %s | bias on R21 per N bin %s | bias on last/first: R21 %.4f+-%.4f R31 %.4f+-%.4f' % (plo, phi, s2m, ds21, ds31, F, ' '.join('%.2f+-%.2f' % (1e3 * a, 1e3 * b) for a, b, c in kap),
          ' '.join('%.4f' % np.exp(F * a * ds21) for a, b, c in kap), np.exp(F * dk * ds21), F * edk * ds21, np.exp(F * dk * ds31), F * edk * ds31), flush=True)
    rows.append(dict(pt='%g-%g' % (plo, phi), activity_bins='last third / first third', predicted_bias_R21=np.exp(F * dk * ds21), predicted_bias_R21_err=F * edk * ds21, predicted_bias_R31=np.exp(F * dk * ds31), predicted_bias_R31_err=F * edk * ds31))
    # pass probability versus OWN activity: ln P_hi - ln P_lo per activity bin, normalised with all (pass+fail) Y(1S) of the pileup bin; P(N) = exp(-(npvs-1) h(N))
    npv = {t: d['PV_npvs'][sl & p].mean() for t, p in (('hi', hi), ('lo', lo))}
    (nh, vh), (th, _) = nsig(sl & hi & pas, 0, ia, 12), nsig(sl & hi); (nl, vl), (tl, _) = nsig(sl & lo & pas, 0, ia, 12), nsig(sl & lo)
    h = -np.log((nh / th[0]) / (nl / tl[0])) / (npv['hi'] - npv['lo']); eh = np.sqrt(vh / nh**2 + vl / nl**2) / (npv['hi'] - npv['lo'])
    nbar = d['PV_npvs'][sl].mean(); Pn = np.exp(-(nbar - 1) * h); (na, _), (ta, _) = nsig(sl & pas, 0, ia, 12), nsig(sl)
    T = na / Pn; print('   P(pass | own N) by activity bin at <npvs> %.1f: %s | closure: sum n/P = %.0f vs all Y(1S) %.0f (ratio %.3f); measured eff %.3f' % (nbar, np.round(Pn, 3), T.sum(), ta[0], T.sum() / ta[0], na.sum() / ta[0]))
    for j in range(12): prow.append(dict(pt='%g-%g' % (plo, phi), bin=j + 1, ntrk_mean=float(ntrk[sl & pas & inw[0] & (ia == j)].mean()), h_per_vertex=h[j], h_err=eh[j], P_pass_own_activity=Pn[j], P_err=Pn[j] * (nbar - 1) * eh[j], closure_sum_over_all=T.sum() / ta[0]))
dz.wcsv('tables/D4_mechanism_s2_dependence.csv', rows); dz.wcsv('tables/D1_pass_probability_vs_own_activity.csv', prow)
