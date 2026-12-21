"""D3 extrapolation to pass fraction 1, mechanism numbers (pass probability versus the Upsilon's own activity from the pileup lever), D6 verdict table."""
import numpy as np, pickle, dz, md
P3 = pickle.load(open('d3.pkl', 'rb')); R3 = {r['sample']: r for r in P3['rows']}; P2 = pickle.load(open('d2.pkl', 'rb')); R2 = {r['sample']: r for r in P2['rows']}
Q = [('lastfirst_r21', 'lastfirst_r21_err', '8-50', 'R21 last/first bin, pT 8-50', 0.743), ('lastfirst_r31', 'lastfirst_r31_err', '8-50', 'R31 last/first bin, pT 8-50', 0.586)]
for s, pub in (('8-9', (-1.94, -1.82)), ('11-15', (-1.70, -1.77)), ('20-50', (-0.62, -0.92))):
    Q += [(f'b21_{s}', f'b21_{s}_err', s, f'b21 [1e-3/track], pT {s}', pub[0]), (f'b31_{s}', f'b31_{s}_err', s, f'b31 [1e-3/track], pT {s}', pub[1]),
          (f'boa21_{s}', f'boa21_{s}_err', s, f'b21/a21 [1e-3/track], pT {s}', None), (f'boa31_{s}', f'boa31_{s}_err', s, f'b31/a31 [1e-3/track], pT {s}', None),
          (f'lf21_{s}', f'lf21_{s}_err', s, f'R21 last/first bin, pT {s}', None), (f'lf31_{s}', f'lf31_{s}_err', s, f'R31 last/first bin, pT {s}', None)]
Q += [('d12_8-50', 'd12_8-50_err', '8-50', 'M3 1S-2S [tracks], pT 8-50', 1.61), ('d13_8-50', 'd13_8-50_err', '8-50', 'M3 1S-3S [tracks], pT 8-50', 2.85), ('d12_8-9', 'd12_8-9_err', '8-9', 'M3 1S-2S [tracks], pT 8-9', 2.52), ('d13_8-9', 'd13_8-9_err', '8-9', 'M3 1S-3S [tracks], pT 8-9', 4.44),
      ('d12_11-15', 'd12_11-15_err', '11-15', 'M3 1S-2S [tracks], pT 11-15', 1.92), ('d13_11-15', 'd13_11-15_err', '11-15', 'M3 1S-3S [tracks], pT 11-15', 3.43),
      ('DR_R32', 'DR_R32_err', '8-28', 'lead-02b double ratio Y(3S)/Y(2S)', 0.958), ('DR_R31', 'DR_R31_err', '8-28', 'lead-02b double ratio Y(3S)/Y(1S)', None), ('DR_R21', 'DR_R21_err', '8-28', 'lead-02b double ratio Y(2S)/Y(1S)', None)]
rows = []
for k, ke, sl, name, pub in Q:
    x = np.array([1 - R3[p]['eff1S_' + sl] for p in dz.PUN]); y = np.array([R3[p][k] for p in dz.PUN]); e = np.array([R3[p][ke] for p in dz.PUN])
    yc = np.array([R3['CLOSURE permuted ' + p][k] for p in dz.PUN]); ec = np.array([R3['CLOSURE permuted ' + p][ke] for p in dz.PUN])
    q = md.linfit(x, y, e); qc = md.linfit(x, yc, ec); mu, emu, c2 = md.wmean(y, e)
    nom = R3['all'][k]; enom = R3['all'][ke]; xn = 1 - R3['all']['eff1S_' + sl]
    lo, elo, _ = md.wmean(y[:2], e[:2]); hi, ehi = y[4], e[4]
    shift = q['a'] - nom; eshift = np.sqrt(q['ea']**2 + xn**2 * q['eb']**2 + 2 * xn * q['cov']) if False else abs(xn) * q['eb']       # a - (a + b xn) = -b xn
    sys = max(abs(q['b'] * xn), 0.5 * abs(hi - lo))
    r = dict(quantity=name, published=pub, nominal_here=nom, nominal_stat=enom, fail_fraction_nominal=xn, **{f'value_{p}': v for p, v in zip(dz.PUN, y)}, **{f'err_{p}': v for p, v in zip(dz.PUN, e)}, **{f'failfrac_{p}': v for p, v in zip(dz.PUN, x)},
             chi2_flat=c2, ndf_flat=4, slope_vs_failfrac=q['b'], slope_err=q['eb'], slope_signif=q['b'] / q['eb'], extrap_to_pass1=q['a'], extrap_err=q['ea'], shift_extrap_minus_nominal=-q['b'] * xn, shift_err=eshift,
             lowest_quartile=lo, lowest_quartile_err=elo, highest_quartile=hi, highest_quartile_err=ehi, half_spread=0.5 * (hi - lo), half_spread_err=0.5 * np.hypot(elo, ehi), systematic_prestated_rule=sys,
             closure_slope=qc['b'], closure_slope_err=qc['eb'], closure_chi2_flat=md.wmean(yc, ec)[2],
             tight_cut_0p03=R2['dz<0.03'].get(k, np.nan), tight_cut_0p05=R2['dz<0.05'].get(k, np.nan), loose_cut_0p2=R2['dz<0.2'].get(k, np.nan), loose_cut_0p5=R2['dz<0.5'].get(k, np.nan), no_cut=R2['no cut'].get(k, np.nan), failing_sample=R2['FAIL dz>=0.1'].get(k, np.nan))
    rows.append(r)
    print('%-38s nom %.4f+-%.4f | PU bins %s | chi2 flat %.1f/4 | slope %+.3f+-%.3f (%.1fs) extrap(pass=1) %.4f+-%.4f shift %+.4f+-%.4f | Q1 %.4f Q4 %.4f half-spread %+.4f+-%.4f | sys %.4f | closure slope %+.3f+-%.3f' % (
        name, nom, enom, np.round(y, 3), c2, q['b'], q['eb'], q['b'] / q['eb'], q['a'], q['ea'], -q['b'] * xn, eshift, lo, hi, 0.5 * (hi - lo), 0.5 * np.hypot(elo, ehi), sys, qc['b'], qc['eb']))
dz.wcsv('tables/D3_extrapolation_to_pass_fraction_1.csv', rows)
sl = np.array([r['slope_signif'] for r in rows]); print('slope significances: n %d, chi2 %.1f, max |s| %.2f ; closure chi2 %.1f' % (len(sl), (sl**2).sum(), np.abs(sl).max(), sum((r['closure_slope'] / r['closure_slope_err'])**2 for r in rows)))
pickle.dump(rows, open('d6.pkl', 'wb'))
