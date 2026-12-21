"""D2: headline results versus the dz cut, the failing sample on its own, and the dilution model."""
import numpy as np, pickle, dz, md
d = dz.load(['m', 'pt', 'PV_ndof', 'PV_npvs', 'dz1', 'dz2', 'iso']); n = len(d['m']); rng = np.random.default_rng(202)
d['ntrk'] = md.ntrk(d['PV_ndof']).astype(np.float32)
nomp = d['dzmax'] < 0.1
AE = md.qedges(d['PV_ndof'][nomp], 12); print('ndof edges', np.round(AE, 1)); PT1 = np.array([8., 50.]); SL3 = (0, 2, 4)
def lf(R, r, e):
    x, s = R[r][0], R[e][0]; v = x[-1] / x[0]; return v, v * np.hypot(s[0] / x[0], s[-1] / x[-1])
def headline(mask, tag, m7=True, m7minn=8000):
    o = dict(sample=tag, n_dimuons=int(mask.sum()))
    Ri = md.scan(d, PT1, AE, mask=mask); Rs = md.scan(d, md.PT_EDGES, AE, mask=mask)
    for r, e in (('r21', 'e21'), ('r31', 'e31')):
        o['lastfirst_' + r], o['lastfirst_' + r + '_err'] = lf(Ri, r, e)
        o['first_' + r] = Ri[r][0, 0]; o['last_' + r] = Ri[r][0, -1]
    for i in SL3:
        S = md.slopes(Rs, i); nm = '%g-%g' % (md.PT_EDGES[i], md.PT_EDGES[i + 1])
        for r in ('r21', 'r31'):
            q = S[r]; o[f'b{r[1:]}_{nm}'] = 1e3 * q['b']; o[f'b{r[1:]}_{nm}_err'] = 1e3 * q['eb']; o[f'a{r[1:]}_{nm}'] = q['a']
            ba = q['b'] / q['a']; o[f'boa{r[1:]}_{nm}'] = 1e3 * ba; o[f'boa{r[1:]}_{nm}_err'] = 1e3 * abs(ba) * np.sqrt((q['eb'] / q['b'])**2 + (q['ea'] / q['a'])**2 - 2 * q['cov'] / (q['a'] * q['b']))
    for lab, lo, hi in (('8-50', 8, 50), ('8-9', 8, 9)):
        u = md.unfold_means(d, mask & (d['pt'] >= lo) & (d['pt'] < hi), ['ntrk']); D = md.diffs(u['ntrk'])
        o[f'd12_{lab}'], o[f'd12_{lab}_err'] = D[0]; o[f'd13_{lab}'], o[f'd13_{lab}_err'] = D[1]; o[f'mean1S_{lab}'] = u['ntrk']['mu'][0]
    if m7:
        s28 = mask & (d['pt'] < 28); B = d['iso'] > 0
        q = dz.dratio(d, s28, B, dz.PTE7, minn=m7minn); c = dz.dratio(d, s28, rng.random(n) < B[s28].mean(), dz.PTE7, minn=m7minn)
        for k, r in enumerate(('R21', 'R31', 'R32')):
            o['DR_' + r] = q['mu'][k]; o['DR_' + r + '_err'] = q['er'][k]; o['DR_' + r + '_l2w'] = q['mu_l2'][k]; o['DR_' + r + '_l2w_err'] = q['er_l2'][k]; o['closure_DR_' + r] = c['mu'][k]; o['closure_DR_' + r + '_err'] = c['er'][k]
        o['frac_iso_gt0'] = float(B[s28].mean()); o['DR_ncell'] = q['ncell']
    return o, Ri, Rs
rows = []; keep = {}
for c, cn in zip(dz.CUTS, dz.CN):
    o, Ri, Rs = headline(d['dzmax'] < c, 'dz<' + cn if cn != 'none' else 'no cut'); rows.append(o); keep[cn] = (Ri, Rs)
    print('%-8s n %d | last/first R21 %.4f+-%.4f R31 %.4f+-%.4f | b21 %s b31 %s | d12 %.3f+-%.3f d13 %.3f+-%.3f ; 8-9: %.3f+-%.3f %.3f+-%.3f | DR32 %.4f+-%.4f (l2w %.4f) DR31 %.4f DR21 %.4f closure32 %.4f+-%.4f' % (o['sample'], o['n_dimuons'], o['lastfirst_r21'], o['lastfirst_r21_err'], o['lastfirst_r31'], o['lastfirst_r31_err'],
          ['%.2f+-%.2f' % (o[f'b21_{s}'], o[f'b21_{s}_err']) for s in ('8-9', '11-15', '20-50')], ['%.2f+-%.2f' % (o[f'b31_{s}'], o[f'b31_{s}_err']) for s in ('8-9', '11-15', '20-50')],
          o['d12_8-50'], o['d12_8-50_err'], o['d13_8-50'], o['d13_8-50_err'], o['d12_8-9'], o['d12_8-9_err'], o['d13_8-9'], o['d13_8-9_err'], o['DR_R32'], o['DR_R32_err'], o['DR_R32_l2w'], o['DR_R31'], o['DR_R21'], o['closure_DR_R32'], o['closure_DR_R32_err']), flush=True)
# failing sample alone (PV_ndof belongs to another collision) and intermediate shells
for tag, mask in (('FAIL dz>=0.1', ~nomp), ('FAIL dz>=0.5', d['dzmax'] >= 0.5), ('FAIL dz>=0.5 and pair-consistent', (d['dzmax'] >= 0.5) & (d['ddz'] < 0.1))):
    o, Ri, Rs = headline(mask, tag, m7=(tag == 'FAIL dz>=0.5')); rows.append(o); keep[tag] = (Ri, Rs)
    print('%-22s n %d | last/first R21 %.4f+-%.4f R31 %.4f+-%.4f | b21 %s b31 %s | d12 %.3f+-%.3f d13 %.3f+-%.3f ; 8-9: %.3f+-%.3f %.3f+-%.3f' % (o['sample'], o['n_dimuons'], o['lastfirst_r21'], o['lastfirst_r21_err'], o['lastfirst_r31'], o['lastfirst_r31_err'],
          ['%.2f+-%.2f' % (o[f'b21_{s}'], o[f'b21_{s}_err']) for s in ('8-9', '11-15', '20-50')], ['%.2f+-%.2f' % (o[f'b31_{s}'], o[f'b31_{s}_err']) for s in ('8-9', '11-15', '20-50')],
          o['d12_8-50'], o['d12_8-50_err'], o['d13_8-50'], o['d13_8-50_err'], o['d12_8-9'], o['d12_8-9_err'], o['d13_8-9'], o['d13_8-9_err']), flush=True)
    if 'DR_R32' in o: print('   failing-sample local-activity DR: R32 %.4f+-%.4f R31 %.4f+-%.4f R21 %.4f+-%.4f frac iso>0 %.3f' % (o['DR_R32'], o['DR_R32_err'], o['DR_R31'], o['DR_R31_err'], o['DR_R21'], o['DR_R21_err'], o['frac_iso_gt0']))
dz.wcsv('tables/D2_headlines_vs_dz_cut.csv', rows)
# ---- dilution model: added events have state-independent activity. Predict R(j) of a loose cut from the nominal sample plus the added events with their activity-integrated ratio.
ia = np.clip(np.searchsorted(AE, d['PV_ndof'], side='right') - 1, 0, 11); mrows = []
def model(sel_pt, lab, i_pt, key):
    for c, cn in zip(dz.CUTS[3:], dz.CN[3:]):
        add = sel_pt & ~nomp & (d['dzmax'] < c)
        qa = md.fit(dz.hist(d, add), shape=md.slice_shape(*lab))                              # integrated over activity
        w1 = (abs(d['m'] - 9.45) < 0.13)
        na_w = np.bincount(ia[add & w1], minlength=12).astype(float); N1add = qa['v']['n1'] * na_w / na_w.sum()      # activity distribution of the added Y(1S): window counts (S/B assumed flat in activity)
        Rn = keep['0.1'][key]; Rl = keep[cn][key]; N1p = Rn['n1'][i_pt]
        for r, e in (('r21', 'e21'), ('r31', 'e31')):
            pred = (N1p * Rn[r][i_pt] + N1add * qa[r]) / (N1p + N1add); meas = Rl[r][i_pt]
            x = Rn['ntrk'][i_pt]
            pl = md.linfit(x, pred, Rl[e][i_pt]); ml = md.linfit(Rl['ntrk'][i_pt], meas, Rl[e][i_pt]); nl = md.linfit(x, Rn[r][i_pt], Rn[e][i_pt])
            # the added events are a subset of the loose sample: error of (meas - pred) ~ error from the added events only
            eadd = np.sqrt(np.maximum(Rl[e][i_pt]**2 - (N1p / (N1p + N1add))**2 * Rn[e][i_pt]**2, 1e-12))
            chi2 = float((((meas - pred) / eadd)**2).sum())
            mrows.append(dict(pt='%g-%g' % lab, cut=cn, ratio='R' + r[1:], frac_added_1S=float(N1add.sum() / (N1p.sum() + N1add.sum())), R_added=qa[r], R_added_err=qa[e], lastfirst_nominal=Rn[r][i_pt][-1] / Rn[r][i_pt][0],
                              lastfirst_measured=meas[-1] / meas[0], lastfirst_meas_err=meas[-1] / meas[0] * np.hypot(Rl[e][i_pt][0] / meas[0], Rl[e][i_pt][-1] / meas[-1]), lastfirst_predicted=pred[-1] / pred[0],
                              slope_nominal_1e3=1e3 * nl['b'], slope_measured_1e3=1e3 * ml['b'], slope_meas_err_1e3=1e3 * ml['eb'], slope_predicted_1e3=1e3 * pl['b'], chi2_meas_vs_pred=chi2, ndf=12,
                              max_abs_dev_pct=float(100 * np.max(np.abs(meas / pred - 1)))))
            print('model pT %s cut %-4s %s: added %.3f, R_add %.4f | last/first nominal %.4f measured %.4f+-%.4f predicted %.4f | slope nom %.3f meas %.3f+-%.3f pred %.3f | chi2 %.1f/12 maxdev %.1f%%' % (
                mrows[-1]['pt'], cn, r, mrows[-1]['frac_added_1S'], qa[r], mrows[-1]['lastfirst_nominal'], mrows[-1]['lastfirst_measured'], mrows[-1]['lastfirst_meas_err'], mrows[-1]['lastfirst_predicted'], 1e3 * nl['b'], 1e3 * ml['b'], 1e3 * ml['eb'], 1e3 * pl['b'], chi2, mrows[-1]['max_abs_dev_pct']), flush=True)
model((d['pt'] >= 8), (8., 50.), 0, 0)
for i in range(5): model((d['pt'] >= md.PT_EDGES[i]) & (d['pt'] < md.PT_EDGES[i + 1]), (md.PT_EDGES[i], md.PT_EDGES[i + 1]), i, 1)
dz.wcsv('tables/D2_dilution_model.csv', mrows)
# binned ratios for the plot
brow = []
for cn, (Ri, Rs) in keep.items():
    for i, (lab, R, k) in enumerate([('8-50', Ri, 0)] + [('%g-%g' % (md.PT_EDGES[j], md.PT_EDGES[j + 1]), Rs, j) for j in range(5)]):
        for j in range(12):
            brow.append(dict(sample=cn, pt=lab, bin=j + 1, ndof_mean=R['ndof'][k, j], ntrk=R['ntrk'][k, j], N1S=R['n1'][k, j], R21=R['r21'][k, j], R21_err=R['e21'][k, j], R31=R['r31'][k, j], R31_err=R['e31'][k, j], m1S=R['scale'][k, j] * 9.4604))
dz.wcsv('tables/D2_ratios_binned_by_cut.csv', brow)
pickle.dump(dict(rows=rows, keep=keep, mrows=mrows, AE=AE), open('d2.pkl', 'wb'))
