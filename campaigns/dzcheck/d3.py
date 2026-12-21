"""D3: pileup lever (headline results in pileup bins, with the pass fraction there, extrapolation to pass fraction 1). D4(i): R vs activity, low vs high pileup, bin by bin.
D5: jet-like (muon-free sphericity class S1) slopes at fixed pT for three cuts and two pileup halves."""
import numpy as np, pickle, sys, dz, md
d = dz.load(); n = len(d['m']); rng = np.random.default_rng(303)
d['ntrk'] = md.ntrk(d['PV_ndof']).astype(np.float32)
nomp = d['dzmax'] < 0.1; pu = dz.pubin(d)
AE = md.qedges(d['PV_ndof'][nomp], 12); AE6 = AE[::2]; PT1 = np.array([8., 50.]); SL3 = (0, 2, 4)
ip = np.searchsorted(md.PT_EDGES, d['pt'], side='right') - 1
pu_perm = pu.copy(); npv_perm = d['PV_npvs'].copy()
for i in range(5):
    s = np.where(ip == i)[0]; p = rng.permutation(len(s)); pu_perm[s] = pu[s][p]; npv_perm[s] = d['PV_npvs'][s][p]
def lf(R, r, e):
    x, s = R[r][0], R[e][0]; v = x[-1] / x[0]; return v, v * np.hypot(s[0] / x[0], s[-1] / x[-1])
def headline(mask, tag, allmask):
    """allmask: same pileup selection without the dz cut (for the pass fractions)"""
    o = dict(sample=tag, n_dimuons=int(mask.sum()), npvs_mean=float(d['PV_npvs'][mask].mean()))
    for lab, lo, hi in (('8-50', 8, 50), ('8-9', 8, 9), ('11-15', 11, 15), ('20-50', 20, 50), ('8-28', 8, 28)):
        s = allmask & (d['pt'] >= lo) & (d['pt'] < hi); e = dz.effs(d, s, nomp, md.slice_shape(lo, hi)); o['eff1S_' + lab] = e['eff'][0]; o['E21_' + lab] = e['E21']; o['E31_' + lab] = e['E31']
    Ri = md.scan(d, PT1, AE, mask=mask); Rs = md.scan(d, md.PT_EDGES, AE, mask=mask)
    o['ptmean_first'] = Ri['ptmean'][0, 0]; o['ptmean_last'] = Ri['ptmean'][0, -1]
    for r, e in (('r21', 'e21'), ('r31', 'e31')): o['lastfirst_' + r], o['lastfirst_' + r + '_err'] = lf(Ri, r, e)
    for i in SL3:
        S = md.slopes(Rs, i); nm = '%g-%g' % (md.PT_EDGES[i], md.PT_EDGES[i + 1])
        for r in ('r21', 'r31'):
            q = S[r]; o[f'b{r[1:]}_{nm}'] = 1e3 * q['b']; o[f'b{r[1:]}_{nm}_err'] = 1e3 * q['eb']
            ba = q['b'] / q['a']; o[f'boa{r[1:]}_{nm}'] = 1e3 * ba; o[f'boa{r[1:]}_{nm}_err'] = 1e3 * abs(ba) * np.sqrt((q['eb'] / q['b'])**2 + (q['ea'] / q['a'])**2 - 2 * q['cov'] / (q['a'] * q['b']))
            lfv = Rs[r][i][-1] / Rs[r][i][0]; o[f'lf{r[1:]}_{nm}'] = lfv; o[f'lf{r[1:]}_{nm}_err'] = lfv * np.hypot(Rs['e' + r[1:]][i][0] / Rs[r][i][0], Rs['e' + r[1:]][i][-1] / Rs[r][i][-1])
    for lab, lo, hi in (('8-50', 8, 50), ('8-9', 8, 9), ('11-15', 11, 15)):
        u = md.unfold_means(d, mask & (d['pt'] >= lo) & (d['pt'] < hi), ['ntrk']); D = md.diffs(u['ntrk'])
        o[f'd12_{lab}'], o[f'd12_{lab}_err'] = D[0]; o[f'd13_{lab}'], o[f'd13_{lab}_err'] = D[1]; o[f'mean1S_{lab}'] = u['ntrk']['mu'][0]
    s28 = mask & (d['pt'] < 28); B = d['iso'] > 0
    q = dz.dratio(d, s28, B, dz.PTE7, minn=4000)
    for k, r in enumerate(('R21', 'R31', 'R32')): o['DR_' + r] = q['mu'][k]; o['DR_' + r + '_err'] = q['er'][k]; o['DR_' + r + '_l2w'] = q['mu_l2'][k]
    o['DR_ncell'] = q['ncell']
    return o, Ri, Rs
rows = []; keep = {}
SPL = [(dz.PUN[k], pu == k) for k in range(5)] + [('lowPU half (npvs<=19)', d['PV_npvs'] <= 19), ('highPU half (npvs>19)', d['PV_npvs'] > 19), ('all', np.ones(n, bool))]
SPL += [('CLOSURE permuted ' + dz.PUN[k], pu_perm == k) for k in range(5)] + [('CLOSURE permuted lowPU half', npv_perm <= 19), ('CLOSURE permuted highPU half', npv_perm > 19)]
for tag, s in SPL:
    o, Ri, Rs = headline(s & nomp, tag, s); rows.append(o); keep[tag] = (Ri, Rs)
    print('%-28s eff1S 8-50 %.3f 8-9 %.3f 11-15 %.3f 20-50 %.3f | last/first %.4f+-%.4f %.4f+-%.4f | b21 %s b31 %s | b/a21 %s | d12 %.3f+-%.3f d13 %.3f+-%.3f; 8-9 %.2f+-%.2f %.2f+-%.2f | DR32 %.4f+-%.4f DR31 %.4f DR21 %.4f' % (tag, o['eff1S_8-50'], o['eff1S_8-9'], o['eff1S_11-15'], o['eff1S_20-50'], o['lastfirst_r21'], o['lastfirst_r21_err'], o['lastfirst_r31'], o['lastfirst_r31_err'],
          ['%.2f+-%.2f' % (o[f'b21_{s}'], o[f'b21_{s}_err']) for s in ('8-9', '11-15', '20-50')], ['%.2f+-%.2f' % (o[f'b31_{s}'], o[f'b31_{s}_err']) for s in ('8-9', '11-15', '20-50')], ['%.2f+-%.2f' % (o[f'boa21_{s}'], o[f'boa21_{s}_err']) for s in ('8-9', '11-15', '20-50')],
          o['d12_8-50'], o['d12_8-50_err'], o['d13_8-50'], o['d13_8-50_err'], o['d12_8-9'], o['d12_8-9_err'], o['d13_8-9'], o['d13_8-9_err'], o['DR_R32'], o['DR_R32_err'], o['DR_R31'], o['DR_R21']), flush=True)
dz.wcsv('tables/D3_headlines_vs_pileup.csv', rows)
pickle.dump(dict(rows=rows, keep=keep, AE=AE), open('d3.pkl', 'wb'))
# ---------- D4(i)
r4 = []
def cmp(lo_tag, hi_tag, name):
    for lab, key, i in [('8-50', 0, 0)] + [('%g-%g' % (md.PT_EDGES[j], md.PT_EDGES[j + 1]), 1, j) for j in range(5)]:
        A, Bq = keep[lo_tag][key], keep[hi_tag][key]
        for r, e in (('r21', 'e21'), ('r31', 'e31')):
            D = Bq[r][i] / A[r][i]; eD = D * np.hypot(Bq[e][i] / Bq[r][i], A[e][i] / A[r][i]); g = np.isfinite(D) & np.isfinite(eD)
            mu, emu, c2 = md.wmean(D[g], eD[g]); chi1 = float((((D[g] - 1) / eD[g])**2).sum()); x = 0.5 * (A['ntrk'][i] + Bq['ntrk'][i]); q = md.linfit(x[g], D[g], eD[g])
            r4.append(dict(comparison=name, pt=lab, ratio='R' + r[1:], n_bins=int(g.sum()), mean_double_ratio=mu, mean_err=emu, chi2_vs_1=chi1, chi2_vs_mean=c2, slope_per_track_1e3=1e3 * q['b'], slope_err_1e3=1e3 * q['eb'],
                           lastfirst_double_ratio=D[g][-1] / D[g][0], lastfirst_err=D[g][-1] / D[g][0] * np.hypot(eD[g][0] / D[g][0], eD[g][-1] / D[g][-1]), dN_first=float(Bq['ntrk'][i][0] - A['ntrk'][i][0]), dN_last=float(Bq['ntrk'][i][-1] - A['ntrk'][i][-1])))
            print('D4 %-38s pT %-6s %s mean %.4f+-%.4f chi2(vs 1) %.1f/%d chi2(vs mean) %.1f slope %+.3f+-%.3f e-3/track  last/first DR %.4f+-%.4f' % (name, lab, r, mu, emu, chi1, g.sum(), c2, 1e3 * q['b'], 1e3 * q['eb'], r4[-1]['lastfirst_double_ratio'], r4[-1]['lastfirst_err']), flush=True)
cmp('lowPU half (npvs<=19)', 'highPU half (npvs>19)', 'high / low pileup half')
cmp('11-15', '>=24', 'highest quartile / (11-15)')
cmp('npvs<=10', '>=24', 'highest quartile / npvs<=10')
cmp('CLOSURE permuted lowPU half', 'CLOSURE permuted highPU half', 'CLOSURE permuted halves')
cmp('CLOSURE permuted npvs<=10', 'CLOSURE permuted >=24', 'CLOSURE permuted highest / npvs<=10')
dz.wcsv('tables/D4_ratio_vs_activity_low_vs_high_pileup.csv', r4)
# ---------- D5 jet-like slopes at fixed pT
r5 = []
jl = d['ucls'] == 0
for tag, s in (('dz<0.05', d['dzmax'] < 0.05), ('dz<0.1', nomp), ('dz<0.2', d['dzmax'] < 0.2), ('no cut', np.ones(n, bool)), ('dz<0.1 lowPU half', nomp & (d['PV_npvs'] <= 19)), ('dz<0.1 highPU half', nomp & (d['PV_npvs'] > 19)), ('dz<0.1 npvs<=12', nomp & (d['PV_npvs'] <= 12))):
    R = md.scan(d, md.PT_EDGES, AE6, mask=s & jl)
    for i in range(5):
        S = md.slopes(R, i)
        if S['r21'] is None: continue
        r5.append(dict(sample=tag, pt='%g-%g' % (md.PT_EDGES[i], md.PT_EDGES[i + 1]), frac_jetlike=float((s & jl & (ip == i)).sum() / max((s & (ip == i)).sum(), 1)), b21=1e3 * S['r21']['b'], b21_err=1e3 * S['r21']['eb'], b31=1e3 * S['r31']['b'], b31_err=1e3 * S['r31']['eb'],
                       boa21=1e3 * S['r21']['b'] / S['r21']['a'], boa31=1e3 * S['r31']['b'] / S['r31']['a'], n_bins=S['r21']['ndf'] + 2))
    print('D5 %-20s ' % tag + ' | '.join('%s: %.2f+-%.2f / %.2f+-%.2f' % (r['pt'], r['b21'], r['b21_err'], r['b31'], r['b31_err']) for r in r5[-5:]), flush=True)
dz.wcsv('tables/D5_jetlike_slopes.csv', r5)
