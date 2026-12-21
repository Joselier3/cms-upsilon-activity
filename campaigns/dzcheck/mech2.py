"""Mechanism, part 2: (1) kappa(N) = d ln(P_hi/P_lo)/d s2 in 6 activity bins per pT slice, straight-line fit in N, predicted bias of R21, R31 in each of the 12 activity bins of the nominal sample;
(2) test of the prediction on the states themselves: ln R(N, pileup bin k) = alpha(N) + lambda * kappa(N) ds2 (npvs_k - 1)/(npvs_hi - npvs_lo); lambda = 1 if the prediction is right, 0 if there is no such bias;
(3) headline numbers after dividing out the predicted bias; (4) kappa separately for events with / without a hadron near a muon (lead-02b)."""
import numpy as np, pickle, dz, md
d = dz.load(['m', 'pt', 'PV_ndof', 'PV_npvs', 'dz1', 'dz2', 'mu1_pt', 'mu2_pt', 'iso']); pas = d['dzmax'] < 0.1
s2 = d['mu1_pt'].astype(float)**2 + d['mu2_pt'].astype(float)**2; m = d['m']
AE = md.qedges(d['PV_ndof'][pas], 12); ia = np.clip(np.searchsorted(AE, d['PV_ndof'], side='right') - 1, 0, 11); ntrk = md.ntrk(d['PV_ndof']); pu = dz.pubin(d)
W = [(9.33, 9.57), (9.89, 10.13), (10.22, 10.46)]; SB = [(8.70, 9.00), (10.70, 11.30)]
inw = [(m > a) & (m < b) for a, b in W]; insb = [(m > a) & (m < b) for a, b in SB]; msb = [np.mean(x) for x in SB]
def nsig(sel, idx, nb, j=0):
    c = lambda s: np.bincount(idx[sel & s], minlength=nb).astype(float)
    nw = c(inw[j]); nl = c(insb[0]) / 0.30; nh = c(insb[1]) / 0.60; t = (np.mean(W[j]) - msb[0]) / (msb[1] - msb[0]); w = W[j][1] - W[j][0]
    return nw - w * ((1 - t) * nl + t * nh), nw + w**2 * ((1 - t)**2 * nl / 0.30 + t**2 * nh / 0.60)
lo = d['PV_npvs'] <= 15; hi = d['PV_npvs'] >= 24
def kappa(sl, nN, extra=None):
    """kappa and error in nN activity bins (groups of the 12), 5 s2 quintiles"""
    e = sl if extra is None else sl & extra
    qs = np.quantile(s2[sl & inw[0]], np.linspace(0, 1, 6)); qs[0] = 0; qs[-1] = 1e9; ib = np.clip(np.searchsorted(qs, s2, side='right') - 1, 0, 4); iN = ia // (12 // nN); idx = iN * 5 + ib
    xs = np.array([s2[sl & inw[0] & (ib == b)].mean() for b in range(5)]); o = {t: (nsig(e & p & pas, idx, nN * 5), nsig(sl & p, ib, 5)) for t, p in (('hi', hi), ('lo', lo))}
    K = []
    for a in range(nN):
        L = np.zeros(5); eL = np.zeros(5)
        for b in range(5):
            L[b] = np.log(o['hi'][0][0][a * 5 + b] / o['hi'][1][0][b]) - np.log(o['lo'][0][0][a * 5 + b] / o['lo'][1][0][b])
            eL[b] = np.sqrt(sum(o[t][0][1][a * 5 + b] / o[t][0][0][a * 5 + b]**2 for t in ('hi', 'lo')))
        q = md.linfit(xs, L, eL); K.append((q['b'], q['eb'], q['chi2']))
    return np.array(K)
P3 = pickle.load(open('d3.pkl', 'rb')); keep = P3['keep']; R3 = {r['sample']: r for r in P3['rows']}
rows = []; lam = []; BIAS = {}; BALT = {}; KAP = {}; brow = []
for i in range(5):
    plo, phi = md.PT_EDGES[i], md.PT_EDGES[i + 1]; sl = (d['pt'] >= plo) & (d['pt'] < phi); lab = '%g-%g' % (plo, phi)
    pe = np.linspace(plo, phi, 5) if phi < 50 else np.array([20, 23, 27, 33, 50.]); ds = []; wts = []
    for a, b in zip(pe[:-1], pe[1:]):
        ss = sl & (d['pt'] >= a) & (d['pt'] < b); mm = [s2[ss & w].mean() for w in inw]; ds.append([mm[1] - mm[0], mm[2] - mm[0]]); wts.append((ss & inw[0]).sum())
    DS = np.average(np.array(ds), axis=0, weights=wts)
    dnpv = d['PV_npvs'][sl & hi].mean() - d['PV_npvs'][sl & lo].mean(); F = (d['PV_npvs'][sl & pas].mean() - 1) / dnpv
    K = kappa(sl, 6); x6 = np.array([ntrk[sl & pas & inw[0] & (ia // 2 == a)].mean() for a in range(6)]); q = md.linfit(x6, K[:, 0], K[:, 1])
    x12 = keep['all'][1]['ntrk'][i]; k12 = q['a'] + q['b'] * x12; ek12 = np.sqrt(q['ea']**2 + x12**2 * q['eb']**2 + 2 * x12 * q['cov'])
    BIAS[i] = {r: (np.exp(F * k12 * DS[j]), F * ek12 * DS[j]) for j, r in enumerate(('r21', 'r31'))}
    kalt = np.interp(x12, x6, K[:, 0]); BALT[i] = {r: np.exp(F * kalt * DS[j]) for j, r in enumerate(('r21', 'r31'))}; KAP[i] = dict(x6=x6, K=K, x12=x12, k12=k12, kalt=kalt, DS=DS, F=F)
    # error of the bias on last/first from the straight-line fit: only the slope matters
    for j, r in enumerate(('r21', 'r31')):
        blf = np.exp(F * q['b'] * (x12[-1] - x12[0]) * DS[j]); eblf = F * q['eb'] * (x12[-1] - x12[0]) * DS[j]
        brow.append(dict(pt=lab, ratio='R' + r[1:], ds2=DS[j], F=F, kappa_6bins_1e3=' '.join('%.2f+-%.2f' % (1e3 * a, 1e3 * b) for a, b, c in K), kappa_line_chi2=q['chi2'], bias_first_bin=BIAS[i][r][0][0], bias_first_err=BIAS[i][r][1][0], bias_last_bin=BIAS[i][r][0][-1], bias_last_err=BIAS[i][r][1][-1], bias_on_lastfirst=blf, bias_on_lastfirst_err=eblf))
        print('pT %s %s: ds2 %.1f F %.2f kappa(6 bins)[1e-3] %s line chi2 %.1f/4 | bias first bin %.4f+-%.4f last bin %.4f+-%.4f | bias on last/first %.4f+-%.4f' % (lab, r, DS[j], F, brow[-1]['kappa_6bins_1e3'], q['chi2'], BIAS[i][r][0][0], BIAS[i][r][1][0], BIAS[i][r][0][-1], BIAS[i][r][1][-1], blf, eblf), flush=True)
    # (2) lambda fit over the five pileup bins
    npk = np.array([d['PV_npvs'][sl & pas & (pu == k)].mean() for k in range(5)])
    for j, (r, e) in enumerate((('r21', 'e21'), ('r31', 'e31'))):
        for tagc, pre in (('data', ''), ('CLOSURE permuted pileup', 'CLOSURE permuted ')):
            Y = np.array([np.log(keep[pre + p][1][r][i]) for p in dz.PUN]); E = np.array([keep[pre + p][1][e][i] / keep[pre + p][1][r][i] for p in dz.PUN])       # [5, 12]
            X = k12[None, :] * DS[j] * (npk[:, None] - 1) / dnpv; w = 1 / E**2
            xb = (w * X).sum(0) / w.sum(0); yb = (w * Y).sum(0) / w.sum(0)                   # profile alpha(N)
            sxx = (w * (X - xb)**2).sum(); l = (w * (X - xb) * (Y - yb)).sum() / sxx; el = 1 / np.sqrt(sxx)
            chi0 = (w * (Y - yb)**2).sum(); chi1 = (w * (Y - yb - l * (X - xb))**2).sum()
            lam.append(dict(pt=lab, ratio='R' + r[1:], sample=tagc, lam=l, lam_err=el, chi2_lambda0=chi0, chi2_best=chi1, chi2_lambda1=(w * (Y - yb - (X - xb))**2).sum(), ndf=48))
            print('   lambda %s %s %-24s %.2f+-%.2f  chi2: lambda=0 %.1f, lambda=1 %.1f, best %.1f (ndf 47)' % (lab, r, tagc, l, el, chi0, lam[-1]['chi2_lambda1'], chi1), flush=True)
for tagc in ('data', 'CLOSURE permuted pileup'):
    for r in ('R21', 'R31'):
        v = [(x['lam'], x['lam_err']) for x in lam if x['sample'] == tagc and x['ratio'] == r]; mu, e, c2 = md.wmean(*zip(*v)); lam.append(dict(pt='all slices combined', ratio=r, sample=tagc, lam=mu, lam_err=e, chi2_best=c2, ndf=4))
        print('lambda combined %s %-24s %.2f+-%.2f (chi2 between slices %.1f/4)' % (r, tagc, mu, e, c2))
dz.wcsv('tables/D4_mechanism_bias_prediction.csv', brow); dz.wcsv('tables/D4_mechanism_lambda_test.csv', lam)
# (3) corrected headline numbers
Rs = keep['all'][1]; Ri = keep['all'][0]; crow = []
for j, (r, e) in enumerate((('r21', 'e21'), ('r31', 'e31'))):
    for i in range(5):
        lab = '%g-%g' % (md.PT_EDGES[i], md.PT_EDGES[i + 1]); b, eb = BIAS[i][r]; x = Rs['ntrk'][i]
        q0 = md.linfit(x, Rs[r][i], Rs[e][i]); q1 = md.linfit(x, Rs[r][i] / b, Rs[e][i] / b)
        q2 = md.linfit(x, Rs[r][i] / BALT[i][r], Rs[e][i] / BALT[i][r])
        crow.append(dict(pt=lab, ratio='R' + r[1:], b_alt_1e3=1e3 * q2['b'], boa_alt_1e3=1e3 * q2['b'] / q2['a'], lastfirst_alt=Rs[r][i][-1] / Rs[r][i][0] * BALT[i][r][0] / BALT[i][r][-1], b_nominal_1e3=1e3 * q0['b'], b_stat=1e3 * q0['eb'], b_corrected_1e3=1e3 * q1['b'], boa_nominal_1e3=1e3 * q0['b'] / q0['a'], boa_corrected_1e3=1e3 * q1['b'] / q1['a'], a_nominal=q0['a'], a_corrected=q1['a'],
                         lastfirst_nominal=Rs[r][i][-1] / Rs[r][i][0], lastfirst_corrected=Rs[r][i][-1] / Rs[r][i][0] * b[0] / b[-1], rel_change_of_slope_pct=100 * (q1['b'] / q0['b'] - 1), rel_change_of_boa_pct=100 * (q1['b'] / q1['a'] / (q0['b'] / q0['a']) - 1)))
        print('   alt (interpolated kappa): b %.3f b/a %.2f last/first %.4f' % (1e3 * q2['b'], 1e3 * q2['b'] / q2['a'], crow[-1]['lastfirst_alt']))
        print('corrected %s %s: b %.3f -> %.3f (%.0f%%), b/a %.2f -> %.2f (%.0f%%), a %.4f -> %.4f, last/first %.4f -> %.4f' % (lab, r, 1e3 * q0['b'], 1e3 * q1['b'], crow[-1]['rel_change_of_slope_pct'], crow[-1]['boa_nominal_1e3'], crow[-1]['boa_corrected_1e3'], crow[-1]['rel_change_of_boa_pct'], q0['a'], q1['a'], crow[-1]['lastfirst_nominal'], crow[-1]['lastfirst_corrected']))
    # pT-inclusive: N1-weighted sum of the slices, with and without the correction (compared with the direct inclusive fit)
    n1 = Rs['n1']; num0 = (n1 * Rs[r]).sum(0) / n1.sum(0); num1 = (n1 * Rs[r] / np.array([BIAS[i][r][0] for i in range(5)])).sum(0) / n1.sum(0)
    num2 = (n1 * Rs[r] / np.array([BALT[i][r] for i in range(5)])).sum(0) / n1.sum(0); print('   alt inclusive last/first %.4f' % (num2[-1] / num2[0]))
    x = Ri['ntrk'][0]; q0 = md.linfit(x, num0, Ri[e][0]); q1 = md.linfit(x, num1, Ri[e][0])
    crow.append(dict(pt='8-50', ratio='R' + r[1:], b_nominal_1e3=1e3 * q0['b'], b_corrected_1e3=1e3 * q1['b'], boa_nominal_1e3=1e3 * q0['b'] / q0['a'], boa_corrected_1e3=1e3 * q1['b'] / q1['a'], lastfirst_nominal=num0[-1] / num0[0], lastfirst_corrected=num1[-1] / num1[0], lastfirst_direct_fit=Ri[r][0][-1] / Ri[r][0][0], lastfirst_alt=num2[-1] / num2[0], rel_change_of_slope_pct=100 * (q1['b'] / q0['b'] - 1)))
    print('corrected 8-50 %s: last/first (sum of slices) %.4f -> %.4f [direct inclusive fit %.4f]; b %.3f -> %.3f' % (r, num0[-1] / num0[0], num1[-1] / num1[0], Ri[r][0][-1] / Ri[r][0][0], 1e3 * q0['b'], 1e3 * q1['b']))
# M3: the same weights applied to the activity distribution of the passing Y(1S) (proxy for the 2S, 3S distributions): shift of the mean
ip = np.searchsorted(md.PT_EDGES, d['pt'], side='right') - 1
for lab, sel in [('8-50', pas & (ip >= 0) & (ip < 5))] + [('%g-%g' % (md.PT_EDGES[i], md.PT_EDGES[i + 1]), pas & (ip == i)) for i in range(5)]:
    o = dict(pt=lab, ratio='M3 mean-activity differences')
    for j, (r, nm) in enumerate((('r21', 'd12'), ('r31', 'd13'))):
        s = sel & inw[0]; w = np.ones(s.sum()); ii = ip[s]; aa = ia[s]
        for i in range(5): w[ii == i] = BIAS[i][r][0][aa[ii == i]]
        nt = ntrk[s]; shift = nt.mean() - (nt * w).sum() / w.sum(); o['fake_' + nm] = shift
        for i in range(5): w[ii == i] = BALT[i][r][aa[ii == i]]
        o['fake_' + nm + '_alt'] = nt.mean() - (nt * w).sum() / w.sum()            # the selection moves the excited state's mean DOWN by this -> fakes a positive 1S - nS
    crow.append(o); print('M3 %s: predicted fake 1S-2S %+.3f (alt %+.3f), 1S-3S %+.3f (alt %+.3f) tracks' % (lab, o['fake_d12'], o['fake_d12_alt'], o['fake_d13'], o['fake_d13_alt']))
dz.wcsv('tables/D4_mechanism_corrected_headlines.csv', crow)
# (4) lead-02b: does kappa differ between iso>0 and iso=0 at the same activity?
B = d['iso'] > 0; irow = []
for plo, phi in ((8, 11), (11, 15), (15, 28)):
    sl = (d['pt'] >= plo) & (d['pt'] < phi); KA = kappa(sl, 3, ~B); KB = kappa(sl, 3, B); mm = [s2[sl & w].mean() for w in inw]; ds32 = mm[2] - mm[1]
    F = (d['PV_npvs'][sl & pas].mean() - 1) / (d['PV_npvs'][sl & hi].mean() - d['PV_npvs'][sl & lo].mean())
    for a in range(3):
        dk = KB[a, 0] - KA[a, 0]; edk = np.hypot(KB[a, 1], KA[a, 1]); irow.append(dict(pt='%g-%g' % (plo, phi), activity_third=a + 1, kappa_iso0_1e3=1e3 * KA[a, 0], kappa_isopos_1e3=1e3 * KB[a, 0], diff_1e3=1e3 * dk, diff_err_1e3=1e3 * edk, ds2_3S_minus_2S=ds32, predicted_bias_of_double_ratio_R32=np.exp(F * dk * ds32), err=F * edk * ds32))
        print('iso pT %g-%g third %d: kappa iso=0 %.2f iso>0 %.2f diff %.2f+-%.2f e-3 -> bias on DR(3S/2S) %.4f+-%.4f' % (plo, phi, a + 1, 1e3 * KA[a, 0], 1e3 * KB[a, 0], 1e3 * dk, 1e3 * edk, irow[-1]['predicted_bias_of_double_ratio_R32'], irow[-1]['err']))
v, e = np.array([r['predicted_bias_of_double_ratio_R32'] for r in irow]), np.array([r['err'] for r in irow]); mu, emu, c2 = md.wmean(v, e); print('iso: mean predicted bias of the lead-02b double ratio %.4f+-%.4f (chi2 %.1f/8)' % (mu, emu, c2))
irow.append(dict(pt='all', activity_third='mean', predicted_bias_of_double_ratio_R32=mu, err=emu)); dz.wcsv('tables/D4_mechanism_lead02_iso.csv', irow)
pickle.dump(dict(KAP=KAP, BALT=BALT, BIAS=BIAS, brow=brow, lam=lam, crow=crow, irow=irow), open('mech2.pkl', 'wb'))
