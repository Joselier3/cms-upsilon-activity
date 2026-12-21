"""Robustness of the 'local activity' effect: Y(3S)/Y(2S) vs near-muon charged activity at fixed PV_ndof and pT."""
import json, numpy as np, upsfit
d = dict(np.load('ups.npz'))
base = d['HLT_Dimuon8_Upsilon_Barrel'] & (abs(d['y']) < 1.2) & (d['pt'] > 8) & (d['pt'] < 28) & d['soft'] & (d['dzmax'] < 0.1)
d = {k: v[base] for k, v in d.items()}
SH = json.load(open('ups_results.json'))['shape']
nd, pt, m, iso = d['PV_ndof'], d['pt'], d['m'], d['isoabs']
def rat(s, **kw):
    q = upsfit.fit(m[s], shape=SH, **kw); v, e = q['v'], q['e']
    return np.array([v['r21'], v['r31']]), np.array([e['r21'], e['r31']])
def split(cells, A, B, minn=15000, **kw):
    out = []; dn = []
    for c in cells:
        sa, sb = c & A, c & B
        if sa.sum() < minn or sb.sum() < minn: continue
        ra, ea = rat(sa, **kw); rb, eb = rat(sb, **kw)
        rr = rb / ra; er = rr * np.hypot(ea / ra, eb / rb)
        r32 = (rb[1] / rb[0]) / (ra[1] / ra[0]); e32 = r32 * np.sqrt(((ea / ra)**2).sum() + ((eb / rb)**2).sum())
        out.append((np.append(rr, r32), np.append(er, e32))); dn.append((nd[sb].mean() - nd[sa].mean(), pt[sb].mean() - pt[sa].mean(), sa.sum() + sb.sum()))
    x = np.array([p[0] for p in out]); e = np.array([p[1] for p in out]); w = (x / e)**2  # relative-error weights: unbiased when error scales with the estimate
    mu = (w * x).sum(0) / w.sum(0); er = np.sqrt((w**2 * e**2).sum(0)) / w.sum(0); c2 = (((x - mu) / e)**2).sum(0)
    dn = np.array(dn); wn = dn[:, 2] / dn[:, 2].sum()
    return dict(rr21=mu[0], e21=er[0], rr31=mu[1], e31=er[1], rr32=mu[2], e32=er[2], chi2=c2.tolist(), ndf=len(out) - 1, d_ndof=float((dn[:, 0] * wn).sum()), d_pt=float((dn[:, 1] * wn).sum()))
def cells(nq, pe=(8, 9, 10, 11.5, 13, 15, 18, 22, 28), extra=None):
    qn = np.quantile(nd, np.linspace(0, 1, nq + 1)); qn[0] = 0; qn[-1] = 1e5
    ex = np.ones(len(nd), bool) if extra is None else extra
    return [ex & (nd >= a) & (nd < b) & (pt >= c) & (pt < e) for a, b in zip(qn[:-1], qn[1:]) for c, e in zip(pe[:-1], pe[1:])]
A = iso <= 0; B = (iso > 0) & (iso < 4)
O = {}
def run(name, *a, **kw):
    r = split(*a, **kw); O[name] = r
    print('%-34s rr21 %.4f+-%.4f  rr31 %.4f+-%.4f  rr32 %.4f+-%.4f (%+.1f sigma) chi2/ndf %.0f/%d  d_ndof %.2f d_pt %.3f' % (name, r['rr21'], r['e21'], r['rr31'], r['e31'], r['rr32'], r['e32'], (r['rr32'] - 1) / r['e32'], r['chi2'][2], r['ndf'], r['d_ndof'], r['d_pt']), flush=True)
rng = np.random.default_rng(1); coin = rng.random(len(nd)) < 0.5
run('closure: random halves', cells(8), coin, ~coin)
run('closure: event odd/even', cells(8), d['event'] % 2 == 0, d['event'] % 2 == 1)
run('nominal 8 ndof bins', cells(8), A, B)
run('24 ndof bins', cells(24), A, B, minn=8000)
run('free signal shape', cells(8), A, B, free_shape=True)
run('cubic background', cells(8), A, B, cubic=True)
run('dose: 0<iso<1', cells(8), A, (iso > 0) & (iso < 1))
run('dose: 1<iso<2', cells(8), A, (iso >= 1) & (iso < 2))
run('dose: 2<iso<4', cells(8), A, (iso >= 2) & (iso < 4))
run('dose: 4<iso<8', cells(8), A, (iso >= 4) & (iso < 8))
run('Run2016G only', cells(8, extra=~d['isH']), A, B); run('Run2016H only', cells(8, extra=d['isH']), A, B)
run('low pileup', cells(8, extra=d['PV_npvs'] < 19), A, B); run('high pileup', cells(8, extra=d['PV_npvs'] >= 19), A, B)
run('no jets pT>20', cells(8, extra=(d['Jet20_awy'] + d['Jet20_tra'] + d['Jet20_tow']) == 0), A, B)
run('dz<0.03, sip<3', cells(8, extra=(d['dzmax'] < 0.03) & (d['sipmax'] < 3)), A, B)
# comparison: soft track-jet (pT>2) counts in regions relative to the Upsilon, same cells
for reg in ('tow', 'tra', 'awy'):
    v = d['SoftActivityJet2_' + reg]
    run('trackjets2 %s >=2 vs 0' % reg, cells(8), v == 0, v >= 2)
json.dump(O, open('ups3_results.json', 'w'), indent=1)
