"""Second-level Upsilon tests: local (near-muon) activity and jets at fixed PV_ndof and pT; pileup control at fixed pT."""
import json, numpy as np, upsfit
d = dict(np.load('ups.npz'))
base = d['HLT_Dimuon8_Upsilon_Barrel'] & (abs(d['y']) < 1.2) & (d['pt'] > 8) & d['soft'] & (d['dzmax'] < 0.1)
d = {k: v[base] for k, v in d.items()}
R = json.load(open('ups_results.json')); SH = R['shape']
nd, pt, m = d['PV_ndof'], d['pt'], d['m']
def rat(s):
    q = upsfit.fit(m[s], shape=SH); v, e = q['v'], q['e']
    return np.array([v['r21'], v['r31']]), np.array([e['r21'], e['r31']])
def combine(pairs):
    """pairs: list of (ratio-of-ratios, err) arrays -> weighted mean, error, chi2/ndf"""
    x = np.array([p[0] for p in pairs]); e = np.array([p[1] for p in pairs]); w = 1 / e**2
    mu = (w * x).sum(0) / w.sum(0); return mu, 1 / np.sqrt(w.sum(0)), (((x - mu) / e)**2).sum(0), len(pairs) - 1
def split(cells, a_of, b_of, minn=20000):
    out = []
    for c in cells:
        sa, sb = c & a_of, c & b_of
        if sa.sum() < minn or sb.sum() < minn: continue
        ra, ea = rat(sa); rb, eb = rat(sb)
        rr = rb / ra; er = rr * np.hypot(ea / ra, eb / rb)
        r32a, r32b = ra[1] / ra[0], rb[1] / rb[0]
        e32 = (r32b / r32a) * np.sqrt((ea / ra)[0]**2 + (ea / ra)[1]**2 + (eb / rb)[0]**2 + (eb / rb)[1]**2)  # ignores +corr of r21,r31: conservative
        out.append((np.append(rr, r32b / r32a), np.append(er, e32)))
    return combine(out)
O = {}
qn = np.quantile(nd, np.linspace(0, 1, 9)); qn[0] = 0; qn[-1] = 1e5
PTF = [8, 9, 10, 11.5, 13, 15, 18, 22, 28]
PTC = {'pt8_11.5': (8, 11.5), 'pt11.5_18': (11.5, 18), 'pt18_28': (18, 28)}
for name, (plo, phi_) in PTC.items():
    pe = [p for p in PTF if plo <= p <= phi_]
    cells = [(nd >= a) & (nd < b) & (pt >= c) & (pt < e) for a, b in zip(qn[:-1], qn[1:]) for c, e in zip(pe[:-1], pe[1:])]
    tests = {'iso>0(<4) vs iso=0': (d['isoabs'] <= 0, (d['isoabs'] > 0) & (d['isoabs'] < 4)),
             'awayjet20>=1 vs 0': (d['Jet20_awy'] == 0, d['Jet20_awy'] >= 1),
             'transjet20>=1 vs 0': (d['Jet20_tra'] == 0, d['Jet20_tra'] >= 1),
             'towjet20>=1 vs 0': (d['Jet20_tow'] == 0, d['Jet20_tow'] >= 1),
             'anyjet20>=1 vs 0': ((d['Jet20_awy'] + d['Jet20_tra'] + d['Jet20_tow']) == 0, (d['Jet20_awy'] + d['Jet20_tra'] + d['Jet20_tow']) >= 1),
             'npvs>=median vs <': (d['PV_npvs'] < np.median(d['PV_npvs']), d['PV_npvs'] >= np.median(d['PV_npvs']))}
    for tn, (a, b) in tests.items():
        mu, er, c2, ndf = split(cells, a, b)
        O[name + ' | ' + tn] = dict(rr21=mu[0], e21=er[0], rr31=mu[1], e31=er[1], rr32=mu[2], e32=er[2], chi2=list(map(float, c2)), ndf=ndf)
        print('%-34s rr21 %.4f+-%.4f (%+.1f)  rr31 %.4f+-%.4f (%+.1f)  rr32 %.4f+-%.4f (%+.1f)  chi2 %s/%d' % (name + ' | ' + tn, mu[0], er[0], (mu[0] - 1) / er[0], mu[1], er[1], (mu[1] - 1) / er[1], mu[2], er[2], (mu[2] - 1) / er[2], np.round(c2, 0), ndf), flush=True)
# ndof slope with jets vetoed (underlying-event only) vs with >=1 jet, pT 10-15
for tn, s in {'nojet20': (d['Jet20_awy'] + d['Jet20_tra'] + d['Jet20_tow']) == 0, 'jet20': (d['Jet20_awy'] + d['Jet20_tra'] + d['Jet20_tow']) >= 1}.items():
    rows = []
    for a, b in zip(qn[:-1], qn[1:]):
        c = s & (nd >= a) & (nd < b) & (pt >= 10) & (pt < 15)
        r, e = rat(c); rows.append(dict(mean=float(nd[c].mean()), n=int(c.sum()), r21=r[0], e21=e[0], r31=r[1], e31=e[1], meanpt=float(pt[c].mean())))
    O['ndof_pt10_15_' + tn] = rows
    print(tn, [(round(x['mean'], 1), round(x['r21'], 4), round(x['e21'], 4), round(x['r31'], 4), round(x['e31'], 4), round(x['meanpt'], 2)) for x in rows])
json.dump(O, open('ups2_results.json', 'w'), indent=1)
