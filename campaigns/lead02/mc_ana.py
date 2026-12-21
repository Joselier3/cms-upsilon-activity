"""MC: isolation of Upsilon(1S) muons in Y2S->Y1S pipi, Y3S->Y1S pipi and Z->Upsilon(nS) gamma samples, same selection as data."""
import awkward as ak, numpy as np, glob, json
MMU = 0.105658
def load(rec):
    a = ak.concatenate([ak.from_parquet(f) for f in sorted(glob.glob(f'../../cache/lead02_mc/{rec}/*.parquet'))])
    mu = ak.zip({k[5:]: a[k] for k in a.fields if k.startswith('Muon_')})
    mu = mu[(mu.pt > 3) & (abs(mu.eta) < 2.4) & mu.softId & (abs(mu.dz) < 0.1)]
    c = ak.combinations(mu, 2, fields=['a', 'b'])
    px = c.a.pt * np.cos(c.a.phi) + c.b.pt * np.cos(c.b.phi); py = c.a.pt * np.sin(c.a.phi) + c.b.pt * np.sin(c.b.phi); pz = c.a.pt * np.sinh(c.a.eta) + c.b.pt * np.sinh(c.b.eta)
    e = np.sqrt((c.a.pt * np.cosh(c.a.eta))**2 + MMU**2) + np.sqrt((c.b.pt * np.cosh(c.b.eta))**2 + MMU**2)
    m = np.sqrt(np.maximum(e**2 - px**2 - py**2 - pz**2, 0)); pt = np.sqrt(px**2 + py**2); y = 0.5 * np.log((e + pz) / (e - pz))
    ok = (m > 8.7) & (m < 11.3) & (c.a.charge * c.b.charge < 0) & (c.a.genPartIdx >= 0) & (c.b.genPartIdx >= 0)
    best = ak.argmax(ak.where(ok, pt, -1.0), axis=1, keepdims=True); has = ak.any(ok, axis=1)
    f = lambda x: ak.to_numpy(ak.flatten(x[best][has]))
    d = dict(m=f(m), pt=f(pt), y=f(y), ndof=ak.to_numpy(a.PV_ndof[has]), npvs=ak.to_numpy(a.PV_npvs[has]), t8=ak.to_numpy(a.HLT_Dimuon8_Upsilon_Barrel[has]), t13=ak.to_numpy(a.HLT_Dimuon13_Upsilon[has]))
    for k in ('pt', 'eta', 'phi'):
        d['a_' + k] = f(c.a[k]); d['b_' + k] = f(c.b[k])
    for k, nm in (('pfRelIso03_chg', 'chg'), ('pfRelIso03_all', 'all'), ('miniPFRelIso_chg', 'mini'), ('tkRelIso', 'tk'), ('pfRelIso04_all', 'all04')):
        d['a_' + nm] = f(c.a[k] * c.a.pt); d['b_' + nm] = f(c.b[k] * c.b.pt)
    la = d['a_pt'] >= d['b_pt']
    for nm in ('chg', 'all', 'mini', 'tk'):
        d['l_' + nm] = np.where(la, d['a_' + nm], d['b_' + nm]); d['t_' + nm] = np.where(la, d['b_' + nm], d['a_' + nm])
    return d
S = {'2S->1Spipi': '73734', '3S->1Spipi': '73736', 'Z->Y1S gamma': '75550', 'Z->Y2S gamma': '75552', 'Z->Y3S gamma': '75554'}
D = {k: load(v) for k, v in S.items()}
O = {}
def eff(x): 
    n = len(x); p = x.mean() if n else np.nan; return p, np.sqrt(p * (1 - p) / max(n, 1))
print('=== transition samples: selection as data (trigger Dimuon8_Upsilon_Barrel, |y|<1.2, 8<pT<28)')
for k in ('2S->1Spipi', '3S->1Spipi'):
    d = D[k]; s0 = d['t8'] & (abs(d['y']) < 1.2) & (d['pt'] > 8) & (d['pt'] < 28)
    print(k, 'selected', s0.sum(), ' mass mean %.4f rms %.4f' % (d['m'][s0].mean(), d['m'][s0].std()), ' <ndof> %.1f <npvs> %.1f' % (d['ndof'][s0].mean(), d['npvs'][s0].mean()))
    O[k] = {}
    for lo, hi in ((8, 11.5), (11.5, 18), (18, 28)):
        s = s0 & (d['pt'] >= lo) & (d['pt'] < hi)
        r = dict(n=int(s.sum()), any=eff((d['l_chg'][s] + d['t_chg'][s]) > 0), lead=eff(d['l_chg'][s] > 0), trail=eff(d['t_chg'][s] > 0), lead_tk=eff(d['l_tk'][s] > 0), trail_tk=eff(d['t_tk'][s] > 0),
                 lead_mini=eff(d['l_mini'][s] > 0), trail_mini=eff(d['t_mini'][s] > 0))
        O[k]['%g-%g' % (lo, hi)] = r
        print('   pT %4g-%4g n=%6d  P(chg>0): any %.3f+-%.3f lead %.3f+-%.3f trail %.3f+-%.3f | lead-trail %.3f | tkIso>0 lead %.3f trail %.3f | mini lead %.3f trail %.3f' % (
            lo, hi, r['n'], *r['any'], *r['lead'], *r['trail'], r['lead'][0] - r['trail'][0], r['lead_tk'][0], r['trail_tk'][0], r['lead_mini'][0], r['trail_mini'][0]))
print('=== Z -> Upsilon(nS) gamma: identical surroundings, three masses (Upsilon pT ~ 30-60, no trigger requirement)')
for k in ('Z->Y1S gamma', 'Z->Y2S gamma', 'Z->Y3S gamma'):
    d = D[k]; O[k] = {}
    for lo, hi in ((20, 35), (35, 50), (50, 80)):
        s = (abs(d['y']) < 1.2) & (d['pt'] >= lo) & (d['pt'] < hi)
        chg = d['l_chg'][s] + d['t_chg'][s]; neu = np.maximum(d['l_all'][s] - d['l_chg'][s], 0) + np.maximum(d['t_all'][s] - d['t_chg'][s], 0)
        r = dict(n=int(s.sum()), chg=eff(chg > 0), neu=eff(neu > 1e-3), tk=eff((d['l_tk'][s] + d['t_tk'][s]) > 0), mean_m=float(d['m'][s].mean()), ndof=float(d['ndof'][s].mean()))
        dphi = (d['a_phi'][s] - d['b_phi'][s] + np.pi) % (2 * np.pi) - np.pi; r['drmm'] = float(np.mean(np.hypot(d['a_eta'][s] - d['b_eta'][s], dphi)))
        O[k]['%g-%g' % (lo, hi)] = r
        print('  %s pT %g-%g n=%6d <m> %.3f <dRmm> %.2f <ndof> %.1f  P(chg>0) %.4f+-%.4f  P(neu>0) %.4f+-%.4f  P(tkIso>0) %.4f+-%.4f' % (k, lo, hi, r['n'], r['mean_m'], r['drmm'], r['ndof'], *r['chg'], *r['neu'], *r['tk']))
json.dump(O, open('mc_ana.json', 'w'), indent=1, default=float)
np.savez('mc_reduced.npz', **{k.replace('->', '_').replace(' ', '_') + '__' + q: v for k, d in D.items() for q, v in d.items()})
