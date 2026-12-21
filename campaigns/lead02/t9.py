"""Size of the hidden-multiplicity contribution: log-slopes of the ratios vs PV_ndof (per pT bin), times the residual activity difference measured in the PF slice."""
import json, numpy as np, l2, glob, awkward as ak
d = l2.load([]); ic, nc = l2.cells(d); npt = len(l2.PTE) - 1
H = l2.hists(d, ic, nc, np.ones(len(d['m']), bool))
nd = np.array([d['PV_ndof'][ic == c].mean() for c in range(nc)])
R = np.array([[q['v']['r21'], q['v']['r31'], q['e']['r21'], q['e']['r31']] for q in (l2.fit(h=H[c]) for c in range(nc))])
sl = []
for j in range(npt):
    s = np.arange(nc) % npt == j; x = np.log(nd[s]); o = []
    for y, e in ((np.log(R[s, 0]), R[s, 2] / R[s, 0]), (np.log(R[s, 1]), R[s, 3] / R[s, 1]), (np.log(R[s, 1] / R[s, 0]), np.hypot(R[s, 2] / R[s, 0], R[s, 3] / R[s, 1]))):
        w = 1 / e**2; xm = (w * x).sum() / w.sum(); b = (w * (x - xm) * y).sum() / (w * (x - xm)**2).sum(); o.append(b)
    sl.append(o)
sl = np.array(sl); print('d ln(ratio)/d ln(PV_ndof) per pT bin  [2S/1S, 3S/1S, 3S/2S]:'); print(np.round(sl, 3)); msl = sl.mean(0); print('mean over pT bins', np.round(msl, 3))
# finer hidden-multiplicity estimate in the PF slice
a = ak.concatenate([ak.from_parquet(f) for f in sorted(glob.glob('../../cache/lead02_pf/f*/*.parquet'))])
a = a[a.HLT_Dimuon8_Upsilon_Barrel & (abs(a.y) < 1.2) & (a.pt > 8) & (a.pt < 28) & (a.m > 8.7) & (a.m < 11.3)]
dphi = lambda x, y: (x - y + np.pi) % (2 * np.pi) - np.pi
pv = (abs(a.pf_pdgId) == 211) & (abs(a.pf_dz) < 0.2)
def cnt(e0, p0, rot, R=0.3): return ak.to_numpy(ak.sum(pv & (np.hypot(a.pf_eta - e0, dphi(a.pf_phi, p0 + rot)) < R), axis=1))
ue = sum(cnt(a['mu%d_eta' % i], a['mu%d_phi' % i], r) for i in (1, 2) for r in (np.pi / 2, -np.pi / 2)) / 2.0
d1 = np.hypot(a.pf_eta - a.mu1_eta, dphi(a.pf_phi, a.mu1_phi)); d2 = np.hypot(a.pf_eta - a.mu2_eta, dphi(a.pf_phi, a.mu2_phi))
nout = ak.to_numpy(ak.sum(pv & (abs(a.pf_eta) < 2.4) & (d1 > 0.3) & (d2 > 0.3), axis=1))   # all PV charged hadrons outside the two cones
iso = ak.to_numpy(a.mu1_pfRelIso03_chg * a.mu1_pt + a.mu2_pfRelIso03_chg * a.mu2_pt) > 0; nd2 = ak.to_numpy(a.PV_ndof)
edges = np.quantile(nd2, np.linspace(0, 1, 13)); out = []
for nm, v in (('rotated cones (+-90 deg)', ue), ('all PV charged hadrons outside the cones, |eta|<2.4', nout)):
    rs, es = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        s = (nd2 >= lo) & (nd2 <= hi); A, B = s & ~iso, s & iso
        if A.sum() < 50: continue
        r = v[B].mean() / v[A].mean() / (nd2[B].mean() / nd2[A].mean())   # corrected for the residual ndof difference inside the bin
        rs.append(r); es.append(r * np.hypot(v[A].std() / np.sqrt(A.sum()) / v[A].mean(), v[B].std() / np.sqrt(B.sum()) / v[B].mean()))
    rs, es = np.array(rs), np.array(es); w = 1 / es**2; m, e = (w * rs).sum() / w.sum(), 1 / np.sqrt(w.sum())
    print('%s: (iso>0)/(iso=0) at fixed PV_ndof (12 bins, ndof-corrected) = %.3f +- %.3f' % (nm, m, e)); out.append((nm, float(m), float(e)))
for nm, m, e in out:
    print('  -> predicted double ratios from hidden multiplicity (%s): 2S/1S %.4f  3S/1S %.4f  3S/2S %.4f (+- %.4f)' % (nm, *(np.exp(msl * np.log(m))), abs(msl[2]) * e / m))
json.dump(dict(slopes=sl.tolist(), mean=msl.tolist(), hidden=out), open('t9.json', 'w'), indent=1)
