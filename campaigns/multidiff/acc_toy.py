"""Toy acceptance ratios A(nS)/A(1S) for unpolarised Upsilon -> mu mu in the pT slices (flat in pT inside a slice re-weighted to a falling spectrum, |y|<1.2).
Cuts scanned: muon pT > 3.0 / 3.5 / 4.0 GeV with |eta| < 1.6 (rough stand-in for the L1 barrel seed + soft-muon reach). No detector simulation."""
import numpy as np, csv
rng = np.random.default_rng(1); MMU = 0.105658; M = {'1S': 9.4603, '2S': 10.0233, '3S': 10.3552}
def acc(m, lo, hi, ptcut, etacut=1.6, n=400000):
    pt = lo + (hi - lo) * rng.random(n); w = pt**-4.0            # falling spectrum weight inside the slice
    y = rng.uniform(-1.2, 1.2, n); phi = rng.uniform(0, 2 * np.pi, n)
    mt = np.sqrt(m * m + pt * pt); E = mt * np.cosh(y); pz = mt * np.sinh(y); px, py = pt * np.cos(phi), pt * np.sin(phi)
    ct = rng.uniform(-1, 1, n); ph = rng.uniform(0, 2 * np.pi, n); p = np.sqrt(m * m / 4 - MMU**2); st = np.sqrt(1 - ct * ct)
    q = np.array([p * st * np.cos(ph), p * st * np.sin(ph), p * ct]); e0 = m / 2
    b = np.array([px, py, pz]) / E; g = E / m; b2 = (b**2).sum(0); ok = np.ones(n, bool)
    for sgn in (1, -1):
        k = sgn * q; bp = (b * k).sum(0); f = (g - 1) * bp / b2 + g * e0; l = k + f * b
        lpt = np.hypot(l[0], l[1]); leta = np.arcsinh(l[2] / lpt); ok &= (lpt > ptcut) & (abs(leta) < etacut)
    return (w * ok).sum() / w.sum()
rows = []
for lo, hi in ((8, 9), (9, 11), (11, 15), (15, 20), (20, 50)):
    for c in (3.0, 3.5, 4.0):
        a = {k: acc(m, lo, hi, c) for k, m in M.items()}
        rows.append(dict(pt_lo=lo, pt_hi=hi, muon_pt_cut=c, A_1S=round(a['1S'], 4), A2S_over_A1S=round(a['2S'] / a['1S'], 4), A3S_over_A1S=round(a['3S'] / a['1S'], 4)))
        print(rows[-1])
with open('tables/M2_toy_acceptance_ratios.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, rows[0].keys()); w.writeheader(); w.writerows(rows)
