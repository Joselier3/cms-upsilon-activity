"""Noise-free background-injection closure: add a smooth (exp-quartic) fit of the displaced-dimuon mass shape to the iso=0 histograms."""
import json, numpy as np, l2
from iminuit import Minuit
d = l2.load(['mu1_ichg', 'mu2_ichg', 'mu1_dxysig', 'mu2_dxysig'])
chg = d['mu1_ichg'] + d['mu2_ichg']; A, B = chg <= 0, chg > 0
T = B & (np.minimum(d['mu1_dxysig'], d['mu2_dxysig']) > 3.0)
npt = len(l2.PTE) - 1
ic, nc = l2.cells(d); HA = l2.hists(d, ic, nc, A); HB = l2.hists(d, ic, nc, B); HT = l2.hists(d, ic, nc, T)
X = l2.XX
def smooth(h):
    def nll(a, c1, c2, c3, c4):
        mu = np.exp(a + c1 * X + c2 * X**2 + c3 * X**3 + c4 * X**4); return 2 * np.sum(mu - h * np.log(mu))
    m = Minuit(nll, a=np.log(max(h.mean(), 1)), c1=0, c2=0, c3=0, c4=0); m.errordef = 1; m.migrad()
    v = m.values; mu = np.exp(v['a'] + v['c1'] * X + v['c2'] * X**2 + v['c3'] * X**3 + v['c4'] * X**4)
    return mu, m.fval, list(v)
shapes = []
for j in range(npt):
    h = HT.reshape(-1, npt, l2.NB)[:, j].sum(0); mu, c2, v = smooth(h); shapes.append(mu / mu.sum())
    print('pT bin %d template N %d  exp-quartic chi2 %.0f/%d  coeffs %s' % (j, h.sum(), c2, l2.NB - 5, np.round(v[1:], 3)))
out = {}
for target in (1.0, 2.0, 4.0):
    xs = []
    for c in range(nc):
        if HA[c].sum() < 8000: continue
        qa = l2.fit(h=HA[c]); qb = l2.fit(h=HB[c]); w3 = abs(l2.CEN - l2.M3 * 0.9988) < 0.15
        bs_b = qb['parts'][3][w3].sum() / qb['parts'][2][w3].sum(); bs_a = qa['parts'][3][w3].sum() / qa['parts'][2][w3].sum()
        sh = shapes[c % npt]; k = max(target * bs_b - bs_a, 0) * qa['parts'][2][w3].sum() / sh[w3].sum()
        qi = l2.fit(h=HA[c] + k * sh)
        xs.append([qi['v']['r21'] / qa['v']['r21'], qi['v']['r31'] / qa['v']['r31'], (qi['v']['r31'] / qi['v']['r21']) / (qa['v']['r31'] / qa['v']['r21']), HA[c].sum()])
    x = np.array(xs); w = x[:, 3]; m = (x[:, :3] * w[:, None]).sum(0) / w.sum(); sd = np.sqrt((((x[:, :3] - m) ** 2) * w[:, None]).sum(0) / w.sum())
    print('smooth injection to %.0fx the iso>0 B/S: fitted/original 2S/1S %.4f  3S/1S %.4f  3S/2S %.4f  (cell-to-cell rms %.4f %.4f %.4f)' % (target, *m, *sd))
    out['x%g' % target] = dict(m=m.tolist(), rms=sd.tolist())
json.dump(out, open('t6b.json', 'w'), indent=1)
