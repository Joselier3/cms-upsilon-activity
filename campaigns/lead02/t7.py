"""Additive (extra accompanying particles) versus multiplicative (density-proportional deficit) test.
Per cell: mu_s = ln(1 + N_s(iso>0)/N_s(iso=0)) is the Poisson-equivalent mean number of charged PV candidates in the two cones for state s.
Additive hypothesis: mu_2S - mu_3S constant versus PV_ndof.  Multiplicative: (mu_2S - mu_3S)/mu_2S constant."""
import json, numpy as np, l2
d = l2.load(['mu1_ichg', 'mu2_ichg', 'SoftActivityJetNjets2', 'SoftActivityJetHT', 'nJet'])
chg = d['mu1_ichg'] + d['mu2_ichg']; A, B = chg <= 0, chg > 0
NQ = 8; npt = len(l2.PTE) - 1
r = l2.dratio(d, A, B, nq=NQ, label='nominal', keep=True)
rows = []
for c, qa, qb in r['fits']:
    ya = np.array([qa['v']['n1'], qa['v']['n1'] * qa['v']['r21'], qa['v']['n1'] * qa['v']['r31']]); yb = np.array([qb['v']['n1'], qb['v']['n1'] * qb['v']['r21'], qb['v']['n1'] * qb['v']['r31']])
    ra = np.array([qa['e']['n1'] / qa['v']['n1'], np.hypot(qa['e']['n1'] / qa['v']['n1'], qa['e']['r21'] / qa['v']['r21']), np.hypot(qa['e']['n1'] / qa['v']['n1'], qa['e']['r31'] / qa['v']['r31'])])
    rb = np.array([qb['e']['n1'] / qb['v']['n1'], np.hypot(qb['e']['n1'] / qb['v']['n1'], qb['e']['r21'] / qb['v']['r21']), np.hypot(qb['e']['n1'] / qb['v']['n1'], qb['e']['r31'] / qb['v']['r31'])])
    odds = yb / ya; mu = np.log1p(odds); emu = odds / (1 + odds) * np.hypot(ra, rb)
    rows.append([c // npt, c % npt, *mu, *emu])
x = np.array(rows); iq, ip = x[:, 0].astype(int), x[:, 1].astype(int); mu, emu = x[:, 2:5], x[:, 5:8]
def wmean(v, e):
    w = 1 / e**2; return (w * v).sum() / w.sum(), 1 / np.sqrt(w.sum())
def const_chi2(v, e):
    m, _ = wmean(v, e); return (((v - m) / e)**2).sum()
O = {}
for (hi, lo, nm) in ((1, 2, '2S minus 3S'), (0, 1, '1S minus 2S'), (0, 2, '1S minus 3S')):
    print('=== %s  (Poisson-equivalent mean counts in the two cones)' % nm)
    for axis_name, idx, nb in (('PV_ndof bin', iq, NQ), ('pT bin', ip, npt)):
        add, mul, mus = [], [], []
        for b in range(nb):
            s = idx == b
            dm = mu[s, hi] - mu[s, lo]; edm = np.hypot(emu[s, hi], emu[s, lo]); a_, ea = wmean(dm, edm)
            k = dm / mu[s, hi]; ek = edm / mu[s, hi]; k_, ek_ = wmean(k, ek)
            m_, _ = wmean(mu[s, hi], emu[s, hi]); add.append((a_, ea)); mul.append((k_, ek_)); mus.append(m_)
        add, mul = np.array(add), np.array(mul)
        print('  by %s:' % axis_name)
        print('     mean count mu     : ' + ' '.join('%7.3f' % v for v in mus))
        print('     additive  d_mu    : ' + ' '.join('%7.4f' % v for v in add[:, 0]) + '   (+-%.4f typ)  chi2 const %.1f/%d' % (np.median(add[:, 1]), const_chi2(add[:, 0], add[:, 1]), nb - 1))
        print('     relative d_mu/mu  : ' + ' '.join('%7.4f' % v for v in mul[:, 0]) + '   (+-%.4f typ)  chi2 const %.1f/%d' % (np.median(mul[:, 1]), const_chi2(mul[:, 0], mul[:, 1]), nb - 1))
        O['%s | %s' % (nm, axis_name)] = dict(mu=mus, add=add.tolist(), mul=mul.tolist(), chi2_add=const_chi2(add[:, 0], add[:, 1]), chi2_mul=const_chi2(mul[:, 0], mul[:, 1]), ndf=nb - 1)
print('=== global activity proxies at fixed PV_ndof and pT (hidden-multiplicity check)')
n2 = d['SoftActivityJetNjets2']; ht = d['SoftActivityJetHT']
O['saj_n2'] = l2.dratio(d, n2 <= np.quantile(n2, 0.33), n2 >= np.quantile(n2, 0.67), label='SoftActivityJetNjets2 top vs bottom third')
O['saj_ht'] = l2.dratio(d, ht <= np.quantile(ht, 0.33), ht >= np.quantile(ht, 0.67), label='SoftActivityJetHT top vs bottom third')
O['saj_n2_iso0'] = l2.dratio(d, A & (n2 <= np.quantile(n2, 0.33)), A & (n2 >= np.quantile(n2, 0.67)), label='same, within iso=0 only', minn=3000)
json.dump(O, open('t7.json', 'w'), indent=1)
np.save('t7_cells.npy', x)
