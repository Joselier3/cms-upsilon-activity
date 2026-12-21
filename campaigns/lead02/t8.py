"""Hypothesis fits on the per-cell Poisson-equivalent mean counts + summary plots."""
import json, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import stats
x = np.load('t7_cells.npy'); mu, emu = x[:, 2:5], x[:, 5:8]; iq = x[:, 0].astype(int)
O = {}
def lin(X, y, e):
    """weighted LSQ y = X b"""
    W = 1 / e**2; C = np.linalg.inv((X.T * W) @ X); b = C @ (X.T * W) @ y; c2 = (((y - X @ b) / e)**2).sum(); return b, np.sqrt(np.diag(C)), c2
fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
for j, (hi, lo, nm) in enumerate(((1, 2, '2S - 3S'), (0, 2, '1S - 3S'), (0, 1, '1S - 2S'))):
    m = mu[:, hi]; dm = mu[:, hi] - mu[:, lo]; e = np.hypot(emu[:, hi], emu[:, lo]); n = len(m)
    one = np.ones(n)
    ba, ea, ca = lin(one[:, None], dm, e)                      # additive: d_mu = a
    bm, em, cm = lin(m[:, None], dm, e)                        # multiplicative: d_mu = k mu
    bc, ec, cc = lin((1 - np.exp(-m))[:, None], dm, e)         # constant double ratio (fixed fractional contamination): d_mu = c (1 - exp(-mu))
    bb, eb, cb = lin(np.c_[one, m], dm, e)                     # both
    O[nm] = dict(additive=dict(a=ba[0], ea=ea[0], chi2=ca), multiplicative=dict(k=bm[0], ek=em[0], chi2=cm), const_dr=dict(c=bc[0], ec=ec[0], chi2=cc), both=dict(a=bb[0], ea=eb[0], k=bb[1], ek=eb[1], chi2=cb), ndf1=n - 1)
    print('%s  (64 cells):  additive a=%.4f+-%.4f chi2 %.1f/%d (p=%.3f) | multiplicative k=%.4f+-%.4f chi2 %.1f/%d (p=%.2g) | constant-DR c=%.4f+-%.4f chi2 %.1f (p=%.3f) | a+k*mu: a=%.4f+-%.4f k=%.4f+-%.4f chi2 %.1f/%d' % (
        nm, ba[0], ea[0], ca, n - 1, stats.chi2.sf(ca, n - 1), bm[0], em[0], cm, n - 1, stats.chi2.sf(cm, n - 1), bc[0], ec[0], cc, stats.chi2.sf(cc, n - 1), bb[0], eb[0], bb[1], eb[1], cb, n - 2))
    # binned in ndof for the plot
    xs, ys, es = [], [], []
    for b in range(8):
        s = iq == b; w = 1 / e[s]**2; xs.append((w * m[s]).sum() / w.sum()); ys.append((w * dm[s]).sum() / w.sum()); es.append(1 / np.sqrt(w.sum()))
    xs = np.array(xs); ax[j].errorbar(xs, ys, es, fmt='ko', label='data (8 PV_ndof bins, pT cells averaged)')
    g = np.linspace(0.3, 2.2, 50)
    ax[j].plot(g, ba[0] * np.ones_like(g), 'C0-', label='additive (constant extra particles): chi2 %.0f/%d' % (ca, n - 1))
    ax[j].plot(g, bm[0] * g, 'C3--', label='multiplicative (density-proportional): chi2 %.0f/%d' % (cm, n - 1))
    ax[j].plot(g, bc[0] * (1 - np.exp(-g)), 'C2:', label='constant double ratio: chi2 %.0f/%d' % (cc, n - 1))
    ax[j].axhline(0, color='gray', lw=0.5); ax[j].set_xlabel('mean charged PV candidates in the two muon cones (Poisson-equivalent)'); ax[j].set_ylabel('difference of mean counts, ' + nm); ax[j].set_title(nm); ax[j].legend(fontsize=7)
plt.tight_layout(); plt.savefig('t8_additive_vs_multiplicative.png', dpi=110)
json.dump(O, open('t8.json', 'w'), indent=1)
# summary bar plot of 3S/2S and 2S/1S double ratios across tests
T = []
for f, keys in (('t1.json', ['NOMINAL chg>0 vs chg=0', 'neutral>0 vs =0 | chg=0', 'chg>0 vs =0 | neutral=0', 'chg>0 vs =0 | neutral>0', 'mini(R=0.2) chg>0 vs mini=0', 'annulus only (chg>0,mini=0) vs chg=0', 'muon in a jet(pT>15) vs none']),
                ('t3.json', ['leading mu only non-iso vs both iso', 'trailing mu only non-iso vs both iso', 'pT 8-11.5: all', 'pT 11.5-18: all', 'pT 18-28: all', 'dose 0-0.75 GeV', 'dose 0.75-1.5 GeV', 'dose 1.5-3 GeV', 'dose 3-6 GeV', 'PV_npvs < median', 'PV_npvs >= median']),
                ('t6.json', ['Dimuon13 & !Dimuon8Barrel, |y|<1.2, pT 13-40', 'Dimuon13, 1.2<|y|<2.4, pT 13-40']), ('t7.json', ['saj_n2'])):
    J = json.load(open(f))
    for k in keys:
        if k in J and 'rr32' in J[k]: T.append((J[k].get('label', k), J[k]))
fig, ax = plt.subplots(figsize=(9, 8)); yy = np.arange(len(T))[::-1]
ax.errorbar([t[1]['rr32'] for t in T], yy + 0.12, xerr=[t[1]['e32'] for t in T], fmt='o', color='C3', label='Y(3S)/Y(2S)')
ax.errorbar([t[1]['rr21'] for t in T], yy - 0.12, xerr=[t[1]['e21'] for t in T], fmt='s', color='C0', label='Y(2S)/Y(1S)')
ax.axvline(1, color='k', lw=0.8); ax.axvline(0.9565, color='C3', lw=0.5, ls=':'); ax.set_yticks(yy); ax.set_yticklabels([t[0] for t in T], fontsize=7); ax.set_xlim(0.88, 1.12)
ax.set_xlabel('double ratio (with nearby activity) / (without), fixed PV_ndof and pT'); ax.legend(); plt.tight_layout(); plt.savefig('summary_double_ratios.png', dpi=110)
