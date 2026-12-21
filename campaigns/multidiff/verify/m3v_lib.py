import numpy as np
from fitlib import *
def yield_method(mm, xx, sh, s0, k0, nb=24, **kw):
    q = np.quantile(xx, np.linspace(0, 1, nb+1)); q[-1] += 1
    b = np.clip(np.searchsorted(q, xx, side='right')-1, 0, nb-1)
    Ns = []; Es = []; xb = []; NB_ = []
    for i in range(nb):
        f = fit(hist(mm[b == i]), sh, s0=s0, k0=k0, **kw); Ns.append(f['N']); Es.append(f['E']); xb.append(xx[b == i].mean()); NB_.append(f['nb'])
    Ns = np.array(Ns); Es = np.array(Es); xb = np.array(xb); NB_ = np.array(NB_)
    mu = (Ns*xb[:, None]).sum(0)/Ns.sum(0)
    # error: var = sum_b E_b^2 (x_b-mu)^2 / Ntot^2  (+ intrinsic spread/N, tiny)
    err = np.sqrt((Es**2*(xb[:, None]-mu)**2).sum(0))/Ns.sum(0)
    return mu, err, (NB_*xb).sum()/NB_.sum()
def comp_frac(pars, sh, ivs, kind='exp'):
    # fraction of each component in each interval from fine integration of the fitted model
    x = np.linspace(LO, HI, 5201); xc = 0.5*(x[1:]+x[:-1]); dx = x[1]-x[0]
    n1, n2, n3, nb, c1, c2, c3, s, k = pars
    comps = [n1*peak(xc, M1S*k, s, sh), n2*peak(xc, M2S*k, s*M2S/M1S, sh), n3*peak(xc, M3S*k, s*M3S/M1S, sh)]
    t = xc-10; bb = np.exp(c1*t+c2*t*t+c3*t**3); bb = nb*bb/(bb.sum()*dx)
    F = []; mb = []
    for lo, hi in ivs:
        w = (xc > lo) & (xc < hi)
        c = np.array([cc[w].sum() for cc in comps]+[bb[w].sum()]); F.append(c/c.sum()); mb.append((bb[w]*xc[w]).sum()/bb[w].sum())
    return np.array(F), np.array(mb)
def sb_method(mm, xx, fr, ivs, quad=False):
    F, mb = comp_frac(fr['pars'], fr['sh'], ivs)
    xbar = []; var = []
    for lo, hi in ivs:
        w = (mm > lo) & (mm < hi); xbar.append(xx[w].mean()); var.append(xx[w].var()/w.sum())
    xbar = np.array(xbar); var = np.array(var)
    cols = [F[:, 0], F[:, 1], F[:, 2], F[:, 3], F[:, 3]*(mb-10)]
    if quad: cols.append(F[:, 3]*(mb-10)**2)
    A = np.array(cols).T
    if A.shape[0] == A.shape[1]: Ai = np.linalg.inv(A)
    else: Ai = np.linalg.pinv(A)
    sol = Ai @ xbar; cov = Ai @ np.diag(var) @ Ai.T
    d12 = sol[0]-sol[1]; d13 = sol[0]-sol[2]
    e12 = np.sqrt(cov[0, 0]+cov[1, 1]-2*cov[0, 1]); e13 = np.sqrt(cov[0, 0]+cov[2, 2]-2*cov[0, 2])
    return sol, d12, e12, d13, e13, xbar
IV = {'nom': [(8.7, 9.0), (9.3, 9.6), (9.9, 10.15), (10.2, 10.5), (10.7, 11.3)],
      'narrow': [(8.7, 8.95), (9.38, 9.54), (9.95, 10.09), (10.28, 10.42), (10.8, 11.3)],
      'wide': [(8.7, 9.1), (9.2, 9.65), (9.85, 10.18), (10.18, 10.6), (10.65, 11.3)],
      'farSB': [(8.7, 8.85), (9.3, 9.6), (9.9, 10.15), (10.2, 10.5), (11.0, 11.3)]}
IV6 = [(8.7, 8.85), (8.85, 9.05), (9.3, 9.6), (9.9, 10.15), (10.2, 10.5), (10.7, 11.0), (11.0, 11.3)]
