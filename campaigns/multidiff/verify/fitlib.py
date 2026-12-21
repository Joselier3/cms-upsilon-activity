"""Verifier fit library (independent of producer code). Three Upsilon peaks, binned Poisson likelihood."""
import numpy as np
from iminuit import Minuit
from scipy.special import erf
M1S, M2S, M3S = 9.4603, 10.02326, 10.3552
LO, HI, NB = 8.7, 11.3, 260
EDG = np.linspace(LO, HI, NB+1); CEN = 0.5*(EDG[1:]+EDG[:-1]); BW = EDG[1]-EDG[0]
SQ2 = np.sqrt(2.0); SQPI2 = np.sqrt(np.pi/2)
def cb(x, mu, s, a, n):
    t = (x-mu)/s
    A = (n/a)**n*np.exp(-0.5*a*a); B = n/a - a
    with np.errstate(over='ignore', invalid='ignore'):
        core = np.exp(-0.5*t*t)
        tail = A*np.power(np.maximum(B - t, 1e-9), -n)
    v = np.where(t > -a, core, tail)
    norm = s*(n/a/(n-1)*np.exp(-0.5*a*a) + SQPI2*(1+erf(a/SQ2)))
    return v/norm
def gau(x, mu, s):
    return np.exp(-0.5*((x-mu)/s)**2)/(s*np.sqrt(2*np.pi))
def peak(x, mu, s, sh):
    a, n, f, r = sh
    return f*cb(x, mu, s, a, n) + (1-f)*cb(x, mu, s*r, a, n)      # two CB, same tail, widths s and r*s
def bkg(x, c1, c2, c3=0.0, kind='exp'):
    t = (x-10.0)
    if kind == 'exp':
        v = np.exp(c1*t + c2*t*t + c3*t**3)
    else:  # polynomial (Chebyshev-like)
        v = np.maximum(1 + c1*t + c2*t*t + c3*t**3, 1e-9)
    return v/(v.sum()*BW)
def model(p, sh, x=CEN, kind='exp', sel=None):
    n1, n2, n3, nb, c1, c2, c3, s, k = p
    b = bkg(CEN, c1, c2, c3, kind)
    v = (n1*peak(x, M1S*k, s, sh) + n2*peak(x, M2S*k, s*M2S/M1S, sh) + n3*peak(x, M3S*k, s*M3S/M1S, sh) + nb*b)*BW
    return v
def fit(h, sh, s0=0.065, k0=0.9989, kind='exp', cubic=False, free_shape=False, rng=None, fix_sk=False):
    """h: counts in the 260 bins. returns dict with yields, errors, cov, chi2."""
    msk = np.ones(NB, bool) if rng is None else (CEN > rng[0]) & (CEN < rng[1])
    tot = h.sum()
    pk = lambda c, w: h[(CEN > c-w) & (CEN < c+w)].sum()
    b0 = max(h[CEN > 10.8].mean()*NB*0.8, 10.)
    st = dict(n1=max(pk(9.45, .15)-b0*0.11, 10), n2=max(pk(10.01, .12)-b0*0.09, 10), n3=max(pk(10.35, .12)-b0*0.09, 10), nb=b0,
              c1=-0.3, c2=0.0, c3=0.0, s=s0, k=k0, a=sh[0], n=sh[1], f=sh[2], r=sh[3])
    def nll(n1, n2, n3, nb, c1, c2, c3, s, k, a, n, f, r):
        mu = model((n1, n2, n3, nb, c1, c2, c3, s, k), (a, n, f, r), kind=kind)[msk]
        mu = np.maximum(mu, 1e-9)
        return 2*np.sum(mu - h[msk]*np.log(mu))
    m = Minuit(nll, **st); m.errordef = 1
    for q in ('n1', 'n2', 'n3', 'nb'): m.limits[q] = (0, None)
    m.limits['s'] = (0.03, 0.15); m.limits['k'] = (0.99, 1.01)
    m.limits['a'] = (0.5, 4); m.limits['n'] = (1.05, 20); m.limits['f'] = (0.05, 0.98); m.limits['r'] = (1.1, 4)
    if not cubic: m.fixed['c3'] = True
    if not free_shape:
        for q in ('a', 'n', 'f', 'r'): m.fixed[q] = True
    else:
        m.fixed['n'] = True
    if fix_sk: m.fixed['s'] = True; m.fixed['k'] = True
    m.migrad()
    if not m.valid: m.migrad()
    v = m.values; e = m.errors
    mu = np.maximum(model([v[q] for q in ('n1','n2','n3','nb','c1','c2','c3','s','k')], (v['a'], v['n'], v['f'], v['r']), kind=kind)[msk], 1e-9)
    hh = h[msk]
    chi2 = float(np.sum((hh-mu)**2/mu))
    cov = np.array(m.covariance) if m.covariance is not None else None
    out = dict(N=np.array([v['n1'], v['n2'], v['n3']]), E=np.array([e['n1'], e['n2'], e['n3']]), nb=v['nb'], c1=v['c1'], c2=v['c2'], s=v['s'], k=v['k'],
               sh=(v['a'], v['n'], v['f'], v['r']), chi2=chi2, ndf=int(msk.sum()-m.nfit), valid=m.valid, cov=cov[:3, :3] if cov is not None else None,
               pars=[v[q] for q in ('n1','n2','n3','nb','c1','c2','c3','s','k')])
    return out
def ratios(res):
    """R21,R31,R32 with errors including yield covariance."""
    N = res['N']; C = res['cov']
    out = {}
    for nm, (i, j) in (('R21', (1, 0)), ('R31', (2, 0)), ('R32', (2, 1))):
        r = N[i]/N[j]
        var = r*r*(C[i, i]/N[i]**2 + C[j, j]/N[j]**2 - 2*C[i, j]/(N[i]*N[j]))
        out[nm] = (r, np.sqrt(max(var, 0)))
    return out
def hist(m): return np.histogram(m, EDG)[0].astype(float)
def shape_fit(h):
    r = fit(h, (1.6, 2.5, 0.6, 1.9), free_shape=True)
    return r
def linfit(x, y, e):
    w = 1/e**2; S = w.sum(); Sx = (w*x).sum(); Sy = (w*y).sum(); Sxx = (w*x*x).sum(); Sxy = (w*x*y).sum()
    D = S*Sxx - Sx*Sx; b = (S*Sxy - Sx*Sy)/D; a = (Sxx*Sy - Sx*Sxy)/D
    chi2 = (w*(y-a-b*x)**2).sum()
    return a, np.sqrt(Sxx/D), b, np.sqrt(S/D), chi2
def ntrk(ndof): return 2.6234727 + 0.49062294*ndof + 0.00035078*ndof**2
