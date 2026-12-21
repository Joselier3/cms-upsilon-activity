"""Simultaneous Y(1S,2S,3S) binned Poisson-likelihood fit."""
import numpy as np
from iminuit import Minuit
from scipy.special import erf
M1, M2, M3 = 9.4604, 10.02326, 10.3552
LO, HI, NB = 8.7, 11.3, 260
EDG = np.linspace(LO, HI, NB + 1); CEN = 0.5 * (EDG[1:] + EDG[:-1]); BW = EDG[1] - EDG[0]

def cb(x, mu, sig, al, n):
    """unit-normalised low-side Crystal Ball"""
    t = (x - mu) / sig
    A = (n / al) ** n * np.exp(-0.5 * al * al); B = n / al - al
    with np.errstate(all='ignore'):
        core = np.exp(-0.5 * t * t)
        tail = A * np.power(np.maximum(B - t, 1e-9), -n)
    y = np.where(t > -al, core, tail)
    norm = sig * (n / al / (n - 1) * np.exp(-0.5 * al * al) + np.sqrt(np.pi / 2) * (1 + erf(al / np.sqrt(2))))
    return y / norm

def peak(x, mu, sig, al, n, f, k):
    g = np.exp(-0.5 * ((x - mu) / (k * sig)) ** 2) / (k * sig * np.sqrt(2 * np.pi))
    return f * cb(x, mu, sig, al, n) + (1 - f) * g

def model(p, x=CEN, bkgonly=False):
    n1, r21, r31, s, sig, al, n, f, k, nb, c1, c2, c3 = p
    xx = (x - 10.0) / 1.3
    b = np.exp(c1 * xx + c2 * xx * xx + c3 * xx ** 3)
    b = nb * b / b.sum()
    if bkgonly: return b
    sg = n1 * BW * (peak(x, s * M1, sig, al, n, f, k) + r21 * peak(x, s * M2, sig * M2 / M1, al, n, f, k)
                    + r31 * peak(x, s * M3, sig * M3 / M1, al, n, f, k))
    return sg + b

NAMES = ['n1', 'r21', 'r31', 's', 'sig', 'al', 'n', 'f', 'k', 'nb', 'c1', 'c2', 'c3']

def fit(m, shape=None, cubic=False, free_shape=False):
    """m: masses. shape: dict of fixed al,n,f,k (from inclusive fit). Returns dict."""
    h, _ = np.histogram(m, EDG)
    tot = h.sum()
    def nll(*p):
        mu = np.maximum(model(p), 1e-9)
        return 2 * np.sum(mu - h + np.where(h > 0, h * np.log(np.where(h > 0, h, 1) / mu), 0))
    st = dict(n1=0.25 * tot, r21=0.3, r31=0.18, s=1.0, sig=0.075, al=1.6, n=2.0, f=0.6, k=1.8, nb=0.6 * tot, c1=-0.5, c2=0., c3=0.)
    if shape: st.update(shape)
    mn = Minuit(nll, **st, name=NAMES); mn.errordef = 1
    mn.limits['n1'] = (0, None); mn.limits['r21'] = (0, 3); mn.limits['r31'] = (0, 3); mn.limits['s'] = (0.99, 1.01)
    mn.limits['sig'] = (0.03, 0.2); mn.limits['al'] = (0.5, 4); mn.limits['n'] = (1.05, 20); mn.limits['f'] = (0.05, 1); mn.limits['k'] = (1.1, 4)
    mn.limits['nb'] = (0, None)
    mn.fixed['c3'] = not cubic; mn.fixed['n'] = True
    if shape and not free_shape:
        for q in ('al', 'n', 'f', 'k'): mn.fixed[q] = True
    mn.migrad(); 
    if not mn.valid: mn.migrad()
    mn.hesse()
    v = mn.values.to_dict(); e = mn.errors.to_dict()
    mu = model([v[q] for q in NAMES])
    return dict(v=v, e=e, chi2=mn.fval, ndf=NB - mn.nfit, valid=mn.valid, h=h, mu=mu, bkg=model([v[q] for q in NAMES], bkgonly=True), n=tot,
                r32=v['r31'] / v['r21'] if v['r21'] > 0 else np.nan)
