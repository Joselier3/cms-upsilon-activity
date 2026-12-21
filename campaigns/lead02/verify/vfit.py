"""Verifier fit library: binned Poisson-likelihood three-peak fit, own code."""
import numpy as np
from iminuit import Minuit
from scipy.special import erf
M1, M2, M3 = 9.4603, 10.02326, 10.3552
LO, HI, NB = 8.7, 11.3, 260
EDG = np.linspace(LO, HI, NB + 1); CEN = 0.5 * (EDG[1:] + EDG[:-1]); BW = EDG[1] - EDG[0]
XN = (CEN - 10.0) / 1.3

def gauss(x, mu, s):
    return np.exp(-0.5 * ((x - mu) / s) ** 2) / (s * np.sqrt(2 * np.pi))

def cb(x, mu, s, al, n):
    t = (x - mu) / s
    A = (n / al) ** n * np.exp(-0.5 * al * al); B = n / al - al
    core = np.exp(-0.5 * np.minimum(t, 50) ** 2)
    tail = A * np.power(np.maximum(B - t, 1e-9), -n)
    f = np.where(t > -al, core, tail)
    norm = s * (n / al / (n - 1) * np.exp(-0.5 * al * al) + np.sqrt(np.pi / 2) * (1 + erf(al / np.sqrt(2))))
    return f / norm

def peak(x, m0, sc, s1, k2, f, al, n):
    mu = m0 * sc; w = m0 / M1
    return f * gauss(x, mu, s1 * w) + (1 - f) * cb(x, mu, s1 * k2 * w, al, n)

def bkg(p, kind):
    if kind == 'expq':
        b = np.exp(np.clip(p[0] * XN + p[1] * XN ** 2, -50, 50))
    elif kind == 'cheb2':
        b = 1 + p[0] * XN + p[1] * (2 * XN ** 2 - 1)
    elif kind == 'cheb3':
        b = 1 + p[0] * XN + p[1] * (2 * XN ** 2 - 1) + p[2] * (4 * XN ** 3 - 3 * XN)
    b = np.maximum(b, 1e-9)
    return b / b.sum()

def model(par, shape, kind):
    n1, r21, r32, nb, sc, ws = par[:6]
    s1, k2, f, al, n = shape
    s = (peak(CEN, M1, sc, s1 * ws, k2, f, al, n) + r21 * peak(CEN, M2, sc, s1 * ws, k2, f, al, n)
         + r21 * r32 * peak(CEN, M3, sc, s1 * ws, k2, f, al, n)) * BW
    return n1 * s + nb * bkg(par[6:], kind)

def fit(h, shape, kind='expq', free_shape=False, fix_ws=False, start=None):
    """h: counts in NB bins. Returns dict with n1, r21, r32 and errors, chi2."""
    nbp = 3 if kind == 'cheb3' else 2
    tot = h.sum()
    def nll(*par):
        par = np.array(par)
        sh = par[6 + nbp:] if free_shape else shape
        mu = np.maximum(model(par[:6 + nbp], sh, kind), 1e-9)
        return 2 * np.sum(mu - h * np.log(mu))
    names = ['n1', 'r21', 'r32', 'nb', 'sc', 'ws'] + ['b%d' % i for i in range(nbp)]
    x0 = [0.3 * tot, 0.35, 0.6, 0.5 * tot, 0.9988, 1.0] + ([-0.5, 0.0] if kind == 'expq' else [-0.2, 0.0, 0.0][:nbp])
    if start is not None: x0 = list(start)
    if free_shape:
        names += ['s1', 'k2', 'f', 'al', 'n']; x0 = x0[:6 + nbp] + list(shape)
    m = Minuit(nll, *x0, name=names); m.errordef = 1
    m.limits['n1'] = (0, None); m.limits['r21'] = (0.01, 3); m.limits['r32'] = (0.01, 3); m.limits['nb'] = (0, None)
    m.limits['sc'] = (0.99, 1.01); m.limits['ws'] = (0.6, 1.6)
    for i in range(nbp): m.limits['b%d' % i] = (-5, 5)
    if fix_ws: m.fixed['ws'] = True
    if free_shape:
        m.fixed['ws'] = True
        m.limits['s1'] = (0.03, 0.12); m.limits['k2'] = (1.0, 4); m.limits['f'] = (0.0, 1.0); m.limits['al'] = (0.5, 4); m.limits['n'] = (1.05, 20)
    m.strategy = 1
    m.migrad()
    if not m.valid: m.migrad()
    v = m.values; e = m.errors
    par = np.array(list(v))
    sh = par[6 + nbp:] if free_shape else shape
    mu = model(par[:6 + nbp], sh, kind)
    chi2 = float(np.sum((h - mu) ** 2 / np.maximum(mu, 1)))
    return dict(n1=v['n1'], r21=v['r21'], r32=v['r32'], e21=e['r21'], e32=e['r32'], en1=e['n1'], nb=v['nb'],
                c2132=m.covariance['r21', 'r32'] if m.covariance is not None else 0.0,
                sc=v['sc'], ws=v['ws'], chi2=chi2, valid=bool(m.valid), par=par, mu=mu,
                shape=np.array(sh), errs=np.array(list(e)))

def hist(m): return np.histogram(m, EDG)[0].astype(float)

def cells(nd, pt, nq=8, ptedges=(8, 9.5, 11.5, 13.5, 15.5, 18, 21, 24, 28)):
    q = np.quantile(nd, np.linspace(0, 1, nq + 1)); q[-1] += 1
    i = np.clip(np.searchsorted(q, nd, side='right') - 1, 0, nq - 1)
    j = np.searchsorted(np.array(ptedges), pt, side='right') - 1
    return i * (len(ptedges) - 1) + j, nq * (len(ptedges) - 1)

def double_ratio(m, cell, ncell, catB, catA, shape, kind='expq', **kw):
    """Per-cell fits of category B and A; returns weighted means of ln double ratios and per-cell arrays."""
    res = []
    for c in range(ncell):
        s = cell == c
        if (s & catA).sum() < 2000 or (s & catB).sum() < 2000: continue
        fa = fit(hist(m[s & catA]), shape, kind, **kw); fb = fit(hist(m[s & catB]), shape, kind, **kw)
        res.append((fa, fb))
    out = {}
    def comb(val, err):
        w = 1 / err ** 2; mu = np.sum(w * val) / np.sum(w); return mu, 1 / np.sqrt(np.sum(w)), float(np.sum(w * (val - mu) ** 2))
    d32 = np.array([np.log(b['r32'] / a['r32']) for a, b in res]); e32 = np.array([np.hypot(b['e32'] / b['r32'], a['e32'] / a['r32']) for a, b in res])
    d21 = np.array([np.log(b['r21'] / a['r21']) for a, b in res]); e21 = np.array([np.hypot(b['e21'] / b['r21'], a['e21'] / a['r21']) for a, b in res])
    def r31(x): return x['r21'] * x['r32'], x['r21'] * x['r32'] * np.sqrt((x['e21'] / x['r21']) ** 2 + (x['e32'] / x['r32']) ** 2 + 2 * x['c2132'] / (x['r21'] * x['r32']))
    d31 = np.array([np.log(r31(b)[0] / r31(a)[0]) for a, b in res]); e31 = np.array([np.hypot(r31(b)[1] / r31(b)[0], r31(a)[1] / r31(a)[0]) for a, b in res])
    for k, d, e in (('32', d32, e32), ('31', d31, e31), ('21', d21, e21)):
        mu, er, c2 = comb(d, e); out['dr' + k] = float(np.exp(mu)); out['e' + k] = float(np.exp(mu) * er); out['chi2_' + k] = c2
    out['ncell'] = len(res); out['cells'] = res; out['d32'] = d32; out['e32c'] = e32
    out['nvalid'] = int(sum(a['valid'] and b['valid'] for a, b in res))
    return out

def fmt(o): return '3S/2S %.4f+-%.4f (chi2 %.0f/%d)  3S/1S %.4f+-%.4f  2S/1S %.4f+-%.4f (chi2 %.0f)  valid %d/%d' % (
    o['dr32'], o['e32'], o['chi2_32'], o['ncell'] - 1, o['dr31'], o['e31'], o['dr21'], o['e21'], o['chi2_21'], o['nvalid'], o['ncell'])
