"""lead02 helpers: load reduced sample, 3-peak fit with options, cell-wise double ratios."""
import json, os, numpy as np
from iminuit import Minuit
from scipy.special import erf
HERE = os.path.dirname(os.path.abspath(__file__))
M1, M2, M3 = 9.4604, 10.02326, 10.3552
LO, HI, NB = 8.7, 11.3, 260
EDG = np.linspace(LO, HI, NB + 1); CEN = 0.5 * (EDG[1:] + EDG[:-1]); BW = EDG[1] - EDG[0]

def load(keys, sel='nominal'):
    z = np.load(os.path.join(HERE, 'ups2.npz'))
    base = ['m', 'pt', 'y', 'PV_ndof', 't8', 't13']
    d = {k: z[k] for k in set(base) | set(keys)}
    if sel == 'nominal':
        s = d['t8'] & (abs(d['y']) < 1.2) & (d['pt'] > 8) & (d['pt'] < 28) & (d['m'] > LO) & (d['m'] < HI)
    elif sel is None:
        s = np.ones(len(d['m']), bool)
    else:
        s = sel(d)
    return {k: v[s] for k, v in d.items()}

def cb(x, mu, sig, al, n):
    t = (x - mu) / sig
    A = (n / al) ** n * np.exp(-0.5 * al * al); B = n / al - al
    with np.errstate(all='ignore'):
        core = np.exp(-0.5 * t * t); tail = A * np.power(np.maximum(B - t, 1e-9), -n)
    y = np.where(t > -al, core, tail)
    norm = sig * (n / al / (n - 1) * np.exp(-0.5 * al * al) + np.sqrt(np.pi / 2) * (1 + erf(al / np.sqrt(2))))
    return y / norm

def peak(x, mu, sig, al, n, f, k):
    g = np.exp(-0.5 * ((x - mu) / (k * sig)) ** 2) / (k * sig * np.sqrt(2 * np.pi))
    return f * cb(x, mu, sig, al, n) + (1 - f) * g

XX = (CEN - 10.0) / 1.3
def model(p, parts=False):
    n1, r21, r31, s, sig, al, n, f, k, nb, c1, c2, c3 = p
    b = np.exp(c1 * XX + c2 * XX * XX + c3 * XX ** 3); b = nb * b / b.sum()
    p1 = n1 * BW * peak(CEN, s * M1, sig, al, n, f, k)
    p2 = n1 * r21 * BW * peak(CEN, s * M2, sig * M2 / M1, al, n, f, k)
    p3 = n1 * r31 * BW * peak(CEN, s * M3, sig * M3 / M1, al, n, f, k)
    if parts: return p1, p2, p3, b
    return p1 + p2 + p3 + b

NAMES = ['n1', 'r21', 'r31', 's', 'sig', 'al', 'n', 'f', 'k', 'nb', 'c1', 'c2', 'c3']
SHAPE0 = None
def shape0():
    global SHAPE0
    if SHAPE0 is None:
        SHAPE0 = json.load(open(os.path.join(HERE, 'shape0.json')))
    return SHAPE0

def fit(m=None, h=None, shape='default', cubic=False, free_shape=False, fix=None, w=None):
    """Binned Poisson fit. shape: dict(al,n,f,k) fixed unless free_shape. fix: dict of extra fixed params."""
    if h is None:
        h, _ = np.histogram(m, EDG, weights=w)
    h = np.asarray(h, float); tot = h.sum()
    if shape == 'default': shape = shape0()
    def nll(*p):
        mu = np.maximum(model(p), 1e-9)
        return 2 * np.sum(mu - h + np.where(h > 0, h * np.log(np.where(h > 0, h, 1) / mu), 0))
    st = dict(n1=0.25 * tot, r21=0.3, r31=0.18, s=0.9988, sig=0.07, al=1.6, n=2.0, f=0.6, k=1.8, nb=0.6 * tot, c1=-0.5, c2=0., c3=0.)
    if shape: st.update({q: shape[q] for q in ('al', 'n', 'f', 'k')})
    if fix: st.update(fix)
    mn = Minuit(nll, **st, name=NAMES); mn.errordef = 1
    mn.limits['n1'] = (0, None); mn.limits['r21'] = (0, 3); mn.limits['r31'] = (0, 3); mn.limits['s'] = (0.99, 1.01)
    mn.limits['sig'] = (0.03, 0.2); mn.limits['al'] = (0.5, 4); mn.limits['n'] = (1.05, 20); mn.limits['f'] = (0.05, 1); mn.limits['k'] = (1.1, 4)
    mn.limits['nb'] = (0, None)
    mn.fixed['c3'] = not cubic; mn.fixed['n'] = True
    if shape and not free_shape:
        for q in ('al', 'n', 'f', 'k'): mn.fixed[q] = True
    if fix:
        for q in fix: mn.fixed[q] = True
    mn.migrad()
    if not mn.valid: mn.migrad()
    mn.hesse()
    v = mn.values.to_dict(); e = mn.errors.to_dict()
    pv = [v[q] for q in NAMES]
    return dict(v=v, e=e, chi2=mn.fval, ndf=NB - mn.nfit, valid=mn.valid, h=h, mu=model(pv), parts=model(pv, parts=True), n=tot)

PTE = (8, 9, 10, 11.5, 13, 15, 18, 22, 28)
def cells(d, nq=8, pe=PTE, extra=None):
    nd, pt = d['PV_ndof'], d['pt']
    qn = np.quantile(nd, np.linspace(0, 1, nq + 1)); qn[0] = -1; qn[-1] = 1e9
    ic = np.clip(np.searchsorted(qn, nd, side='right') - 1, 0, nq - 1) * (len(pe) - 1) + np.clip(np.searchsorted(pe, pt, side='right') - 1, 0, len(pe) - 2)
    if extra is not None: ic = np.where(extra, ic, -1)
    return ic, nq * (len(pe) - 1)

def hists(d, ic, nc, mask):
    """per-cell mass histograms for events in mask -> array (nc, NB)"""
    ib = np.clip(((d['m'] - LO) / BW).astype(int), 0, NB - 1)
    s = mask & (ic >= 0)
    return np.bincount(ic[s] * NB + ib[s], minlength=nc * NB).reshape(nc, NB).astype(float)

def dratio(d, A, B, nq=8, pe=PTE, extra=None, minn=8000, label='', keep=False, **kw):
    """Cell-wise double ratio (B)/(A) of r21, r31, r32. Relative-error weighted mean."""
    ic, nc = cells(d, nq, pe, extra)
    HA, HB = hists(d, ic, nc, A), hists(d, ic, nc, B)
    xs, es, fits = [], [], []
    for c in range(nc):
        if HA[c].sum() < minn or HB[c].sum() < minn: continue
        qa, qb = fit(h=HA[c], **kw), fit(h=HB[c], **kw)
        ra = np.array([qa['v']['r21'], qa['v']['r31']]); ea = np.array([qa['e']['r21'], qa['e']['r31']])
        rb = np.array([qb['v']['r21'], qb['v']['r31']]); eb = np.array([qb['e']['r21'], qb['e']['r31']])
        rr = rb / ra; er = rr * np.hypot(ea / ra, eb / rb)
        r32 = (rb[1] / rb[0]) / (ra[1] / ra[0]); e32 = r32 * np.sqrt(((ea / ra) ** 2).sum() + ((eb / rb) ** 2).sum())  # ignores r21-r31 covariance (conservative)
        xs.append(np.append(rr, r32)); es.append(np.append(er, e32))
        if keep: fits.append((c, qa, qb))
    if len(xs) < 2:
        print('%-46s too few cells (%d)' % (label, len(xs)), flush=True); return dict(label=label, ncell=len(xs))
    x, e = np.array(xs), np.array(es); w = (x / e) ** 2
    mu = (w * x).sum(0) / w.sum(0); er = np.sqrt((w ** 2 * e ** 2).sum(0)) / w.sum(0); c2 = (((x - mu) / e) ** 2).sum(0)
    r = dict(label=label, rr21=mu[0], e21=er[0], rr31=mu[1], e31=er[1], rr32=mu[2], e32=er[2], chi2_32=c2[2], ncell=len(x),
             fA=float(A.sum()) / max(1, float((A | B).sum())))
    print('%-46s 2S/1S %.4f+-%.4f  3S/1S %.4f+-%.4f  3S/2S %.4f+-%.4f (%+.1fs) chi2 %.0f/%d  frac(A) %.3f' % (
        label, r['rr21'], r['e21'], r['rr31'], r['e31'], r['rr32'], r['e32'], (r['rr32'] - 1) / r['e32'], c2[2], len(x) - 1, r['fA']), flush=True)
    if keep: r['fits'] = fits
    return r

def kin(d):
    """muon-level kinematics: lead/trail pt, max |eta|, dR(mumu), helicity cos(theta) of the mu+."""
    MMU = 0.105658
    p1, p2 = d['mu1_pt'].astype(float), d['mu2_pt'].astype(float); e1, e2 = d['mu1_eta'].astype(float), d['mu2_eta'].astype(float); f1, f2 = d['mu1_phi'].astype(float), d['mu2_phi'].astype(float)
    def p4(p, e, f): 
        px, py, pz = p * np.cos(f), p * np.sin(f), p * np.sinh(e); return np.array([np.sqrt(px**2 + py**2 + pz**2 + MMU**2), px, py, pz])
    a, b = p4(p1, e1, f1), p4(p2, e2, f2); pos = np.where(d['mu1_q'] > 0, a, b); U = a + b
    M = np.sqrt(np.maximum(U[0]**2 - U[1]**2 - U[2]**2 - U[3]**2, 1e-9)); P = np.sqrt(U[1]**2 + U[2]**2 + U[3]**2)
    pl = (pos[1] * U[1] + pos[2] * U[2] + pos[3] * U[3]) / P  # longitudinal momentum of mu+ along Upsilon
    gam, bg = U[0] / M, P / M
    plstar = gam * pl - bg * pos[0]
    pstar = np.sqrt(np.maximum(M**2 / 4 - MMU**2, 1e-9))
    dphi = (f1 - f2 + np.pi) % (2 * np.pi) - np.pi
    return dict(lead=np.maximum(p1, p2), trail=np.minimum(p1, p2), etamax=np.maximum(abs(e1), abs(e2)), drmm=np.sqrt((e1 - e2)**2 + dphi**2), deta=abs(e1 - e2),
                costh=np.clip(plstar / pstar, -1, 1), mcalc=M)
