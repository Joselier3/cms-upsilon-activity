"""multidiff helpers: sample, activity axis, topology classes, three-peak fit (model of campaigns/lead02/l2.py), linear fits."""
import json, os, sys, numpy as np
from iminuit import Minuit
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'lead02'))
import l2
from l2 import EDG, CEN, BW, NB, LO, HI, NAMES, model
from topo import sphericity
CFG = json.load(open(os.path.join(HERE, 'md_config.json')))
PT_EDGES = np.array([8, 9, 11, 15, 20, 50.])            # Campanini slices above the trigger threshold
PT_FINE = np.array([8, 9, 10, 11, 13, 15, 17, 20, 25, 30, 50.])
def ntrk(ndof):
    c = CFG['map_quad']; ndof = np.asarray(ndof, float); return c[0] + c[1] * ndof + c[2] * ndof**2
def load(extra=()):
    z = np.load(os.path.join(HERE, 'ups_md.npz'))
    d = {k: z[k] for k in z.files}
    s = (d['m'] > LO) & (d['m'] < HI) & (d['pt'] < 50)
    d = {k: v[s] for k, v in d.items()}
    rem = np.maximum(d['SoftActivityJetHT'] - d['sa_all_sum'], 0)
    d['St'] = sphericity(d['sa_all_sum'], d['sa_all_xx'], d['sa_all_xy'], rem).astype(np.float32)
    d['St_rec'] = sphericity(d['sa_nomu_sum'], d['sa_nomu_xx'], d['sa_nomu_xy'], rem).astype(np.float32)
    d['scls'] = np.digitize(d['St'], CFG['st_bounds']).astype(np.int8)                    # 0 jet-like ... 3 isotropic
    d['rcls'] = np.where(d['St_rec'] >= 0, np.digitize(d['St_rec'], CFG['st_rec_bounds']), -1).astype(np.int8)
    up, uf = d['pt'].astype(float), d['phi'].astype(float)
    d['St_ups'] = sphericity(d['sa_nomu_sum'] + up, d['sa_nomu_xx'] + up * np.cos(uf)**2, d['sa_nomu_xy'] + up * np.cos(uf) * np.sin(uf), rem).astype(np.float32)
    d['ucls'] = np.digitize(d['St_ups'], CFG['st_ups_bounds']).astype(np.int8)
    d['jcls'] = np.where(d['nj20'] == 0, 0, np.where(d['nj20_away'] > 0, 1, 2)).astype(np.int8)   # 0 no jet, 1 back-to-back recoil jet, 2 jet(s) but none away
    d['iso'] = d['mu1_ichg'] + d['mu2_ichg']
    d['ib'] = np.clip(((d['m'] - LO) / BW).astype(int), 0, NB - 1).astype(np.int16)
    return d
SNAMES = ['S1 jet-like (S_T<0.55)', 'S2 (0.55-0.70)', 'S3 (0.70-0.85)', 'S4 isotropic (>0.85)']
JNAMES = ['J0 no jet', 'JA back-to-back jet', 'JO jet, none away']
def qedges(x, n):
    q = np.quantile(x, np.linspace(0, 1, n + 1)); q[0] = -1; q[-1] = 1e9; return q
def hists(d, idx, nc, mask=None):
    s = idx >= 0
    if mask is not None: s &= mask
    return np.bincount(idx[s].astype(np.int64) * NB + d['ib'][s], minlength=nc * NB).reshape(nc, NB).astype(float)
def fit(h, shape=None, free_shape=False, cubic=False, rng=None, fix=None):
    """Binned Poisson likelihood fit of 1S+2S+3S (CB+Gauss each, common shape, PDG mass ratios, one scale) + exp(poly) background.
    Returns r21, r31, r32 with errors (r32 error uses the fit covariance)."""
    h = np.asarray(h, float); use = np.ones(NB, bool) if rng is None else (CEN > rng[0]) & (CEN < rng[1]); tot = h[use].sum()
    def nll(*p):
        mu = np.maximum(model(p), 1e-9)[use]; hh = h[use]
        return 2 * np.sum(mu - hh + np.where(hh > 0, hh * np.log(np.where(hh > 0, hh, 1) / mu), 0))
    st = dict(n1=0.25 * tot, r21=0.3, r31=0.18, s=0.9988, sig=0.07, al=1.6, n=2.0, f=0.6, k=1.8, nb=0.6 * tot * (NB / use.sum()), c1=-0.5, c2=0., c3=0.)
    shape = shape or l2.shape0(); st.update({q: shape[q] for q in ('al', 'n', 'f', 'k')})
    if 'sig' in shape: st['sig'] = shape['sig']
    if fix: st.update(fix)
    mn = Minuit(nll, **st, name=NAMES); mn.errordef = 1
    mn.limits['n1'] = (0, None); mn.limits['r21'] = (0, 3); mn.limits['r31'] = (0, 3); mn.limits['s'] = (0.99, 1.01)
    mn.limits['sig'] = (0.03, 0.2); mn.limits['al'] = (0.5, 4); mn.limits['n'] = (1.05, 20); mn.limits['f'] = (0.05, 1); mn.limits['k'] = (1.1, 4); mn.limits['nb'] = (0, None)
    mn.fixed['c3'] = not cubic; mn.fixed['n'] = True
    if not free_shape:
        for q in ('al', 'n', 'f', 'k'): mn.fixed[q] = True
    if fix:
        for q in fix: mn.fixed[q] = True
    mn.migrad()
    if not mn.valid: mn.migrad()
    mn.hesse()
    v = mn.values.to_dict(); e = mn.errors.to_dict(); pv = [v[q] for q in NAMES]
    try: c = mn.covariance['r21', 'r31']
    except Exception: c = 0.
    r21, r31 = v['r21'], v['r31']; r32 = r31 / r21
    e32 = r32 * np.sqrt(max((e['r21'] / r21)**2 + (e['r31'] / r31)**2 - 2 * c / (r21 * r31), 0))
    mu = model(pv)
    return dict(v=v, e=e, r21=r21, e21=e['r21'], r31=r31, e31=e['r31'], r32=r32, e32=e32, n1=v['n1'], chi2=mn.fval, ndf=int(use.sum()) - mn.nfit, valid=bool(mn.valid), mu=mu, parts=model(pv, parts=True), ntot=tot)
def linfit(x, y, e):
    """weighted straight line y = a + b x -> a, ea, b, eb, cov_ab, chi2, ndf"""
    x, y, e = map(lambda t: np.asarray(t, float), (x, y, e)); w = 1 / e**2
    A = np.vstack([np.ones_like(x), x]).T; C = np.linalg.inv(A.T @ (A * w[:, None])); p = C @ (A.T @ (w * y))
    return dict(a=p[0], ea=np.sqrt(C[0, 0]), b=p[1], eb=np.sqrt(C[1, 1]), cov=C[0, 1], chi2=float((((y - A @ p) / e)**2).sum()), ndf=len(x) - 2)
def wmean(x, e):
    x, e = np.asarray(x, float), np.asarray(e, float); w = 1 / e**2; return (w * x).sum() / w.sum(), 1 / np.sqrt(w.sum()), float((((x - (w * x).sum() / w.sum()) / e)**2).sum())

SHAPES = None
def shapes():
    global SHAPES
    if SHAPES is None: SHAPES = json.load(open(os.path.join(HERE, 'shapes.json')))
    return SHAPES
def slice_shape(lo, hi):
    """signal tail/shape parameters for a pT slice: those of the nominal slice containing its centre"""
    c = 0.5 * (lo + min(hi, 30)); i = int(np.clip(np.searchsorted(PT_EDGES, c, side='right') - 1, 0, len(PT_EDGES) - 2)); return shapes()[f'pt{i}']
def scan(d, pte, ae, mask=None, act='PV_ndof', minn=4000, **kw):
    """Fit every (pT slice, activity bin) cell. Returns dict of arrays [npt, nact]."""
    npt, na = len(pte) - 1, len(ae) - 1
    ip = np.searchsorted(pte, d['pt'], side='right') - 1; ia = np.clip(np.searchsorted(ae, d[act], side='right') - 1, 0, na - 1)
    idx = np.where((ip >= 0) & (ip < npt), ip * na + ia, -1)
    if mask is not None: idx = np.where(mask, idx, -1)
    H = hists(d, idx, npt * na)
    s = idx >= 0; cnt = np.bincount(idx[s], minlength=npt * na).astype(float)
    pk = s & (abs(d['m'] - 9.45) < 0.13)                          # Upsilon(1S) window for the x positions
    c1 = np.maximum(np.bincount(idx[pk], minlength=npt * na), 1)
    xm = np.bincount(idx[pk], weights=d['PV_ndof'][pk].astype(float), minlength=npt * na) / c1
    xt = np.bincount(idx[pk], weights=ntrk(d['PV_ndof'][pk]), minlength=npt * na) / c1
    xp = np.bincount(idx[pk], weights=d['pt'][pk].astype(float), minlength=npt * na) / c1
    keys = ('r21', 'e21', 'r31', 'e31', 'r32', 'e32', 'n1', 'chi2', 'ndf', 'sig', 'scale')
    R = {k: np.full(npt * na, np.nan) for k in keys}
    for c in range(npt * na):
        if cnt[c] < minn: continue
        i = c // na; q = fit(H[c], shape=slice_shape(pte[i], pte[i + 1]), **kw)
        if not q['valid'] or q['e21'] <= 0 or q['e31'] <= 0: continue
        for k in keys[:9]: R[k][c] = q[k]
        R['sig'][c] = q['v']['sig']; R['scale'][c] = q['v']['s']
    R = {k: v.reshape(npt, na) for k, v in R.items()}
    R.update(ndof=xm.reshape(npt, na), ntrk=xt.reshape(npt, na), ptmean=xp.reshape(npt, na), nev=cnt.reshape(npt, na))
    return R
def slopes(R, i, axis='ntrk'):
    """linear fits R = a + b x of the three ratios in pT slice i"""
    o = {}
    for r in ('r21', 'r31', 'r32'):
        y, e, x = R[r][i], R['e' + r[1:]][i], R[axis][i]; g = np.isfinite(y) & np.isfinite(e) & (e > 0)
        o[r] = linfit(x[g], y[g], e[g]) if g.sum() >= 3 else None
    return o

# ---------------- mass-interval unfolding of per-state means (ATLAS-style signal-fraction matrix)
INTERVALS = {'nominal': [(8.70, 9.00), (9.33, 9.57), (9.89, 10.13), (10.22, 10.46), (10.70, 11.30)],
             'narrow': [(8.70, 9.00), (9.36, 9.54), (9.92, 10.10), (10.25, 10.43), (10.70, 11.30)],
             'sidebands2': [(8.70, 8.90), (9.33, 9.57), (9.89, 10.13), (10.22, 10.46), (10.85, 11.30)],
             'with_valley': [(8.70, 9.00), (9.33, 9.57), (9.89, 10.13), (10.22, 10.46), (10.70, 11.30), (9.66, 9.84)]}
def unfold_means(d, mask, variables, intervals='nominal', perm=None, **kw):
    """Per-state means of event variables. In mass interval k: <v>_k = sum_j F_kj mu_j + F_kb * beta(m_k), beta linear in mass between the two sidebands.
    Unknowns (mu1, mu2, mu3, beta_lo, beta_hi). Solved exactly (5 intervals) or by weighted least squares (6). Returns dict var -> dict(mu[5], cov[5,5], chi2)."""
    iv = INTERVALS[intervals]
    m = d['m'][mask]; ib = d['ib'][mask]
    h = np.bincount(ib, minlength=NB).astype(float)
    lo, hi = float(d['pt'][mask].min()), float(d['pt'][mask].max())
    q = fit(h, shape=slice_shape(lo, hi), **kw)
    p1, p2, p3, b = q['parts']; tot = p1 + p2 + p3 + b
    K = len(iv); F = np.zeros((K, 4)); mc = np.zeros(K); sel = []
    for k, (a, c) in enumerate(iv):
        s = (CEN > a) & (CEN < c); F[k] = [p1[s].sum(), p2[s].sum(), p3[s].sum(), b[s].sum()]; F[k] /= tot[s].sum()
        mc[k] = (CEN[s] * b[s]).sum() / b[s].sum(); sel.append((m > a) & (m < c))
    t = (mc - mc[0]) / (mc[4] - mc[0])
    A = np.zeros((K, 5)); A[:, :3] = F[:, :3]; A[:, 3] = F[:, 3] * (1 - t); A[:, 4] = F[:, 3] * t
    out = {'fit': q, 'F': F, 'n': [int(s.sum()) for s in sel]}
    for name in variables:
        v = d[name][mask].astype(float)
        if perm is not None: v = v[perm]
        mk = np.array([v[s].mean() for s in sel]); ek = np.array([v[s].std() / np.sqrt(s.sum()) for s in sel])
        W = np.diag(1 / ek**2); C = np.linalg.inv(A.T @ W @ A); u = C @ (A.T @ W @ mk)
        out[name] = dict(mu=u, cov=C, chi2=float((((mk - A @ u) / ek)**2).sum()), raw=mk, raw_err=ek)
    return out
def diffs(o):
    """(1S-2S, 1S-3S, 2S-3S) and errors from an unfold_means entry"""
    u, C = o['mu'], o['cov']; r = []
    for i, j in ((0, 1), (0, 2), (1, 2)): r.append((u[i] - u[j], np.sqrt(C[i, i] + C[j, j] - 2 * C[i, j])))
    return r
