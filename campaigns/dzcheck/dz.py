"""dzcheck helpers: load the no-dz reduced sample in the layout md.py expects."""
import sys, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'multidiff'))
import md
from md import NB, LO, HI, BW, CEN
from topo import sphericity
CUTS = [0.03, 0.05, 0.1, 0.2, 0.5, 1e9]; CN = ['0.03', '0.05', '0.1', '0.2', '0.5', 'none']
def load(keys=None):
    P = [np.load(os.path.join(HERE, '../../cache/dzcheck_v1/part%d.npz' % k)) for k in range(3)]
    ks = P[0].files if keys is None else keys
    d = {k: np.concatenate([p[k] for p in P]) for k in ks}
    d['dzmax'] = np.maximum(np.abs(d['dz1']), np.abs(d['dz2'])); d['ddz'] = np.abs(d['dz1'] - d['dz2'])
    d['ib'] = np.clip(((d['m'] - LO) / BW).astype(int), 0, NB - 1).astype(np.int16)
    if 'sa_nomu_sum' in d:
        rem = np.maximum(d['SoftActivityJetHT'] - d['sa_all_sum'], 0); up, uf = d['pt'].astype(float), d['uphi'].astype(float)
        st = sphericity(d['sa_nomu_sum'] + up, d['sa_nomu_xx'] + up * np.cos(uf)**2, d['sa_nomu_xy'] + up * np.cos(uf) * np.sin(uf), rem)
        d['ucls'] = np.digitize(st, md.CFG['st_ups_bounds']).astype(np.int8)
        for k in ('sa_all_sum', 'sa_nomu_sum', 'sa_nomu_xx', 'sa_nomu_xy', 'uphi', 'SoftActivityJetHT'): del d[k]
    return d
def hist(d, mask): return np.bincount(d['ib'][mask], minlength=NB).astype(float)
def yields(q):
    """(N1, N2, N3) and errors from an md.fit result"""
    n1, e1 = q['v']['n1'], q['e']['n1']
    n2 = n1 * q['r21']; n3 = n1 * q['r31']
    return np.array([n1, n2, n3]), np.array([e1, n2 * np.hypot(e1 / n1, q['e21'] / q['r21']), n3 * np.hypot(e1 / n1, q['e31'] / q['r31'])])
PUE = [0, 10, 15, 19, 23, 999]; PUN = ['npvs<=10', '11-15', '16-19', '20-23', '>=24']        # quartile edges 15, 19, 23; first quartile split at 10
def pubin(d): return np.searchsorted(PUE, d['PV_npvs'], side='left') - 1
def effs(d, sel, pas, shape, **kw):
    """pass fractions per state and their ratios from separate fits to passing and failing samples"""
    qp = md.fit(hist(d, sel & pas), shape=shape, **kw); qf = md.fit(hist(d, sel & ~pas), shape=shape, **kw)
    yp, ep = yields(qp); yf, ef = yields(qf)
    eff = yp / (yp + yf); ee = np.sqrt((yf * ep)**2 + (yp * ef)**2) / (yp + yf)**2
    rho = yf[0] / yp[0]; erho = rho * np.hypot(ep[0] / yp[0], ef[0] / yf[0]); o = dict(eff=eff, eeff=ee, qp=qp, qf=qf, rho=rho)
    for r, er in (('r21', 'e21'), ('r31', 'e31'), ('r32', 'e32')):
        x = qf[r] / qp[r]; ex = x * np.hypot(qf[er] / qf[r], qp[er] / qp[r])
        if r == 'r32':   # eff3/eff2 = (1+rho2)/(1+rho2 x), rho2 = N2f/N2p
            rh = rho * qf['r21'] / qp['r21']
        else: rh = rho
        E = (1 + rh) / (1 + rh * x); eE = np.hypot((1 + rh) * rh / (1 + rh * x)**2 * ex, (1 - x) / (1 + rh * x)**2 * erho)
        o['E' + r[1:]] = E; o['eE' + r[1:]] = eE; o['x' + r[1:]] = x; o['ex' + r[1:]] = ex      # x = R(fail)/R(pass)
    o['mass'] = (qp['v']['s'] * 9.4604, qf['v']['s'] * 9.4604); o['sig'] = (qp['v']['sig'], qf['v']['sig']); o['chi2'] = (qp['chi2'] / qp['ndf'], qf['chi2'] / qf['ndf']); o['valid'] = qp['valid'] and qf['valid']
    return o
def dratio(d, mask, flag, PTE, nq=8, minn=8000, **kw):
    """lead02 / M7 local-activity double ratio flag/~flag in cells of nq PV_ndof quantiles (recomputed inside mask) x pT bins. Returns population-weighted (M7) and lead02-weighted means."""
    n = len(d['m']); npt = len(PTE) - 1; ip = np.clip(np.searchsorted(PTE, d['pt'], side='right') - 1, 0, npt - 1)
    idx = np.full(n, -1, np.int64); w = np.where(mask)[0]
    q = md.qedges(d['PV_ndof'][w], nq); idx[w] = np.clip(np.searchsorted(q, d['PV_ndof'][w], side='right') - 1, 0, nq - 1) * npt + ip[w]
    HA = md.hists(d, idx, nq * npt, ~flag); HB = md.hists(d, idx, nq * npt, flag); xs, es, ws = [], [], []
    for c in range(nq * npt):
        if HA[c].sum() < minn or HB[c].sum() < minn: continue
        a, b = md.fit(HA[c], **kw), md.fit(HB[c], **kw)
        if not (a['valid'] and b['valid']): continue
        x = [b[r] / a[r] for r in ('r21', 'r31', 'r32')]; e = [x[k] * np.hypot(a[er] / a[r], b[er] / b[r]) for k, (r, er) in enumerate((('r21', 'e21'), ('r31', 'e31'), ('r32', 'e32')))]
        if max(e[k] / x[k] for k in range(3)) > 0.3 or min(x) <= 0: continue
        xs.append(x); es.append(e); ws.append(HA[c].sum() * HB[c].sum() / (HA[c].sum() + HB[c].sum()))
    if len(xs) < 2: return None
    x, e = np.array(xs), np.array(es); wt = (x / e)**2; mu = (wt * x).sum(0) / wt.sum(0); er = np.sqrt((wt**2 * e**2).sum(0)) / wt.sum(0)
    wc = np.array(ws)[:, None] * np.ones(3); muc = (wc * x).sum(0) / wc.sum(0); erc = np.sqrt((wc**2 * e**2).sum(0)) / wc.sum(0)
    return dict(mu=muc, er=erc, chi2=(((x - muc) / e)**2).sum(0), ncell=len(x), mu_l2=mu, er_l2=er)
PTE7 = np.array([8, 9, 10, 11.5, 13, 15, 18, 22, 28.])
def wcsv(path, rows):
    import csv
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, keys); w.writeheader(); [w.writerow({k: (round(float(v), 5) if isinstance(v, (float, np.floating)) else v) for k, v in r.items()}) for r in rows]
