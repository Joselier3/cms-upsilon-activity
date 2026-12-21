"""Single-peak binned Poisson fits for J/psi and psi(2S), sharing the Crystal-Ball+Gaussian shape of upsfit."""
import numpy as np
from iminuit import Minuit
from upsfit import peak
MJ, MP = 3.0969, 3.6861
WIN = {'J': (2.95, 3.25, 60, MJ), 'P': (3.45, 3.95, 100, MP)}
def fit1(m, which, shape=None, sig=None, s=None):
    lo, hi, nb, M = WIN[which]
    edg = np.linspace(lo, hi, nb + 1); cen = 0.5 * (edg[1:] + edg[:-1]); bw = edg[1] - edg[0]
    h, _ = np.histogram(m, edg); tot = h.sum(); xx = (cen - M) / (hi - lo)
    def mod(p):
        N, s_, sg, al, f, k, nbk, c1, c2 = p
        b = np.exp(c1 * xx + c2 * xx * xx); b = nbk * b / b.sum()
        return N * bw * peak(cen, s_ * M, sg, al, 2.0, f, k) + b
    def nll(*p):
        mu = np.maximum(mod(p), 1e-9)
        return 2 * np.sum(mu - h + np.where(h > 0, h * np.log(np.where(h > 0, h, 1) / mu), 0))
    names = ['N', 's', 'sig', 'al', 'f', 'k', 'nb', 'c1', 'c2']
    st = dict(N=0.5 * tot, s=1.0, sig=0.03 * M / MJ, al=1.6, f=0.6, k=1.8, nb=0.5 * tot, c1=-0.5, c2=0.)
    if shape: st.update(shape)
    if sig: st['sig'] = sig
    if s: st['s'] = s
    mn = Minuit(nll, **st, name=names); mn.errordef = 1
    mn.limits['N'] = (0, None); mn.limits['nb'] = (0, None); mn.limits['s'] = (0.995, 1.005); mn.limits['sig'] = (0.01, 0.08)
    mn.limits['al'] = (0.5, 4); mn.limits['f'] = (0.05, 1); mn.limits['k'] = (1.1, 4)
    if shape:
        for q in ('al', 'f', 'k'): mn.fixed[q] = True
    if sig: mn.fixed['sig'] = True
    if s: mn.fixed['s'] = True
    mn.migrad()
    if not mn.valid: mn.migrad()
    mn.hesse(); v = mn.values.to_dict(); e = mn.errors.to_dict()
    return dict(v=v, e=e, chi2=mn.fval, ndf=nb - mn.nfit, valid=mn.valid, h=h, mu=mod([v[q] for q in names]), cen=cen, n=int(tot),
                bkg=mod([0 if q == 'N' else v[q] for q in names]))
def ratio(mJ, mP, shape, sigratio, free_J=False):
    """psi(2S)/J/psi yield ratio: J/psi fit floats width+scale; psi(2S) uses scaled width and same scale."""
    a = fit1(mJ, 'J', shape=None if free_J else shape)
    if free_J and a['valid']: shape = {q: a['v'][q] for q in ('al', 'f', 'k')}
    b = fit1(mP, 'P', shape=shape, sig=a['v']['sig'] * sigratio, s=a['v']['s'])
    r = b['v']['N'] / a['v']['N']; e = r * np.hypot(b['e']['N'] / b['v']['N'], a['e']['N'] / a['v']['N'])
    return r, e, a, b
