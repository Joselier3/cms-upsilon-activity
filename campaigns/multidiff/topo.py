"""Topology ingredients shared by the Upsilon reduction, the charmonium reduction and the PF validation.
Given awkward arrays of track-jets (SoftActivityJet, <=6 stored, pT>1) and jets plus the two muons and the dimuon phi,
return flat numpy columns. Linearised transverse momentum tensor: T = sum_i pT_i * n_i n_i^T (n = (cos phi, sin phi))."""
import numpy as np, awkward as ak
def dphi(a, b): return (a - b + np.pi) % (2 * np.pi) - np.pi
def ingredients(sp, se, sf, jp, je, jf, m1e, m1f, m2e, m2f, uphi):
    o = {}
    drm = lambda e, f: np.minimum(np.sqrt((e - m1e)**2 + dphi(f, m1f)**2), np.sqrt((e - m2e)**2 + dphi(f, m2f)**2))
    sdr = drm(se, sf)
    for tag, s in (('all', sp > 0), ('nomu', sdr > 0.4)):
        p = sp[s]; f = sf[s]
        o[f'sa_{tag}_sum'] = ak.to_numpy(ak.sum(p, axis=1)).astype(np.float32)
        o[f'sa_{tag}_xx'] = ak.to_numpy(ak.sum(p * np.cos(f)**2, axis=1)).astype(np.float32)
        o[f'sa_{tag}_xy'] = ak.to_numpy(ak.sum(p * np.cos(f) * np.sin(f), axis=1)).astype(np.float32)
        o[f'sa_{tag}_n'] = ak.to_numpy(ak.sum(s, axis=1)).astype(np.int8)
    o['sa_min'] = ak.to_numpy(ak.fill_none(ak.min(sp, axis=1), 0.)).astype(np.float32)   # softest stored track-jet
    o['sa_nstored'] = ak.to_numpy(ak.num(sp)).astype(np.int8)
    jdr = drm(je, jf); cl = (jdr > 0.4) & (abs(je) < 2.4)
    ad = abs(dphi(jf, uphi))
    for t in (20, 30):
        g = cl & (jp > t)
        o[f'nj{t}'] = ak.to_numpy(ak.sum(g, axis=1)).astype(np.int8)
        o[f'nj{t}_away'] = ak.to_numpy(ak.sum(g & (ad > 2 * np.pi / 3), axis=1)).astype(np.int8)
    o['nj20_all'] = ak.to_numpy(ak.sum((jp > 20) & (abs(je) < 2.4), axis=1)).astype(np.int8)   # includes jets holding the muons
    jc = jp[cl]; i = ak.argmax(jc, axis=1, keepdims=True)
    o['j1_pt'] = ak.to_numpy(ak.fill_none(ak.firsts(jc[i]), 0.)).astype(np.float32)
    o['j1_adphi'] = ak.to_numpy(ak.fill_none(ak.firsts(ad[cl][i]), -1.)).astype(np.float32)
    return o
def sphericity(sm, xx, xy, iso=0.):
    """Transverse sphericity 2*l2/(l1+l2) of T + (iso/2)*1 ; sm = trace of T. Returns -1 when the trace is zero."""
    sm = np.asarray(sm, float); xx = np.asarray(xx, float); xy = np.asarray(xy, float); yy = sm - xx
    tr = sm + iso
    d = np.sqrt((xx - yy)**2 + 4 * xy**2)
    with np.errstate(all='ignore'):
        s = np.where(tr > 0, (tr - d) / tr, -1.)
    return s
