"""Verifier reduction of an Upsilon-trigger dimuon parquet (cache or own raw skim) to flat npz with my own topology variables."""
import sys, os, glob, numpy as np, awkward as ak, pyarrow.parquet as pq
COLS = ['m','pt','y','phi','mu1_pt','mu2_pt','mu1_eta','mu2_eta','mu1_phi','mu2_phi','mu1_dz','mu2_dz','mu1_jetIdx','mu2_jetIdx',
        'run','event','PV_ndof','PV_npvs','SoftActivityJet_pt','SoftActivityJet_eta','SoftActivityJet_phi','Jet_pt','Jet_eta','Jet_phi']
OPT = ['mu1_softId','mu2_softId','mu1_charge','mu2_charge','HLT_Dimuon8_Upsilon_Barrel','SoftActivityJetHT','npair']
def pad(x, n, fill=0.0):
    return ak.to_numpy(ak.fill_none(ak.pad_none(x, n, clip=True), fill)).astype(np.float32)
def dphi(a, b):
    return (a-b+np.pi) % (2*np.pi) - np.pi
def sph(px, py, w, iso):
    # linearised transverse sphericity; px,py,w arrays (n,k): w = 1/pT weights (0 for absent); iso = isotropic scalar sum
    sxx = (px*px*w).sum(1) + iso/2; syy = (py*py*w).sum(1) + iso/2; sxy = (px*py*w).sum(1)
    tr = sxx+syy; d = np.sqrt((sxx-syy)**2 + 4*sxy**2)
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.where(tr>0, (tr-d)/tr, -1.0)   # 2*lam2/(lam1+lam2)
def reduce(path, need_ht=True):
    sch = pq.ParquetFile(path).schema_arrow.names
    cols = COLS + [c for c in OPT if c in sch]
    a = ak.from_parquet(path, columns=cols)
    sel = (a.pt>8)&(a.pt<50)&(abs(a.y)<1.2)&(abs(a.mu1_dz)<0.1)&(abs(a.mu2_dz)<0.1)&(a.m>8.7)&(a.m<11.3)
    if 'mu1_softId' in sch: sel = sel & a.mu1_softId & a.mu2_softId
    if 'mu1_charge' in sch: sel = sel & (a.mu1_charge != a.mu2_charge)
    if 'HLT_Dimuon8_Upsilon_Barrel' in sch: sel = sel & a.HLT_Dimuon8_Upsilon_Barrel
    a = a[ak.fill_none(sel, False)]
    o = {k: ak.to_numpy(a[k]) for k in ['m','pt','y','phi','mu1_pt','mu2_pt','mu1_eta','mu2_eta','mu1_phi','mu2_phi','run','event','PV_ndof','PV_npvs']}
    K = 6
    jp = pad(a.SoftActivityJet_pt, K); je = pad(a.SoftActivityJet_eta, K, 99.); jf = pad(a.SoftActivityJet_phi, K)
    nst = ak.to_numpy(ak.num(a.SoftActivityJet_pt))
    sumst = jp.sum(1)
    if 'SoftActivityJetHT' in sch: ht = ak.to_numpy(a.SoftActivityJetHT)
    else: ht = sumst.copy()
    rem = np.maximum(ht - sumst, 0)
    m1 = np.zeros(jp.shape, bool); m2 = np.zeros(jp.shape, bool)
    for s, mm in (('mu1', m1), ('mu2', m2)):
        dr = np.hypot(je - o[s+'_eta'][:, None], dphi(jf, o[s+'_phi'][:, None]))
        mm |= (dr < 0.4) & (jp > 0)
    mat = m1 | m2
    px = jp*np.cos(jf); py = jp*np.sin(jf)
    with np.errstate(divide='ignore'): w = np.where(jp > 0, 1/jp, 0)
    # A: muon-inclusive
    o['S_incl'] = sph(px, py, w, rem)
    # B: muon-free, drop matched jets, add dimuon as one vector
    wB = np.where(mat, 0, w)
    ux = o['pt']*np.cos(o['phi']); uy = o['pt']*np.sin(o['phi'])
    pxB = np.concatenate([px, ux[:, None]], 1); pyB = np.concatenate([py, uy[:, None]], 1); wBB = np.concatenate([wB, (1/o['pt'])[:, None]], 1)
    o['S_ups'] = sph(pxB, pyB, wBB, rem)
    # B2: subtract muon vectors from matched jets instead of dropping
    px2 = px - m1*(o['mu1_pt']*np.cos(o['mu1_phi']))[:, None] - m2*(o['mu2_pt']*np.cos(o['mu2_phi']))[:, None]
    py2 = py - m1*(o['mu1_pt']*np.sin(o['mu1_phi']))[:, None] - m2*(o['mu2_pt']*np.sin(o['mu2_phi']))[:, None]
    p2 = np.hypot(px2, py2)
    with np.errstate(divide='ignore'): w2 = np.where((jp > 0) & (p2 > 0.3), 1/p2, 0)
    o['S_ups_sub'] = sph(np.concatenate([px2, ux[:, None]], 1), np.concatenate([py2, uy[:, None]], 1), np.concatenate([w2, (1/o['pt'])[:, None]], 1), rem)
    # C: recoil only
    o['S_rec'] = sph(px, py, wB, rem)
    # D: no isotropic remainder (stored jets only), muon-free
    o['S_ups_norem'] = sph(pxB, pyB, wBB, 0*rem)
    o['ht'] = ht; o['sumst'] = sumst; o['nst'] = nst
    o['pt_match'] = (jp*mat).sum(1); o['nmatch1'] = m1.sum(1); o['nmatch2'] = m2.sum(1)
    o['rest'] = ht - (jp*mat).sum(1)   # scalar track-jet pT outside the muon jets
    # jets: pT>20, |eta|<2.4, not a muon jet (jetIdx) and dR>0.4 from both muons
    J = 8
    Jp = pad(a.Jet_pt, J); Je = pad(a.Jet_eta, J, 99.); Jf = pad(a.Jet_phi, J)
    idx = np.arange(J)[None, :]
    ismu = (idx == ak.to_numpy(a.mu1_jetIdx)[:, None]) | (idx == ak.to_numpy(a.mu2_jetIdx)[:, None])
    near = np.zeros(Jp.shape, bool)
    for s in ('mu1', 'mu2'):
        near |= np.hypot(Je - o[s+'_eta'][:, None], dphi(Jf, o[s+'_phi'][:, None])) < 0.4
    good = (Jp > 20) & (abs(Je) < 2.4)
    for nm, g in (('', good & ~ismu & ~near), ('_idxonly', good & ~ismu), ('_nocln', good)):
        away = g & (abs(dphi(Jf, o['phi'][:, None])) > 2*np.pi/3)
        o['nj'+nm] = g.sum(1).astype(np.int8); o['nj_away'+nm] = away.sum(1).astype(np.int8)
    o['mu1_jetIdx'] = ak.to_numpy(a.mu1_jetIdx); o['mu2_jetIdx'] = ak.to_numpy(a.mu2_jetIdx)
    return o
if __name__ == '__main__':
    out = sys.argv[1]; paths = sys.argv[2:]
    parts = []
    for p in paths:
        r = reduce(p); parts.append(r); print(os.path.basename(p), len(r['m']), flush=True)
    np.savez(out, **{k: np.concatenate([q[k] for q in parts]) for k in parts[0]})
