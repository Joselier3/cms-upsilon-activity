"""M1/M4 validation sample: PF-candidate slice matched to the NanoAOD skim rows (for SoftActivityJet/Jet). -> pf_ev.npz"""
import glob, numpy as np, awkward as ak
from topo import ingredients, sphericity, dphi
a = ak.from_parquet('pf_all.parquet')
a = a[a.HLT_Dimuon8_Upsilon_Barrel & (abs(a.y) < 1.2) & (a.pt > 8)]
key = ak.to_numpy(a.run).astype(np.int64) * 10**11 + ak.to_numpy(a.event).astype(np.int64)
print('PF nominal events', len(a), 'unique keys', len(np.unique(key)))
# --- match to cache
rows = None
for f in sorted(glob.glob('../../cache/quarkonia_v1/MuOnia_Run2016G/*.parquet')):
    b = ak.from_parquet(f, columns=['run', 'event'])
    kb = ak.to_numpy(b.run).astype(np.int64) * 10**11 + ak.to_numpy(b.event).astype(np.int64)
    hit = np.isin(kb, key)
    if hit.sum() == 0: continue
    print(f[-20:], 'matches', hit.sum())
    c = ak.from_parquet(f)[hit]; c['key'] = kb[hit]
    rows = c if rows is None else ak.concatenate([rows, c])
kc = ak.to_numpy(rows.key); o = np.argsort(kc); idx = np.searchsorted(kc[o], key); idx = np.clip(idx, 0, len(kc) - 1)
ok = kc[o][idx] == key; print('matched fraction', ok.mean())
a = a[ok]; c = rows[o][idx[ok]]
print('PV_ndof identical frac', np.mean(ak.to_numpy(a.PV_ndof) == ak.to_numpy(c.PV_ndof)), 'mass agree', np.mean(abs(ak.to_numpy(a.m) - ak.to_numpy(c.m)) < 1e-3))
# --- charged candidates
pid = abs(a.pf_pdgId); ch = ((pid == 211) | (pid == 11) | (pid == 13)) & (abs(a.pf_eta) < 2.4)
ismu = ((np.sqrt((a.pf_eta - a.mu1_eta)**2 + dphi(a.pf_phi, a.mu1_phi)**2) < 0.01) | (np.sqrt((a.pf_eta - a.mu2_eta)**2 + dphi(a.pf_phi, a.mu2_phi)**2) < 0.01)) & (pid == 13)
print('muon cands found per event', np.mean(ak.sum(ismu & ch, axis=1)))
adz = abs(a.pf_dz); hasdz = a.pf_dz != -1.0; pt = a.pf_pt
out = dict(m=a.m, pt=a.pt, y=a.y, PV_ndof=a.PV_ndof, PV_npvs=a.PV_npvs)
cnt = lambda s: ak.to_numpy(ak.sum(s, axis=1))
base = ch & ~ismu
for w in (0.1, 0.2, 0.3):
    out[f'n05_dz{w}'] = cnt(base & (pt > 0.5) & hasdz & (adz < w))
out['n05_sb'] = cnt(base & (pt > 0.5) & hasdz & (adz > 0.5) & (adz < 1.0))          # pileup sideband, width 0.5 in |dz|
out['n05_sb2'] = cnt(base & (pt > 0.5) & hasdz & (adz > 1.0) & (adz < 2.0))
out['n0405_pup'] = cnt(base & (pt > 0.4) & (pt <= 0.5) & (a.pf_puppiWeight == 1))
out['n0506_pup'] = cnt(base & (pt > 0.5) & (pt <= 0.6) & (a.pf_puppiWeight == 1))
for w in (0.1, 0.2, 0.3): out[f'n0506_dz{w}'] = cnt(base & (pt > 0.5) & (pt <= 0.6) & hasdz & (adz < w))
out['n0506_sb'] = cnt(base & (pt > 0.5) & (pt <= 0.6) & hasdz & (adz > 0.5) & (adz < 1.0))
out['n05_pup'] = cnt(base & (pt > 0.5) & (a.pf_puppiWeight == 1))
out['n05_nodz'] = cnt(base & (pt > 0.5) & ~hasdz)
# --- true charged-particle transverse sphericity (pT>0.5, |dz|<0.2), with and without the two muons
for tag, s in (('pup', ch & (pt > 0.5) & (a.pf_puppiWeight == 1)), ('pup_excmu', base & (pt > 0.5) & (a.pf_puppiWeight == 1)), ('incmu', ch & (pt > 0.5) & hasdz & (adz < 0.2)), ('excmu', base & (pt > 0.5) & hasdz & (adz < 0.2)), ('incmu_dz1', ch & (pt > 0.5) & hasdz & (adz < 0.1))):
    p, f = pt[s], a.pf_phi[s]
    sm, xx, xy = cnt(p), cnt(p * np.cos(f)**2), cnt(p * np.cos(f) * np.sin(f))
    out['St_' + tag] = sphericity(sm, xx, xy); out['sumpt_' + tag] = sm
# 'Upsilon as one object': vertex-associated non-muon tracks plus one vector (pT, phi) of the dimuon
s_ = base & (pt > 0.5) & (a.pf_puppiWeight == 1); p_, f_ = pt[s_], a.pf_phi[s_]; up, uf = ak.to_numpy(a.pt), ak.to_numpy(a.uphi)
out['St_pup_ups'] = sphericity(cnt(p_) + up, cnt(p_ * np.cos(f_)**2) + up * np.cos(uf)**2, cnt(p_ * np.cos(f_) * np.sin(f_)) + up * np.cos(uf) * np.sin(uf)); out['uphi'] = uf
# pileup-sideband tensor (to see how much pileup tracks bias the true sphericity)
s = ch & (pt > 0.5) & hasdz & (adz > 0.5) & (adz < 0.9)
out['sumpt_sb'] = cnt(pt[s])
# --- proxy ingredients from the matched NanoAOD rows
ing = ingredients(c.SoftActivityJet_pt, c.SoftActivityJet_eta, c.SoftActivityJet_phi, c.Jet_pt, c.Jet_eta, c.Jet_phi, c.mu1_eta, c.mu1_phi, c.mu2_eta, c.mu2_phi, c.phi)
out.update(ing)
for k in ['SoftActivityJetHT', 'SoftActivityJetHT2', 'SoftActivityJetHT5', 'SoftActivityJetNjets2', 'SoftActivityJetNjets5']: out[k] = c[k]
for k in ('mu1_pt', 'mu2_pt', 'mu1_phi', 'mu2_phi'): out[k] = a[k]
np.savez('pf_ev.npz', **{k: np.asarray(ak.to_numpy(v)) if not isinstance(v, np.ndarray) else v for k, v in out.items()})
print('saved', len(a))
