"""Rotated-cone control at full statistics with NanoAOD track-jets (SoftActivityJet): flags for track-jets inside cones rotated by +-90 deg in phi (same eta) and mirrored in eta."""
import glob, numpy as np, awkward as ak
dphi = lambda a, b: (a - b + np.pi) % (2 * np.pi) - np.pi
acc = {}
def add(k, v, t=np.float32): acc.setdefault(k, []).append(np.asarray(v).astype(t))
C = ['m', 'pt', 'y', 'PV_ndof', 'HLT_Dimuon8_Upsilon_Barrel', 'mu1_softId', 'mu2_softId', 'mu1_dz', 'mu2_dz', 'mu1_pt', 'mu2_pt', 'mu1_eta', 'mu2_eta', 'mu1_phi', 'mu2_phi',
     'mu1_pfRelIso03_chg', 'mu2_pfRelIso03_chg', 'SoftActivityJet_pt', 'SoftActivityJet_eta', 'SoftActivityJet_phi']
for f in sorted(glob.glob('../../cache/quarkonia_v1/MuOnia_Run2016*/*.parquet')):
    a = ak.from_parquet(f, columns=C)
    a = a[a.HLT_Dimuon8_Upsilon_Barrel & (a.m > 8.7) & (a.m < 11.3) & (abs(a.mu1_dz) < 0.1) & (abs(a.mu2_dz) < 0.1) & a.mu1_softId & a.mu2_softId & (a.pt > 8) & (a.pt < 28) & (abs(a.y) < 1.2)]
    for k in ('m', 'pt', 'y', 'PV_ndof'): add(k, a[k])
    add('iso', a.mu1_pfRelIso03_chg * a.mu1_pt + a.mu2_pfRelIso03_chg * a.mu2_pt)
    je, jf, jp = a.SoftActivityJet_eta, a.SoftActivityJet_phi, a.SoftActivityJet_pt
    notmu = (np.hypot(je - a.mu1_eta, dphi(jf, a.mu1_phi)) > 0.4) & (np.hypot(je - a.mu2_eta, dphi(jf, a.mu2_phi)) > 0.4)
    add('nsaj_clean', ak.sum(notmu, axis=1), np.int8)
    for nm, sgn in (('rot', 1.0), ('mir', -1.0)):
        for R in (0.4, 0.6):
            n = 0
            for i in ('1', '2'):
                for r in (np.pi / 2, -np.pi / 2):
                    n = n + ak.sum(notmu & (np.hypot(je - sgn * a['mu' + i + '_eta'], dphi(jf, a['mu' + i + '_phi'] + r)) < R), axis=1)
            add('n_%s_%g' % (nm, R), n, np.int8)
    # near the muons but outside the isolation cones: annulus 0.4-0.8 around either muon
    n = ak.sum(notmu & ((np.hypot(je - a.mu1_eta, dphi(jf, a.mu1_phi)) < 0.8) | (np.hypot(je - a.mu2_eta, dphi(jf, a.mu2_phi)) < 0.8)), axis=1); add('n_near_0.8', n, np.int8)
    add('etamin', np.minimum(abs(a.mu1_eta), abs(a.mu2_eta)))
    print(f[-20:], len(a), flush=True)
np.savez('ups3.npz', **{k: np.concatenate(v) for k, v in acc.items()})
