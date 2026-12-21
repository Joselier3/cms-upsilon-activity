"""Skim quarkonium dimuon candidates. usage: skim.py <dataset> <worker> <nworkers> [max_files]"""
import sys, numpy as np, awkward as ak
sys.path.insert(0, '/path/to/project/lib')
import cmsod
ds, w, nw = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
mf = int(sys.argv[4]) if len(sys.argv) > 4 else None
ONIA = 'MuOnia' in ds
MLO, MHI = (8.3, 11.7) if ONIA else (2.6, 4.2)
TRIG = ['HLT_Dimuon13_PsiPrime', 'HLT_Dimuon13_Upsilon', 'HLT_Dimuon20_Jpsi', 'HLT_Dimuon16_Jpsi',
        'HLT_Dimuon8_PsiPrime_Barrel', 'HLT_Dimuon8_Upsilon_Barrel', 'HLT_Dimuon0er16_Jpsi_NoOS_NoVertexing',
        'HLT_Dimuon6_Jpsi_NoVertexing', 'HLT_Dimuon0_Phi_Barrel', 'HLT_DoubleMu4_3_Jpsi_Displaced',
        'HLT_Dimuon0_Jpsi_Muon', 'HLT_Dimuon0_Upsilon_Muon', 'HLT_Mu7p5_Track2_Jpsi', 'HLT_Mu7p5_Track2_Upsilon',
        'HLT_Mu7p5_L2Mu2_Jpsi', 'HLT_Mu7p5_L2Mu2_Upsilon']
MU = ['pt', 'eta', 'phi', 'charge', 'softId', 'mediumId', 'looseId', 'isGlobal', 'dz', 'dxy', 'dxyErr', 'sip3d',
      'pfRelIso03_chg', 'pfRelIso03_all', 'miniPFRelIso_chg', 'jetIdx']
EV = ['PV_ndof', 'PV_score', 'PV_chi2', 'PV_npvs', 'PV_npvsGood', 'PV_z', 'nOtherPV', 'nJet', 'nMuon', 'nSV', 'nIsoTrack',
      'SoftActivityJetNjets2', 'SoftActivityJetNjets5', 'SoftActivityJetNjets10', 'SoftActivityJetHT',
      'SoftActivityJetHT2', 'SoftActivityJetHT5', 'SoftActivityJetHT10', 'fixedGridRhoFastjetAll',
      'fixedGridRhoFastjetCentralChargedPileUp']
JAG = ['SoftActivityJet_pt', 'SoftActivityJet_eta', 'SoftActivityJet_phi', 'Jet_pt', 'Jet_eta', 'Jet_phi', 'OtherPV_z',
       'IsoTrack_pt', 'IsoTrack_eta', 'IsoTrack_phi', 'IsoTrack_fromPV']
if not ONIA:  # lighter Charmonium pass: network-bound, keep only what the psi(2S)/J/psi trend needs
    TRIG = ['HLT_Dimuon13_PsiPrime', 'HLT_Dimuon20_Jpsi', 'HLT_Dimuon16_Jpsi', 'HLT_Dimuon8_PsiPrime_Barrel']
    MU = ['pt', 'eta', 'phi', 'charge', 'softId', 'looseId', 'dz', 'dxy', 'dxyErr', 'sip3d', 'pfRelIso03_chg']
    EV = ['PV_ndof', 'PV_npvs', 'PV_npvsGood', 'nJet', 'SoftActivityJetNjets2', 'SoftActivityJetNjets5', 'SoftActivityJetHT']
    JAG = []
BR = ['Muon_' + x for x in MU] + EV + JAG + TRIG
MMU = 0.105658

def select(a):
    mu = ak.zip({k: a['Muon_' + k] for k in MU})
    mu = mu[(mu.pt > 3.0) & (abs(mu.eta) < 2.4) & mu.looseId]
    c = ak.combinations(mu, 2, fields=['a', 'b'])
    px = c.a.pt * np.cos(c.a.phi) + c.b.pt * np.cos(c.b.phi)
    py = c.a.pt * np.sin(c.a.phi) + c.b.pt * np.sin(c.b.phi)
    pz = c.a.pt * np.sinh(c.a.eta) + c.b.pt * np.sinh(c.b.eta)
    e = np.sqrt((c.a.pt * np.cosh(c.a.eta))**2 + MMU**2) + np.sqrt((c.b.pt * np.cosh(c.b.eta))**2 + MMU**2)
    m = np.sqrt(np.maximum(e**2 - px**2 - py**2 - pz**2, 0))
    pt = np.sqrt(px**2 + py**2)
    ok = (m > MLO) & (m < MHI) & (c.a.charge * c.b.charge < 0)
    ptk = ak.where(ok, pt, -1.0)
    best = ak.argmax(ptk, axis=1, keepdims=True)
    has = ak.fill_none(ak.max(ptk, axis=1), -1.0) > 0
    out = {}
    def first(x):
        return ak.to_numpy(ak.flatten(x[best][has]))
    out['m'] = first(m); out['pt'] = first(pt)
    out['y'] = first(0.5 * np.log((e + pz) / (e - pz))); out['phi'] = first(np.arctan2(py, px))
    out['npair'] = ak.to_numpy(ak.sum(ok, axis=1)[has])
    for k in MU:
        out['mu1_' + k] = first(c.a[k]); out['mu2_' + k] = first(c.b[k])
    ah = a[has]
    for k in ['run', 'luminosityBlock', 'event'] + EV:
        out[k] = ak.to_numpy(ah[k])
    for k in TRIG:
        if k in a.fields:
            out[k] = ak.to_numpy(ah[k])
    for k in JAG:
        out[k] = ah[k]
    return ak.zip(out, depth_limit=1)

fl = cmsod.files(ds, mf)
fl = [u for i, u in enumerate(fl) if i % nw == w]
tag = 'quarkonia_v1' if mf is None else 'quarkonia_test'
cmsod.skim(tag, ds, BR, select, triggers=None if ONIA else TRIG, file_list=fl)
print('done', ds, w, cmsod.skim_counts(tag, ds))
