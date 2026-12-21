"""Reduce cache/quarkonia_v1 MuOnia skim to a compact npz with many nearby-activity variables. usage: reduce2.py out.npz"""
import sys, glob, numpy as np, awkward as ak
out = sys.argv[1]
MMU = 0.105658
def dphi(a, b): return (a - b + np.pi) % (2 * np.pi) - np.pi
acc = {}
def add(k, v, t=np.float32): acc.setdefault(k, []).append(np.asarray(v).astype(t))
JG = ['Jet_pt', 'Jet_eta', 'Jet_phi', 'SoftActivityJet_pt', 'SoftActivityJet_eta', 'SoftActivityJet_phi', 'IsoTrack_pt', 'IsoTrack_eta', 'IsoTrack_phi', 'IsoTrack_fromPV']
MU = ['pt', 'eta', 'phi', 'charge', 'softId', 'dz', 'sip3d', 'pfRelIso03_chg', 'pfRelIso03_all', 'miniPFRelIso_chg', 'jetIdx', 'mediumId', 'isGlobal', 'dxy', 'dxyErr']
EV = ['m', 'pt', 'y', 'phi', 'PV_ndof', 'PV_npvs', 'npair', 'nMuon', 'nJet', 'nIsoTrack', 'fixedGridRhoFastjetAll', 'SoftActivityJetNjets2', 'SoftActivityJetHT', 'run', 'luminosityBlock', 'event',
      'HLT_Dimuon13_Upsilon', 'HLT_Dimuon8_Upsilon_Barrel']
for ds in ['MuOnia_Run2016G', 'MuOnia_Run2016H']:
    for f in sorted(glob.glob(f'../../cache/quarkonia_v1/{ds}/*.parquet')):
        a = ak.from_parquet(f, columns=EV + ['mu1_' + k for k in MU] + ['mu2_' + k for k in MU] + JG)
        a = a[(a.HLT_Dimuon13_Upsilon | a.HLT_Dimuon8_Upsilon_Barrel) & (a.m > 8.6) & (a.m < 11.4) & (abs(a.mu1_dz) < 0.1) & (abs(a.mu2_dz) < 0.1) & a.mu1_softId & a.mu2_softId & (a.pt > 8)]
        for k in ['m', 'pt', 'y', 'phi', 'PV_ndof', 'fixedGridRhoFastjetAll', 'SoftActivityJetHT']: add(k, a[k])
        for k in ['PV_npvs', 'npair', 'nMuon', 'nJet', 'nIsoTrack', 'SoftActivityJetNjets2']: add(k, a[k], np.int16)
        add('run', a.run, np.int32); add('lumi', a.luminosityBlock, np.int32); add('event', a.event, np.int64)
        add('t13', a.HLT_Dimuon13_Upsilon, bool); add('t8', a.HLT_Dimuon8_Upsilon_Barrel, bool); add('isH', np.full(len(a), 'Run2016H' in ds), bool)
        # upsilon eta
        px = a.mu1_pt * np.cos(a.mu1_phi) + a.mu2_pt * np.cos(a.mu2_phi); py = a.mu1_pt * np.sin(a.mu1_phi) + a.mu2_pt * np.sin(a.mu2_phi)
        pz = a.mu1_pt * np.sinh(a.mu1_eta) + a.mu2_pt * np.sinh(a.mu2_eta)
        ueta = np.arcsinh(pz / np.sqrt(px**2 + py**2)); uphi = np.arctan2(py, px)
        add('ueta', ueta)
        for i in ('1', '2'):
            p = 'mu' + i + '_'
            for k in ('pt', 'eta', 'phi', 'sip3d'): add(p + k, a[p + k])
            add(p + 'q', a[p + 'charge'], np.int8); add(p + 'jetIdx', a[p + 'jetIdx'], np.int16)
            add(p + 'med', a[p + 'mediumId'], bool); add(p + 'glb', a[p + 'isGlobal'], bool)
            add(p + 'dxysig', abs(a[p + 'dxy']) / a[p + 'dxyErr'])
            add(p + 'ichg', a[p + 'pfRelIso03_chg'] * a[p + 'pt']); add(p + 'iall', a[p + 'pfRelIso03_all'] * a[p + 'pt'])
            add(p + 'imini', a[p + 'miniPFRelIso_chg'] * a[p + 'pt'])
        objs = {'u': (ueta, uphi), 'm1': (a.mu1_eta, a.mu1_phi), 'm2': (a.mu2_eta, a.mu2_phi)}
        for pre, thr in (('Jet', 0.), ('SoftActivityJet', 0.), ('IsoTrack', 0.)):
            jp, je, jf = a[pre + '_pt'], a[pre + '_eta'], a[pre + '_phi']
            for on, (oe, of) in objs.items():
                dr = np.sqrt((je - oe)**2 + dphi(jf, of)**2)
                add(f'dr_{pre}_{on}', ak.fill_none(ak.min(dr, axis=1), 9.))
                i = ak.argmin(dr, axis=1, keepdims=True)
                add(f'pt_{pre}_{on}', ak.fill_none(ak.firsts(jp[i]), 0.))
                if pre == 'IsoTrack':
                    pv = a.IsoTrack_fromPV >= 2
                    add(f'dr_IsoTrackPV_{on}', ak.fill_none(ak.min(dr[pv], axis=1), 9.))
                if pre == 'Jet':  # jets that do not contain either muon (dR>0.4 from both)
                    cl = (np.sqrt((je - a.mu1_eta)**2 + dphi(jf, a.mu1_phi)**2) > 0.4) & (np.sqrt((je - a.mu2_eta)**2 + dphi(jf, a.mu2_phi)**2) > 0.4)
                    add(f'dr_JetClean_{on}', ak.fill_none(ak.min(dr[cl], axis=1), 9.))
        # pt of the jet matched to each muon
        for i in ('1', '2'):
            ji = a['mu' + i + '_jetIdx']
            add(f'mu{i}_jetpt', ak.fill_none(ak.firsts(a.Jet_pt[ak.singletons(ak.mask(ji, ji >= 0))]), 0.))
        print(f[-20:], len(a), flush=True)
np.savez(out, **{k: np.concatenate(v) for k, v in acc.items()})
