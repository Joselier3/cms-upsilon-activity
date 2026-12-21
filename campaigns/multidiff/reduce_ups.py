"""Reduce cache/quarkonia_v1 MuOnia skim -> ups_md.npz with topology ingredients. Nominal selection applied:
HLT_Dimuon8_Upsilon_Barrel, pT>8, |y|<1.2, both muons soft-ID and |dz|<0.1 cm, 8.6<m<11.4."""
import glob, numpy as np, awkward as ak
from topo import ingredients
acc = {}
def add(k, v, t=None): acc.setdefault(k, []).append(np.asarray(v) if t is None else np.asarray(v).astype(t))
MU = ['pt', 'eta', 'phi', 'softId', 'dz', 'pfRelIso03_chg']
EV = ['m', 'pt', 'y', 'phi', 'PV_ndof', 'PV_npvs', 'run', 'luminosityBlock', 'event', 'HLT_Dimuon8_Upsilon_Barrel',
      'SoftActivityJetHT', 'SoftActivityJetHT2', 'SoftActivityJetHT5', 'SoftActivityJetHT10', 'SoftActivityJetNjets2', 'SoftActivityJetNjets5', 'SoftActivityJetNjets10']
JG = ['Jet_pt', 'Jet_eta', 'Jet_phi', 'SoftActivityJet_pt', 'SoftActivityJet_eta', 'SoftActivityJet_phi']
for ds in ['MuOnia_Run2016G', 'MuOnia_Run2016H']:
    for f in sorted(glob.glob(f'../../cache/quarkonia_v1/{ds}/*.parquet')):
        a = ak.from_parquet(f, columns=EV + ['mu1_' + k for k in MU] + ['mu2_' + k for k in MU] + JG)
        a = a[a.HLT_Dimuon8_Upsilon_Barrel & (a.m > 8.6) & (a.m < 11.4) & (abs(a.mu1_dz) < 0.1) & (abs(a.mu2_dz) < 0.1) & a.mu1_softId & a.mu2_softId & (a.pt > 8) & (abs(a.y) < 1.2)]
        for k in ['m', 'pt', 'y', 'phi', 'PV_ndof', 'SoftActivityJetHT', 'SoftActivityJetHT2', 'SoftActivityJetHT5', 'SoftActivityJetHT10']: add(k, a[k], np.float32)
        for k in ['PV_npvs', 'SoftActivityJetNjets2', 'SoftActivityJetNjets5', 'SoftActivityJetNjets10']: add(k, a[k], np.int16)
        add('run', a.run, np.int32); add('lumi', a.luminosityBlock, np.int32); add('event', a.event, np.int64); add('isH', np.full(len(a), 'Run2016H' in ds), bool)
        for i in ('1', '2'):
            for k in ('pt', 'eta', 'phi'): add(f'mu{i}_{k}', a[f'mu{i}_{k}'], np.float32)
            add(f'mu{i}_ichg', a[f'mu{i}_pfRelIso03_chg'] * a[f'mu{i}_pt'], np.float32)
        o = ingredients(a.SoftActivityJet_pt, a.SoftActivityJet_eta, a.SoftActivityJet_phi, a.Jet_pt, a.Jet_eta, a.Jet_phi, a.mu1_eta, a.mu1_phi, a.mu2_eta, a.mu2_phi, a.phi)
        for k, v in o.items(): add(k, v)
        print(f[-20:], len(a), flush=True)
np.savez('ups_md.npz', **{k: np.concatenate(v) for k, v in acc.items()})
print('rows', sum(len(x) for x in acc['m']))
