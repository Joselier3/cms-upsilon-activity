"""Reduce cache/quarkonia_v1 MuOnia -> cache/dzcheck_v1/part{k}.npz WITHOUT any dz requirement (the skim keeps all loose-muon pairs).
Selection otherwise nominal multidiff: HLT_Dimuon8_Upsilon_Barrel, 8<pT<50, |y|<1.2, soft-ID muons, 8.7<m<11.3. Usage: reduce.py k (k = 0,1,2 of 3 workers)."""
import glob, sys, os, numpy as np, awkward as ak
sys.path.insert(0, '../multidiff')
from topo import ingredients
k = int(sys.argv[1]); acc = {}
def add(n, v, t): acc.setdefault(n, []).append(np.asarray(v).astype(t))
MU = ['pt', 'eta', 'phi', 'softId', 'dz', 'pfRelIso03_chg']
EV = ['m', 'pt', 'y', 'phi', 'PV_ndof', 'PV_npvs', 'PV_npvsGood', 'PV_z', 'PV_score', 'nOtherPV', 'run', 'event', 'HLT_Dimuon8_Upsilon_Barrel', 'SoftActivityJetHT']
JG = ['Jet_pt', 'Jet_eta', 'Jet_phi', 'SoftActivityJet_pt', 'SoftActivityJet_eta', 'SoftActivityJet_phi', 'OtherPV_z']
files = sorted(glob.glob('../../cache/quarkonia_v1/MuOnia_Run2016*/*.parquet'))[k::3]
for f in files:
    a = ak.from_parquet(f, columns=EV + ['mu1_' + q for q in MU] + ['mu2_' + q for q in MU] + JG)
    a = a[a.HLT_Dimuon8_Upsilon_Barrel & (a.m > 8.7) & (a.m < 11.3) & a.mu1_softId & a.mu2_softId & (a.pt > 8) & (a.pt < 50) & (abs(a.y) < 1.2)]
    for q in ['m', 'pt', 'PV_ndof', 'PV_z', 'PV_score', 'SoftActivityJetHT']: add(q, a[q], np.float32)
    add('PV_npvs', a.PV_npvs, np.int16); add('PV_npvsGood', a.PV_npvsGood, np.int16); add('nOtherPV', a.nOtherPV, np.int8); add('isH', np.full(len(a), 'Run2016H' in f), bool)
    add('run', a.run, np.int32); add('event', a.event, np.int64)
    add('dz1', a.mu1_dz, np.float32); add('dz2', a.mu2_dz, np.float32)
    add('mu1_pt', a.mu1_pt, np.float32); add('mu2_pt', a.mu2_pt, np.float32)
    add('iso', a.mu1_pfRelIso03_chg * a.mu1_pt + a.mu2_pfRelIso03_chg * a.mu2_pt, np.float32)
    oz = ak.to_numpy(ak.fill_none(ak.pad_none(a.OtherPV_z, 3, clip=True), 999.)); add('opvz', oz, np.float32)
    o = ingredients(a.SoftActivityJet_pt, a.SoftActivityJet_eta, a.SoftActivityJet_phi, a.Jet_pt, a.Jet_eta, a.Jet_phi, a.mu1_eta, a.mu1_phi, a.mu2_eta, a.mu2_phi, a.phi)
    for q in ('sa_all_sum', 'sa_nomu_sum', 'sa_nomu_xx', 'sa_nomu_xy'): add(q, o[q], np.float32)
    add('uphi', a.phi, np.float32)
    print(f[-20:], len(a), flush=True)
np.savez(f'../../cache/dzcheck_v1/part{k}.npz', **{q: np.concatenate(v) for q, v in acc.items()})
print('rows', sum(len(x) for x in acc['m']))
