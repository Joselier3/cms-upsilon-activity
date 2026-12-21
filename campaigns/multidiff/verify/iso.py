import numpy as np, awkward as ak, glob
P = '/path/to/project/cache/quarkonia_v1/'
fs = sorted(glob.glob(P+'MuOnia_Run2016G/*.parquet'))+sorted(glob.glob(P+'MuOnia_Run2016H/*.parquet'))
C = ['m','pt','y','mu1_dz','mu2_dz','mu1_softId','mu2_softId','mu1_charge','mu2_charge','HLT_Dimuon8_Upsilon_Barrel','run','event',
     'mu1_pfRelIso03_chg','mu2_pfRelIso03_chg','mu1_pfRelIso03_all','mu2_pfRelIso03_all','mu1_miniPFRelIso_chg','mu2_miniPFRelIso_chg','npair','nSV','SoftActivityJetNjets2','SoftActivityJetNjets5','SoftActivityJetHT2','mu1_sip3d','mu2_sip3d']
out = {k: [] for k in C[10:]}
for f in fs:
    a = ak.from_parquet(f, columns=C)
    s = (a.pt>8)&(a.pt<50)&(abs(a.y)<1.2)&(abs(a.mu1_dz)<0.1)&(abs(a.mu2_dz)<0.1)&(a.m>8.7)&(a.m<11.3)&a.mu1_softId&a.mu2_softId&(a.mu1_charge!=a.mu2_charge)&a.HLT_Dimuon8_Upsilon_Barrel
    a = a[ak.fill_none(s, False)]
    for k in out: out[k].append(ak.to_numpy(a[k]))
out = {k: np.concatenate(v) for k, v in out.items()}
r = np.load('red_cache.npz'); assert (r['run'] == out['run']).all() and (r['event'] == out['event']).all()
np.savez('iso_cache.npz', **out); print('ok', len(out['run']))
