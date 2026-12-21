"""Reduce Charmonium skim -> compact npz. usage: reduce_psi.py <out.npz>"""
import sys, glob, json, numpy as np, awkward as ak
acc = {}; cnt = dict(files=0, n_read=0, n_golden=0)
def add(k, v): acc.setdefault(k, []).append(np.asarray(v))
for ds in ['Charmonium_Run2016G', 'Charmonium_Run2016H']:
    for f in sorted(glob.glob(f'../../cache/quarkonia_v1/{ds}/*.parquet')):
        a = ak.from_parquet(f)
        j = json.load(open(f + '.json')); cnt['files'] += 1; cnt['n_read'] += j.get('n_read', 0); cnt['n_golden'] += j.get('n_golden', 0)
        t16 = a['HLT_Dimuon16_Jpsi'] if 'HLT_Dimuon16_Jpsi' in a.fields else ak.zeros_like(a.HLT_Dimuon20_Jpsi)
        t8 = a['HLT_Dimuon8_PsiPrime_Barrel'] if 'HLT_Dimuon8_PsiPrime_Barrel' in a.fields else ak.zeros_like(a.HLT_Dimuon20_Jpsi)
        a = a[(a.pt > 12) & (abs(a.mu1_dz) < 1) & (abs(a.mu2_dz) < 1)]
        for k in ['m', 'pt', 'y', 'PV_ndof', 'SoftActivityJetHT']: add(k, ak.to_numpy(a[k]).astype(np.float32))
        for k in ['PV_npvs', 'nJet', 'SoftActivityJetNjets2', 'SoftActivityJetNjets5']: add(k, ak.to_numpy(a[k]).astype(np.int16))
        for k in ['HLT_Dimuon13_PsiPrime', 'HLT_Dimuon20_Jpsi', 'HLT_Dimuon16_Jpsi', 'HLT_Dimuon8_PsiPrime_Barrel']:
            add(k, ak.to_numpy(a[k]) if k in a.fields else np.zeros(len(a), bool))
        add('run', ak.to_numpy(a.run).astype(np.int32)); add('event', ak.to_numpy(a.event).astype(np.int64))
        add('soft', ak.to_numpy(a.mu1_softId & a.mu2_softId))
        add('dzmax', np.maximum(abs(ak.to_numpy(a.mu1_dz)), abs(ak.to_numpy(a.mu2_dz))).astype(np.float32))
        s1 = abs(ak.to_numpy(a.mu1_dxy)) / np.maximum(ak.to_numpy(a.mu1_dxyErr), 1e-5); s2 = abs(ak.to_numpy(a.mu2_dxy)) / np.maximum(ak.to_numpy(a.mu2_dxyErr), 1e-5)
        add('dxysmax', np.maximum(s1, s2).astype(np.float32)); add('dxysmin', np.minimum(s1, s2).astype(np.float32))
        add('sipmax', np.maximum(ak.to_numpy(a.mu1_sip3d), ak.to_numpy(a.mu2_sip3d)).astype(np.float32))
        add('isoabs', ak.to_numpy(a.mu1_pfRelIso03_chg * a.mu1_pt + a.mu2_pfRelIso03_chg * a.mu2_pt).astype(np.float32))
        add('mu2_pt', ak.to_numpy(np.minimum(a.mu1_pt, a.mu2_pt)).astype(np.float32))
        add('isH', np.full(len(a), 'Run2016H' in ds))
print(cnt, sum(len(x) for x in acc['m']))
np.savez(sys.argv[1], **{k: np.concatenate(v) for k, v in acc.items()}); json.dump(cnt, open(sys.argv[1] + '.counts.json', 'w'))
