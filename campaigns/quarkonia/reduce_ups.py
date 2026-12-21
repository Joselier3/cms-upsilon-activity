"""Reduce MuOnia skim -> compact npz (Upsilon triggers only). usage: reduce_ups.py <tag> <out.npz>"""
import sys, glob, numpy as np, awkward as ak
tag, out = sys.argv[1], sys.argv[2]
F32 = ['m', 'pt', 'y', 'PV_ndof', 'SoftActivityJetHT', 'PV_score']
I16 = ['PV_npvs', 'nJet', 'SoftActivityJetNjets2', 'SoftActivityJetNjets5', 'nSV']
BL = ['HLT_Dimuon13_Upsilon', 'HLT_Dimuon8_Upsilon_Barrel']
ID = ['run', 'luminosityBlock', 'event']
MUC = ['mu1_softId', 'mu2_softId', 'mu1_dz', 'mu2_dz', 'mu1_pt', 'mu2_pt', 'mu1_eta', 'mu2_eta', 'mu1_phi', 'mu2_phi', 'phi',
       'mu1_pfRelIso03_chg', 'mu2_pfRelIso03_chg', 'mu1_sip3d', 'mu2_sip3d']
JG = ['Jet_pt', 'Jet_eta', 'Jet_phi', 'SoftActivityJet_pt', 'SoftActivityJet_eta', 'SoftActivityJet_phi']
def dphi(a, b): return (a - b + np.pi) % (2 * np.pi) - np.pi
acc = {}
def add(k, v): acc.setdefault(k, []).append(np.asarray(v))
for ds in ['MuOnia_Run2016G', 'MuOnia_Run2016H']:
    for f in sorted(glob.glob(f'../../cache/{tag}/{ds}/*.parquet')):
        a = ak.from_parquet(f, columns=F32 + I16 + BL + ID + MUC + JG)
        a = a[(a.HLT_Dimuon13_Upsilon | a.HLT_Dimuon8_Upsilon_Barrel) & (a.m > 8.7) & (a.m < 11.3) & (abs(a.mu1_dz) < 1) & (abs(a.mu2_dz) < 1)]
        for k in F32: add(k, ak.to_numpy(a[k]).astype(np.float32))
        for k in I16: add(k, ak.to_numpy(a[k]).astype(np.int16))
        for k in BL: add(k, ak.to_numpy(a[k]))
        add('run', ak.to_numpy(a.run).astype(np.int32)); add('luminosityBlock', ak.to_numpy(a.luminosityBlock).astype(np.int32)); add('event', ak.to_numpy(a.event).astype(np.int64))
        add('soft', ak.to_numpy(a.mu1_softId & a.mu2_softId))
        add('dzmax', np.maximum(abs(ak.to_numpy(a.mu1_dz)), abs(ak.to_numpy(a.mu2_dz))).astype(np.float32))
        add('sipmax', np.maximum(ak.to_numpy(a.mu1_sip3d), ak.to_numpy(a.mu2_sip3d)).astype(np.float32))
        add('isoabs', ak.to_numpy(a.mu1_pfRelIso03_chg * a.mu1_pt + a.mu2_pfRelIso03_chg * a.mu2_pt).astype(np.float32))
        add('mu2_pt', ak.to_numpy(np.minimum(a.mu1_pt, a.mu2_pt)).astype(np.float32))
        add('isH', np.full(len(a), 'Run2016H' in ds))
        for pre, thr in (('Jet', (20., 30.)), ('SoftActivityJet', (2., 5.))):
            jp, je, jf = a[pre + '_pt'], a[pre + '_eta'], a[pre + '_phi']
            clean = jp > 0
            for mu in ('mu1', 'mu2'):
                clean = clean & (((je - a[mu + '_eta'])**2 + dphi(jf, a[mu + '_phi'])**2) > 0.16)
            ad = abs(dphi(jf, a.phi))
            for t in thr:
                g = clean & (jp > t) & (abs(je) < 2.4)
                add(f'{pre}{int(t)}_tow', ak.to_numpy(ak.sum(g & (ad < np.pi / 3), axis=1)).astype(np.int8))
                add(f'{pre}{int(t)}_tra', ak.to_numpy(ak.sum(g & (ad >= np.pi / 3) & (ad < 2 * np.pi / 3), axis=1)).astype(np.int8))
                add(f'{pre}{int(t)}_awy', ak.to_numpy(ak.sum(g & (ad >= 2 * np.pi / 3), axis=1)).astype(np.int8))
        print(f[-20:], len(a), flush=True)
np.savez(out, **{k: np.concatenate(v) for k, v in acc.items()})
