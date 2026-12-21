"""Reduce skim parquet -> flat npz with derived activity scalars. usage: reduce.py <tag> <outname> <dataset...>"""
import sys, glob, os, numpy as np, awkward as ak
tag, out, dss = sys.argv[1], sys.argv[2], sys.argv[3:]
SC = ['m','pt','y','phi','npair','mu1_pt','mu2_pt','mu1_eta','mu2_eta','mu1_phi','mu2_phi','mu1_softId','mu2_softId',
      'mu1_dz','mu2_dz','mu1_dxy','mu2_dxy','mu1_dxyErr','mu2_dxyErr','mu1_sip3d','mu2_sip3d','mu1_pfRelIso03_chg','mu2_pfRelIso03_chg',
      'run','luminosityBlock','event','PV_ndof','PV_score','PV_chi2','PV_npvs','PV_npvsGood','PV_z','nJet','nSV',
      'SoftActivityJetNjets2','SoftActivityJetNjets5','SoftActivityJetNjets10','SoftActivityJetHT','SoftActivityJetHT2','SoftActivityJetHT5',
      'fixedGridRhoFastjetAll','HLT_Dimuon13_PsiPrime','HLT_Dimuon13_Upsilon','HLT_Dimuon20_Jpsi','HLT_Dimuon16_Jpsi',
      'HLT_Dimuon8_PsiPrime_Barrel','HLT_Dimuon8_Upsilon_Barrel']
JG = ['Jet_pt','Jet_eta','Jet_phi','SoftActivityJet_pt','SoftActivityJet_eta','SoftActivityJet_phi']
def dphi(a, b):
    return (a - b + np.pi) % (2*np.pi) - np.pi
acc = {}
def add(k, v):
    acc.setdefault(k, []).append(np.asarray(v))
for ds in dss:
    for f in sorted(glob.glob(f'../../cache/{tag}/{ds}/*.parquet')):
        a = ak.from_parquet(f, columns=SC + JG)
        for k in SC:
            v = ak.to_numpy(a[k])
            if v.dtype == np.float64: v = v.astype(np.float32) if k != 'm' else v
            add(k, v)
        add('isH', np.full(len(a), 'Run2016H' in ds))
        # jets cleaned from the two muons
        for pre, thr in (('Jet', (20., 30.)), ('SoftActivityJet', (2., 5.))):
            jp, je, jf = a[pre+'_pt'], a[pre+'_eta'], a[pre+'_phi']
            clean = jp > 0
            for mu in ('mu1', 'mu2'):
                dr2 = (je - a[mu+'_eta'])**2 + dphi(jf, a[mu+'_phi'])**2
                clean = clean & (dr2 > 0.16)
            ad = abs(dphi(jf, a.phi))
            for t in thr:
                g = clean & (jp > t) & (abs(je) < 2.4)
                add(f'{pre}{int(t)}_tow', ak.to_numpy(ak.sum(g & (ad < np.pi/3), axis=1)).astype(np.int8))
                add(f'{pre}{int(t)}_tra', ak.to_numpy(ak.sum(g & (ad >= np.pi/3) & (ad < 2*np.pi/3), axis=1)).astype(np.int8))
                add(f'{pre}{int(t)}_awy', ak.to_numpy(ak.sum(g & (ad >= 2*np.pi/3), axis=1)).astype(np.int8))
        print(f, len(a), flush=True)
np.savez(out, **{k: np.concatenate(v) for k, v in acc.items()})
