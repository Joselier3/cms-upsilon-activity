import sys, glob, numpy as np, awkward as ak
C='/path/to/project/cache/quarkonia_v1/'
cols=['m','pt','y','phi','npair','mu1_pt','mu2_pt','mu1_eta','mu2_eta','mu1_phi','mu2_phi','mu1_softId','mu2_softId','mu1_dz','mu2_dz',
 'mu1_pfRelIso03_chg','mu2_pfRelIso03_chg','mu1_pfRelIso03_all','mu2_pfRelIso03_all','mu1_miniPFRelIso_chg','mu2_miniPFRelIso_chg',
 'mu1_jetIdx','mu2_jetIdx','run','luminosityBlock','event','PV_ndof','PV_npvs','HLT_Dimuon13_Upsilon','HLT_Dimuon8_Upsilon_Barrel',
 'SoftActivityJet_pt','SoftActivityJet_eta','SoftActivityJet_phi','nSV']
out={}
def dphi(a,b): return (a-b+np.pi)%(2*np.pi)-np.pi
parts=[]
for ds in ('MuOnia_Run2016G','MuOnia_Run2016H'):
    for p in sorted(glob.glob(C+ds+'/*.parquet')):
        a=ak.from_parquet(p,columns=cols)
        sel=(a.HLT_Dimuon8_Upsilon_Barrel|a.HLT_Dimuon13_Upsilon)&(a.m>8.5)&(a.m<11.5)&(a.pt>7)
        sel=ak.to_numpy(ak.fill_none(sel,False)); a=a[sel]
        d={k:ak.to_numpy(ak.fill_none(a[k],0)) for k in cols if not k.startswith('SoftActivityJet_')}
        je,jp,jpt=a.SoftActivityJet_eta,a.SoftActivityJet_phi,a.SoftActivityJet_pt
        for R,tag in ((0.4,'04'),(0.6,'06')):
            near=np.zeros(len(a),bool); rot=np.zeros(len(a),bool)
            for mu in ('mu1','mu2'):
                de=je-a[mu+'_eta']
                near|=ak.to_numpy(ak.any(de**2+dphi(jp,a[mu+'_phi'])**2<R*R,axis=1))
                for s in (+1,-1):
                    rot|=ak.to_numpy(ak.any(de**2+dphi(jp,a[mu+'_phi']+s*np.pi/2)**2<R*R,axis=1))
            d['saj_near'+tag]=near; d['saj_rot'+tag]=rot
        d['nsaj']=ak.to_numpy(ak.num(jpt)); d['isH']=np.full(len(a),ds.endswith('H'))
        d['fileid']=np.full(len(a),len(parts),dtype='i2')
        parts.append(d); print(p[-20:],len(a),flush=True)
out={k:np.concatenate([p[k] for p in parts]) for k in parts[0]}
np.savez('cache_red.npz',**out); print(len(out['m']))
