import glob, numpy as np, awkward as ak
C='/path/to/project/cache/quarkonia_v1/'
cols=['m','pt','mu1_eta','mu2_eta','mu1_phi','mu2_phi','HLT_Dimuon13_Upsilon','HLT_Dimuon8_Upsilon_Barrel','SoftActivityJet_pt','SoftActivityJet_eta','SoftActivityJet_phi']
def dphi(a,b): return (a-b+np.pi)%(2*np.pi)-np.pi
parts=[]
for ds in ('MuOnia_Run2016G','MuOnia_Run2016H'):
    for p in sorted(glob.glob(C+ds+'/*.parquet')):
        a=ak.from_parquet(p,columns=cols)
        sel=(a.HLT_Dimuon8_Upsilon_Barrel|a.HLT_Dimuon13_Upsilon)&(a.m>8.5)&(a.m<11.5)&(a.pt>7)
        a=a[ak.to_numpy(ak.fill_none(sel,False))]
        je,jp,jpt=a.SoftActivityJet_eta,a.SoftActivityJet_phi,a.SoftActivityJet_pt
        dr1=np.sqrt((je-a.mu1_eta)**2+dphi(jp,a.mu1_phi)**2); dr2=np.sqrt((je-a.mu2_eta)**2+dphi(jp,a.mu2_phi)**2)
        clean=(dr1>0.5)&(dr2>0.5)&(jpt>0)
        d={}
        d['m']=ak.to_numpy(ak.fill_none(a.m,0))
        d['ring']=ak.to_numpy(ak.any(clean&((dr1<0.8)|(dr2<0.8)),axis=1))
        d['nclean']=ak.to_numpy(ak.sum(clean,axis=1)); d['ptmin']=ak.to_numpy(ak.fill_none(ak.min(jpt[jpt>0],axis=1),0))
        for R,tag in ((0.4,'04'),(0.6,'06')):
            rot=np.zeros(len(a),bool)
            for mu in ('mu1','mu2'):
                de=je-a[mu+'_eta']
                for s in (+1,-1):
                    rot|=ak.to_numpy(ak.any(clean&(de**2+dphi(jp,a[mu+'_phi']+s*np.pi/2)**2<R*R),axis=1))
            d['rot'+tag]=rot
        parts.append(d); print(p[-20:],len(a),flush=True)
out={k:np.concatenate([p[k] for p in parts]) for k in parts[0]}
np.savez('cache_saj.npz',**out)
