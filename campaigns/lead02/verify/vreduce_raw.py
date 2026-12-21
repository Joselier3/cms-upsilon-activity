import glob, json, numpy as np, awkward as ak
C='/path/to/project/cache/lead02_verify/'
def dphi(a,b): return (a-b+np.pi)%(2*np.pi)-np.pi
parts=[]; meta=[]
for ds in ('MuOnia_Run2016G','MuOnia_Run2016H'):
    for p in sorted(glob.glob(C+ds+'/*.parquet')):
        if not __import__('os').path.exists(p+'.json'): continue
        j=json.load(open(p+'.json')); meta.append(j)
        a=ak.from_parquet(p)
        d={k:ak.to_numpy(a[k]) for k in a.fields if not (k.startswith('le_') or k.startswith('fsr_'))}
        # low-pT electrons near muons / in rotated cones
        for nm,cut in (('le',a.le_pt>1.0),('leconv',(a.le_pt>1.0)&(~a.le_convVeto)),('lepv',(a.le_pt>1.0)&(abs(a.le_dz)<0.2))):
            for mu in ('mu1','mu2'):
                de=a.le_eta-a[mu+'_eta']
                d[nm+'_'+mu]=ak.to_numpy(ak.sum(cut&(de**2+dphi(a.le_phi,a[mu+'_phi'])**2<0.09),axis=1))
                d[nm+'_rot_'+mu]=ak.to_numpy(ak.sum(cut&(de**2+dphi(a.le_phi,a[mu+'_phi']+np.pi/2)**2<0.09),axis=1)+ak.sum(cut&(de**2+dphi(a.le_phi,a[mu+'_phi']-np.pi/2)**2<0.09),axis=1))
        d['nle']=ak.to_numpy(ak.num(a.le_pt)); d['nfsr']=ak.to_numpy(ak.num(a.fsr_pt))
        d['isH']=np.full(len(a),ds.endswith('H')); d['fileid']=np.full(len(a),len(parts),dtype='i2')
        parts.append(d); print(ds,p[-20:],len(a),j['n_read'],j['n_golden'],flush=True)
out={k:np.concatenate([p[k] for p in parts]) for k in parts[0]}
np.savez('raw_red.npz',**out); json.dump(meta,open('raw_meta.json','w'))
print(len(parts),'files',len(out['m']),'rows; events read',sum(x['n_read'] for x in meta))
