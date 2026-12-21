"""Verifier raw skim: Upsilon-trigger dimuons straight from NanoAOD. usage: skim_raw.py DATASET IDX [IDX...]"""
import sys, os, json, time
sys.path.insert(0, '/path/to/project/lib')
import cmsod, numpy as np, awkward as ak
ds = sys.argv[1]; idxs = [int(i) for i in sys.argv[2:]]
OUT = '/path/to/project/cache/multidiff_verify'
os.makedirs(OUT, exist_ok=True)
BR = ['Muon_pt','Muon_eta','Muon_phi','Muon_charge','Muon_softId','Muon_dz','Muon_jetIdx','PV_ndof','PV_npvs','SoftActivityJetHT',
      'SoftActivityJet_pt','SoftActivityJet_eta','SoftActivityJet_phi','Jet_pt','Jet_eta','Jet_phi']
MMU = 0.1056584
def sel(a):
    mu = ak.zip({k: a['Muon_'+k] for k in ['pt','eta','phi','charge','softId','dz','jetIdx']})
    mu = mu[mu.softId]
    p = ak.combinations(mu, 2, fields=['a','b'])
    p = p[p.a.charge != p.b.charge]
    def comp(m):
        return m.pt*np.cos(m.phi), m.pt*np.sin(m.phi), m.pt*np.sinh(m.eta), np.sqrt((m.pt*np.cosh(m.eta))**2+MMU**2)
    x1,y1,z1,e1 = comp(p.a); x2,y2,z2,e2 = comp(p.b)
    px,py,pz,e = x1+x2,y1+y2,z1+z2,e1+e2
    m = np.sqrt(np.maximum(e*e-px*px-py*py-pz*pz,0)); pt = np.hypot(px,py)
    y = 0.5*np.log((e+pz)/(e-pz)); phi = np.arctan2(py,px)
    ok = (m>8.5)&(m<11.5)
    p = p[ok]; m=m[ok]; pt=pt[ok]; y=y[ok]; phi=phi[ok]
    npair = ak.num(m)
    has = npair>0
    # highest-pT pair
    i = ak.argmax(pt, axis=1, keepdims=True)
    f = lambda v: ak.to_numpy(ak.flatten(v[i][has]))
    d = dict(m=f(m), pt=f(pt), y=f(y), phi=f(phi), npair=ak.to_numpy(npair[has]))
    for t,s in (('a','mu1'),('b','mu2')):
        for k in ['pt','eta','phi','dz','jetIdx']:
            d[s+'_'+k] = f(p[t][k])
    for k in ['run','event','PV_ndof','PV_npvs','SoftActivityJetHT']:
        d[k] = ak.to_numpy(a[k][has])
    out = ak.Array(d)
    for k in ['SoftActivityJet_pt','SoftActivityJet_eta','SoftActivityJet_phi','Jet_pt','Jet_eta','Jet_phi']:
        out = ak.with_field(out, a[k][has], k)
    return out
fl = cmsod.files(ds)
for i in idxs:
    p = f'{OUT}/{ds}_{i}.parquet'
    if os.path.exists(p+'.json'): continue
    t0=time.time(); parts=[]; nr=ng=0
    for arr, meta in cmsod.iterate(ds, BR, triggers=['HLT_Dimuon8_Upsilon_Barrel'], file_list=[fl[i]], step=200000):
        nr+=meta['n_read']; ng+=meta['n_golden']
        s=sel(arr)
        if len(s): parts.append(s)
        print(ds,i,nr,ng,sum(len(x) for x in parts),round(time.time()-t0),flush=True)
    ak.to_parquet(ak.concatenate(parts), p)
    json.dump(dict(file=fl[i],n_read=nr,n_golden=ng,n_kept=int(sum(len(x) for x in parts)),sec=time.time()-t0), open(p+'.json','w'))
