"""Verifier: independent raw-file Upsilon skim (own code). usage: raw_ups.py <dataset> <idx> [<idx>...]"""
import sys, os, hashlib, numpy as np, awkward as ak
P='/path/to/project'
sys.path.insert(0,P+'/lib'); import cmsod
ds=sys.argv[1]; idxs=[int(i) for i in sys.argv[2:]]
fl=cmsod.files(ds)
MU=0.1056584
BR=["Muon_pt","Muon_eta","Muon_phi","Muon_charge","Muon_softId","Muon_dxy","Muon_dxyErr","Muon_dz",
    "Muon_pfRelIso03_chg","PV_ndof","PV_npvs","PV_npvsGood","nJet"]
for i in idxs:
    f=fl[i]; url=f['url'] if isinstance(f,dict) else f
    out=f"{P}/cache/quarkonia_verify/{ds}_{i}.npz"
    if os.path.exists(out): continue
    acc={}; nread=ngold=ntrig=0
    for a,meta in cmsod.iterate(ds,BR,triggers=["HLT_Dimuon8_Upsilon_Barrel"],file_list=[url]):
        nread+=meta['n_read']; ngold+=meta['n_golden']; ntrig+=len(a)
        mu=ak.zip({k:a["Muon_"+k] for k in ["pt","eta","phi","charge","softId","dxy","dxyErr","dz","pfRelIso03_chg"]})
        mu=mu[mu.softId]
        pr=ak.combinations(mu,2,fields=["a","b"])
        pr=pr[pr.a.charge*pr.b.charge<0]
        def p4(m):
            px=m.pt*np.cos(m.phi); py=m.pt*np.sin(m.phi); pz=m.pt*np.sinh(m.eta)
            return px,py,pz,np.sqrt(px*px+py*py+pz*pz+MU*MU)
        x1,y1,z1,e1=p4(pr.a); x2,y2,z2,e2=p4(pr.b)
        E=e1+e2; px=x1+x2; py=y1+y2; pz=z1+z2
        m=np.sqrt(np.maximum(E*E-px*px-py*py-pz*pz,0)); pt=np.hypot(px,py); y=0.5*np.log((E+pz)/(E-pz))
        sel=(m>8.4)&(m<11.6)&(abs(y)<1.25)&(pt>7.5)
        npair=ak.sum(sel,axis=1)
        ev=ak.broadcast_arrays(ak.zip({"ndof":a.PV_ndof,"npvs":a.PV_npvs,"npvsGood":a.PV_npvsGood,"nJet":a.nJet,
             "run":a.run,"lumi":a.luminosityBlock,"event":a.event,"npair":npair}),m)[0]
        d={"m":m,"pt":pt,"y":y,"pt1":pr.a.pt,"pt2":pr.b.pt,"eta1":pr.a.eta,"eta2":pr.b.eta,"phi1":pr.a.phi,"phi2":pr.b.phi,
           "iso1":pr.a.pfRelIso03_chg*pr.a.pt,"iso2":pr.b.pfRelIso03_chg*pr.b.pt,
           "dz1":pr.a.dz,"dz2":pr.b.dz,"sxy1":pr.a.dxy/pr.a.dxyErr,"sxy2":pr.b.dxy/pr.b.dxyErr}
        for k in ev.fields: d[k]=ev[k]
        for k,v in d.items(): acc.setdefault(k,[]).append(ak.to_numpy(ak.flatten(v[sel])))
    res={k:np.concatenate(v) for k,v in acc.items()}
    np.savez(out,nread=nread,ngold=ngold,ntrig=ntrig,url=url,**res)
    print(ds,i,url.split('/')[-1],nread,ngold,ntrig,len(res['m']),flush=True)
