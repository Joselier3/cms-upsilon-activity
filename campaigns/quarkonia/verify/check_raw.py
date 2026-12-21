import numpy as np, glob, hashlib, json, pyarrow.parquet as pq
from vfit import *
P='/path/to/project'
R=[np.load(f,allow_pickle=True) for f in sorted(glob.glob(P+'/cache/quarkonia_verify/MuOnia*.npz'))]
C=np.load(P+'/cache/quarkonia_verify/cache_ups.npz')
print("cache rows",len(C['m']))
key=lambda r,l,e: (r.astype(np.uint64)<<np.uint64(44))^(l.astype(np.uint64)<<np.uint64(32))^e.astype(np.uint64)
ck=key(C['run'],C['luminosityBlock'],C['event'])
u,cnt=np.unique(ck,return_counts=True); print("cache dup event keys:",(cnt>1).sum(),"of",len(u))
csel=(C['pt']>8)&(abs(C['y'])<1.2)&(C['m']>8.6)&(C['m']<11.4)&(C['mu1_charge']*C['mu2_charge']<0)&C['mu1_softId']&C['mu2_softId']
print("cache my-selection rows",csel.sum())
for r in R:
    url=str(r['url']); h=hashlib.md5(url.encode()).hexdigest()[:12]
    j=json.load(open(glob.glob(f"{P}/cache/quarkonia_v1/*/{h}.parquet.json")[0]))
    s=(r['pt']>8)&(abs(r['y'])<1.2)&(r['m']>8.6)&(r['m']<11.4)
    rk=key(r['run'],r['lumi'],r['event'])[s]
    run=np.unique(r['run'])
    cm=csel&np.isin(C['run'],run)
    ckk=ck[cm]
    print(url[-41:-5],"nread raw/cache",int(r['nread']),j['n_read'],"golden",int(r['ngold']),j['n_golden'],
          "| raw pairs",s.sum(),"raw events",len(np.unique(rk)),"cache rows same runs",cm.sum(),
          "raw ev in cache",np.isin(np.unique(rk),ckk).sum(),"cache in raw",np.isin(ckk,rk).sum(), "multi-pair frac",(r['npair'][s]>1).mean())
# raw-only headline: ratios vs ndof
d={k:np.concatenate([r[k] for r in R]) for k in ['m','pt','y','ndof','npvs']}
s=(d['pt']>8)&(abs(d['y'])<1.2)
edges,x,mu=model_factory()
inc=fit(np.histogram(d['m'][s],edges)[0].astype(float),edges,mu)
print("RAW inclusive",{k:round(v,4) for k,v in inc['v'].items()},"chi2/ndf",inc['chi2'],inc['ndf'])
shape={k:inc['v'][k] for k in ["r2","f","al","n","s1","sc","b1","b2"]}
qs=np.quantile(d['ndof'][s],np.linspace(0,1,7)); print("ndof edges",qs)
out=[]
for a,b in zip(qs[:-1],qs[1:]):
    c=s&(d['ndof']>=a)&(d['ndof']<b if b<qs[-1] else True)
    f=fit(np.histogram(d['m'][c],edges)[0].astype(float),edges,mu,shape=shape)
    out.append(f); print("ndof %.0f-%.0f mean %.1f N1 %.0f r21 %.4f+-%.4f r31 %.4f+-%.4f chi2 %.0f/%d %s"%(a,b,d['ndof'][c].mean(),f['v']['N1'],f['v']['r21'],f['e']['r21'],f['v']['r31'],f['e']['r31'],f['chi2'],f['ndf'],f['valid']))
for k in ['r21','r31']:
    r=out[-1]['v'][k]/out[0]['v'][k]; e=r*np.hypot(out[-1]['e'][k]/out[-1]['v'][k],out[0]['e'][k]/out[0]['v'][k]); print("RAW last/first",k,round(r,4),"+-",round(e,4))
