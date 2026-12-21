import numpy as np, json
from vfit import *
P='/path/to/project'
C=dict(np.load(P+'/cache/quarkonia_verify/cache_ups.npz'))
base=(C['pt']>8)&(abs(C['y'])<1.2)&(C['mu1_charge']*C['mu2_charge']<0)&C['mu1_softId']&C['mu2_softId']&(abs(C['mu1_dz'])<0.1)&(abs(C['mu2_dz'])<0.1)
m=C['m']; nd=C['PV_ndof']; pt=C['pt']
iso=C['mu1_pfRelIso03_chg']*C['mu1_pt']+C['mu2_pfRelIso03_chg']*C['mu2_pt']
edges,x,mu=model_factory()
# (a) free signal shape separately in iso>0 and iso=0, pt 10-16 (one pT slice, ndof-inclusive): compare tails
print("free-shape fits by isolation category (pt slices, ndof inclusive; NOT at fixed ndof)")
for a,b in [(8,11.5),(11.5,18),(18,28)]:
    for nm,c in (("iso=0",iso==0),("iso>0",iso>0)):
        f=fit(np.histogram(m[base&(pt>=a)&(pt<b)&c],edges)[0].astype(float),edges,mu,nmin=1.2)
        v=f['v']; print(" pt %g-%g %s: r21 %.4f r31 %.4f r32 %.4f+-%.4f | s1 %.1f MeV r2 %.2f f %.2f alpha %.2f n %.2f sc %.5f chi2 %.0f/%d %s"%(a,b,nm,v['r21'],v['r31'],f['r32'],f['e32'],1e3*v['s1'],v['r2'],v['f'],v['al'],v['n'],v['sc'],f['chi2'],f['ndf'],f['valid']),flush=True)
# (b) pT bins with 8 ndof bins for comparison with the explorer's quoted pT-bin numbers
ed8=np.quantile(nd[base&(m>8.6)&(m<11.4)],np.linspace(0,1,9)); ed8[0]=-1; ed8[-1]=1e9
out={}
for a,b in [(8,10),(13,18),(26,1e9)]:
    sel=base&(pt>=a)&(pt<b)
    inc=fit(np.histogram(m[sel],edges)[0].astype(float),edges,mu,nmin=2.)
    shape={k:inc['v'][k] for k in ["r2","f","al","n","s1","sc","b1","b2","b3"]}
    r=[]
    for lo,hi in ((ed8[0],ed8[1]),(ed8[-2],ed8[-1])):
        c=sel&(nd>=lo)&(nd<hi); f=fit(np.histogram(m[c],edges)[0].astype(float),edges,mu,shape=shape,start=shape,nmin=2.)
        r.append((nd[c].mean(),f['v']['r21'],f['e']['r21'],f['v']['r31'],f['e']['r31']))
    l21=r[1][1]/r[0][1]; l31=r[1][3]/r[0][3]
    print("pt %g-%g 8 ndof bins (means %.0f,%.0f): 2S/1S L/F %.3f+-%.3f  3S/1S L/F %.3f+-%.3f"%(a,b,r[0][0],r[1][0],l21,l21*np.hypot(r[0][2]/r[0][1],r[1][2]/r[1][1]),l31,l31*np.hypot(r[0][4]/r[0][3],r[1][4]/r[1][3])),flush=True)
