import numpy as np, json, sys
from vfit import *
P='/path/to/project'
C=dict(np.load(P+'/cache/quarkonia_verify/cache_ups.npz'))
base=(C['pt']>8)&(C['pt']<28)&(abs(C['y'])<1.2)&(C['mu1_charge']*C['mu2_charge']<0)&C['mu1_softId']&C['mu2_softId']&(abs(C['mu1_dz'])<0.1)&(abs(C['mu2_dz'])<0.1)&(C['m']>8.6)&(C['m']<11.4)
C={k:v[base] for k,v in C.items()}
m=C['m']; nd=C['PV_ndof']; pt=C['pt']
isoA=C['mu1_pfRelIso03_chg']*C['mu1_pt']; isoB=C['mu2_pfRelIso03_chg']*C['mu2_pt']; iso=isoA+isoB
print("N",len(m),"P(iso>0)",(iso>0).mean())
rng=np.random.default_rng(7)
res={}
def dr(tag,catA,catB,nnd=8,npt=8,bkg="expo2",lo=8.6,hi=11.4,nb=140,cubic=False,ptr=(8,28),sel=None,free_width=True):
    """double ratio catA/catB of state ratios in ndof x pT cells"""
    edges,x,mu=model_factory(lo,hi,nb,bkg)
    s0=np.ones(len(m),bool) if sel is None else sel
    s0=s0&(pt>=ptr[0])&(pt<ptr[1])&(catA|catB)
    pe=np.quantile(pt[s0],np.linspace(0,1,npt+1)); pe[-1]+=1e-3
    ne=np.quantile(nd[s0],np.linspace(0,1,nnd+1)); ne[-1]+=1e-3
    L={k:[] for k in ("r21","r31","r32")}; dnd=[]; nbad=0
    for i in range(npt):
        sp=s0&(pt>=pe[i])&(pt<pe[i+1])
        inc=fit(np.histogram(m[sp],edges)[0].astype(float),edges,mu,cubic=cubic)
        shape={k:inc['v'][k] for k in ["r2","f","al","n","s1","sc","b1","b2","b3"]}
        for j in range(nnd):
            c=sp&(nd>=ne[j])&(nd<ne[j+1])
            fa=fit(np.histogram(m[c&catA],edges)[0].astype(float),edges,mu,shape=shape,cubic=cubic,start=shape,free_width=free_width)
            fb=fit(np.histogram(m[c&catB],edges)[0].astype(float),edges,mu,shape=shape,cubic=cubic,start=shape,free_width=free_width)
            if not(fa['valid'] and fb['valid']): nbad+=1
            dnd.append(nd[c&catA].mean()-nd[c&catB].mean())
            for k in ("r21","r31"):
                L[k].append((np.log(fa['v'][k]/fb['v'][k]),np.hypot(fa['e'][k]/fa['v'][k],fb['e'][k]/fb['v'][k])))
            L["r32"].append((np.log(fa['r32']/fb['r32']),np.hypot(fa['e32']/fa['r32'],fb['e32']/fb['r32'])))
    o={}
    s="%-26s"%tag
    for k in ("r32","r31","r21"):
        a=np.array(L[k]); w=1/a[:,1]**2; mu_=np.sum(w*a[:,0])/w.sum(); e=1/np.sqrt(w.sum()); chi=np.sum(w*(a[:,0]-mu_)**2)
        o[k]=[float(np.exp(mu_)),float(np.exp(mu_)*e),float(chi),len(a)-1]
        s+=" %s %.4f+-%.4f (%.1fs, chi2 %.0f/%d)"%(k,np.exp(mu_),np.exp(mu_)*e,(np.exp(mu_)-1)/(np.exp(mu_)*e),chi,len(a)-1)
    o["dndof"]=float(np.mean(dnd)); o["nbad"]=nbad
    print(s," <dndof> %.2f bad %d"%(o["dndof"],nbad),flush=True); res[tag]=o
A=iso>0; B=iso==0
dr("nominal 8x8",A,B)
h=rng.random(len(m))<0.5
dr("closure random halves",h,~h)
h2=(C['event']%2==0); dr("closure event parity",h2,~h2)
dr("24 ndof x 8 pt",A,B,nnd=24)
dr("cheb bkg",A,B,bkg="cheb")
dr("cubic expo",A,B,cubic=True)
dr("range 8.8-11.2",A,B,lo=8.8,hi=11.2,nb=120)
dr("fixed width+scale",A,B,free_width=False)
dr("10MeV bins",A,B,nb=280)
dr("Run2016G",A,B,sel=~C['period']); dr("Run2016H",A,B,sel=C['period'])
dr("|y|<0.6",A,B,sel=abs(C['y'])<0.6); dr("0.6<|y|<1.2",A,B,sel=abs(C['y'])>=0.6)
dr("mu pt>4.5",A,B,sel=(C['mu1_pt']>4.5)&(C['mu2_pt']>4.5))
for a,b in [(8,11.5),(11.5,18),(18,28)]: dr("pt %g-%g"%(a,b),A,B,ptr=(a,b),npt=4)
for a,b in [(0,1),(1,2),(2,4),(4,8),(8,1e9)]: dr("dose iso %g-%g"%(a,b),(iso>a)&(iso<=b),B,npt=6,nnd=6)
# only leading / only trailing muon non-isolated
dr("only one muon iso>0",((isoA>0)^(isoB>0)),B); dr("both muons iso>0",(isoA>0)&(isoB>0),B,npt=6,nnd=6)
json.dump(res,open("ups_iso.json","w"),indent=1)
