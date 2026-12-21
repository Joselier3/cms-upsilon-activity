import numpy as np, json, sys, glob
import vfit
from vfit import *
P='/path/to/project'
mode=sys.argv[1]
C=dict(np.load(P+'/cache/quarkonia_verify/cache_ups.npz'))
base=(C['pt']>8)&(abs(C['y'])<1.2)&(C['mu1_charge']*C['mu2_charge']<0)&C['mu1_softId']&C['mu2_softId']&(abs(C['mu1_dz'])<0.1)&(abs(C['mu2_dz'])<0.1)
m=C['m']; nd=C['PV_ndof']; pt=C['pt']
res={}
def trend(sel,tag,ed,bkg="expo2",lo=8.6,hi=11.4,nb=280,cubic=False,free_shape=False,nmin=None,mm=m,ndd=nd):
    edges,x,mu=model_factory(lo,hi,nb,bkg)
    st={"n":3.} if nmin else None
    inc=fit(np.histogram(mm[sel],edges)[0].astype(float),edges,mu,cubic=cubic,start=st,nmin=nmin)
    shape={k:inc['v'][k] for k in ["r2","f","al","n","s1","sc","b1","b2","b3"]}
    rows=[]
    for a,b in zip(ed[:-1],ed[1:]):
        c=sel&(ndd>=a)&(ndd<b)
        f=fit(np.histogram(mm[c],edges)[0].astype(float),edges,mu,shape=None if free_shape else shape,cubic=cubic,start=shape,nmin=nmin)
        rows.append([ndd[c].mean(),f['v']['N1'],f['v']['r21'],f['e']['r21'],f['v']['r31'],f['e']['r31'],f['chi2'],f['ndf'],f['valid']])
    r=np.array(rows,float)
    o={"inc":{k:float(v) for k,v in inc['v'].items()},"inc_chi2":[inc['chi2'],inc['ndf']],"rows":r.tolist()}
    for k,i in (("r21",2),("r31",4)):
        lf=r[-1,i]/r[0,i]; e=lf*np.hypot(r[-1,i+1]/r[-1,i],r[0,i+1]/r[0,i]); o[k+"_lastfirst"]=[lf,e]
        w=1/r[:,i+1]**2; xb=r[:,0]
        A=np.vstack([np.ones_like(xb),xb]).T; cov=np.linalg.inv(A.T@(A*w[:,None])); be=cov@(A.T@(w*r[:,i])); o[k+"_slope_z"]=be[1]/np.sqrt(cov[1,1])
        o[k+"_monotonic"]=bool(np.all(np.diff(r[:,i])<0))
    print("%-22s N1 %.3gM 2S/1S %.4f+-%.4f->%.4f+-%.4f L/F %.3f+-%.3f z %.0f mono %s | 3S/1S %.4f+-%.4f->%.4f+-%.4f L/F %.3f+-%.3f z %.0f mono %s | inc chi2 %.0f/%d ndof %.0f->%.0f valid %d/%d"%(tag,r[:,1].sum()/1e6,r[0,2],r[0,3],r[-1,2],r[-1,3],*o["r21_lastfirst"],o["r21_slope_z"],o["r21_monotonic"],r[0,4],r[0,5],r[-1,4],r[-1,5],*o["r31_lastfirst"],o["r31_slope_z"],o["r31_monotonic"],inc['chi2'],inc['ndf'],r[0,0],r[-1,0],r[:,8].sum(),len(r)),flush=True)
    res[tag]=o
if mode=="trend":
    print("dimuons selected (dz) 8.6-11.4:",(base&(m>8.6)&(m<11.4)).sum(),"corr ndof,npvs",np.corrcoef(nd[base],C['PV_npvs'][base])[0,1])
    ed16=np.quantile(nd[base&(m>8.6)&(m<11.4)],np.linspace(0,1,17)); ed16[0]=-1; ed16[-1]=1e9
    trend(base,"nominal_16q",ed16)
    for r in res["nominal_16q"]["rows"]: print("   ndof %5.1f N1 %8.0f r21 %.4f+-%.4f r31 %.4f+-%.4f chi2 %.0f/%d %s"%tuple(r))
    trend(base,"CB n>=2",ed16,nmin=2.)
    trend(base,"cheb_bkg",ed16,bkg="cheb"); trend(base,"cubic_expo",ed16,cubic=True)
    trend(base,"range_8.8-11.2",ed16,lo=8.8,hi=11.2,nb=240); trend(base,"free_shape",ed16,free_shape=True)
    trend(base&(C['mu1_pt']>4.5)&(C['mu2_pt']>4.5)&(abs(C['mu1_eta'])<1.4)&(abs(C['mu2_eta'])<1.4),"mu pt>4.5,|eta|<1.4",ed16)
    trend(base&(abs(C['y'])<0.6),"|y|<0.6",ed16)
    trend(base&C['period'],"Run2016H",ed16); trend(base&~C['period'],"Run2016G",ed16)
    med=np.median(C['PV_npvs'][base])
    trend(base&(C['PV_npvs']<=med),"low pileup",ed16); trend(base&(C['PV_npvs']>med),"high pileup",ed16)
    trend(base&(C['npair']==1),"npair==1",ed16)
    for a,b in [(8,10),(10,13),(13,18),(18,26),(26,1e9)]: trend(base&(pt>=a)&(pt<b),"pt %g-%g"%(a,b),ed16)
    # raw files, own skim, with dz
    R=[np.load(f,allow_pickle=True) for f in sorted(glob.glob(P+'/cache/quarkonia_verify/MuOnia*.npz'))]
    d={k:np.concatenate([r[k] for r in R]) for k in ['m','pt','y','ndof','dz1','dz2']}
    s=(d['pt']>8)&(abs(d['y'])<1.2)&(abs(d['dz1'])<0.1)&(abs(d['dz2'])<0.1)
    print("raw files",len(R),"pairs",(s&(d['m']>8.6)&(d['m']<11.4)).sum())
    trend(s,"RAW6files_16q",ed16,mm=d['m'],ndd=d['ndof'])
    edr=ed16[[0,2,4,6,8,10,12,14,16]]; trend(s,"RAW6files_8bins",edr,mm=d['m'],ndd=d['ndof'])
    trend(base,"cache_8bins",edr)
    json.dump(res,open("ups_trend_dz.json","w"),indent=1)
