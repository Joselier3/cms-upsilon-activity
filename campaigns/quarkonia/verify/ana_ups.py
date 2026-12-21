import numpy as np, json, sys
from vfit import *
P='/path/to/project'
C=dict(np.load(P+'/cache/quarkonia_verify/cache_ups.npz'))
base=(C['pt']>8)&(abs(C['y'])<1.2)&(C['mu1_charge']*C['mu2_charge']<0)&C['mu1_softId']&C['mu2_softId']
m=C['m']; nd=C['PV_ndof']; pt=C['pt']
print("selected dimuons 8.6-11.4:",(base&(m>8.6)&(m<11.4)).sum(), "corr(ndof,npvs)",np.corrcoef(nd[base],C['PV_npvs'][base])[0,1])
res={}
def trend(sel,tag,ed,bkg="expo2",lo=8.6,hi=11.4,nb=280,cubic=False,free_shape=False,verbose=False):
    edges,x,mu=model_factory(lo,hi,nb,bkg)
    inc=fit(np.histogram(m[sel],edges)[0].astype(float),edges,mu,cubic=cubic)
    shape={k:inc['v'][k] for k in ["r2","f","al","n","s1","sc","b1","b2","b3"]}
    rows=[]
    for a,b in zip(ed[:-1],ed[1:]):
        c=sel&(nd>=a)&(nd<b)
        f=fit(np.histogram(m[c],edges)[0].astype(float),edges,mu,shape=None if free_shape else shape,cubic=cubic,start=shape)
        rows.append([nd[c].mean(),f['v']['N1'],f['v']['r21'],f['e']['r21'],f['v']['r31'],f['e']['r31'],f['chi2'],f['ndf'],f['valid']])
        if verbose: print("  ndof %5.1f N1 %8.0f r21 %.4f+-%.4f r31 %.4f+-%.4f chi2 %.0f/%d %s"%tuple(rows[-1]))
    r=np.array(rows,float)
    o={"inc":{k:float(v) for k,v in inc['v'].items()},"inc_chi2":[inc['chi2'],inc['ndf']],"rows":r.tolist()}
    for k,i in (("r21",2),("r31",4)):
        lf=r[-1,i]/r[0,i]; e=lf*np.hypot(r[-1,i+1]/r[-1,i],r[0,i+1]/r[0,i]); o[k+"_lastfirst"]=[lf,e]
        w=1/r[:,i+1]**2; xb=r[:,0]; 
        A=np.vstack([np.ones_like(xb),xb]).T; cov=np.linalg.inv(A.T@(A*w[:,None])); be=cov@(A.T@(w*r[:,i])); o[k+"_slope_z"]=be[1]/np.sqrt(cov[1,1])
        mono=bool(np.all(np.diff(r[:,i])<0)); o[k+"_monotonic"]=mono
    print("%-28s N1tot %.3gM  2S/1S %.4f->%.4f L/F %.3f+-%.3f z %.0f mono %s | 3S/1S %.4f->%.4f L/F %.3f+-%.3f z %.0f mono %s | inc chi2 %.0f/%d ndof %.0f->%.0f"%(tag,r[:,1].sum()/1e6,r[0,2],r[-1,2],*o["r21_lastfirst"],o["r21_slope_z"],o["r21_monotonic"],r[0,4],r[-1,4],*o["r31_lastfirst"],o["r31_slope_z"],o["r31_monotonic"],inc['chi2'],inc['ndf'],r[0,0],r[-1,0]),flush=True)
    res[tag]=o
ed16=np.quantile(nd[base&(m>8.6)&(m<11.4)],np.linspace(0,1,17)); ed16[0]=-1; ed16[-1]=1e9
# fixed edges chosen to give first/last bin means near the explorer's ~20 and ~166
edX=np.array([-1,28,36,44,52,60,68,76,84,92,100,110,120,132,146,1e9])
trend(base,"nominal_16q",ed16,verbose=True)
trend(base,"fixed_edges",edX,verbose=True)
trend(base,"cheb_bkg",edX,bkg="cheb")
trend(base,"cubic_expo",edX,cubic=True)
trend(base,"range_8.8-11.2",edX,lo=8.8,hi=11.2,nb=240)
trend(base,"free_shape",edX,free_shape=True)
trend(base&(abs(C['mu1_dz'])<0.1)&(abs(C['mu2_dz'])<0.1),"dz<0.1",edX)
trend(base&(C['mu1_pt']>4.5)&(C['mu2_pt']>4.5)&(abs(C['mu1_eta'])<1.4)&(abs(C['mu2_eta'])<1.4),"mu pt>4.5,|eta|<1.4",edX)
trend(base&(abs(C['y'])<0.6),"|y|<0.6",edX)
trend(base&C['period'],"Run2016H",edX); trend(base&~C['period'],"Run2016G",edX)
med=np.median(C['PV_npvs'][base])
trend(base&(C['PV_npvs']<=med),"low pileup",edX); trend(base&(C['PV_npvs']>med),"high pileup",edX)
trend(base&(C['npair']==1),"npair==1",edX)
for a,b in [(8,10),(10,13),(13,18),(18,26),(26,1e9)]:
    trend(base&(pt>=a)&(pt<b),"pt %g-%g"%(a,b),edX)
json.dump(res,open("ups_trend.json","w"),indent=1)
