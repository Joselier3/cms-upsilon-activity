"""Verifier's own 3-peak Upsilon fit (binned Poisson NLL, iminuit)."""
import numpy as np
from iminuit import Minuit
from scipy.stats import crystalball, norm
M1,M2,M3=9.4603,10.02326,10.3552
def model_factory(lo=8.6,hi=11.4,nb=280,bkg="expo2"):
    edges=np.linspace(lo,hi,nb+1); x=0.5*(edges[1:]+edges[:-1]); w=edges[1]-edges[0]
    xm=(x-0.5*(lo+hi))/(0.5*(hi-lo))
    def peak(M,sc,s1,r2,f,al,n):
        mu=M*sc; s=s1*M/M1
        return f*crystalball.pdf(x,al,n,loc=mu,scale=s)+(1-f)*norm.pdf(x,mu,s*r2)
    def mu(p):
        N1,r21,r31,sc,s1,r2,f,al,n,B,b1,b2,b3=p
        sig=N1*(peak(M1,sc,s1,r2,f,al,n)+r21*peak(M2,sc,s1,r2,f,al,n)+r31*peak(M3,sc,s1,r2,f,al,n))*w
        if bkg=="expo2": sh=np.exp(b1*xm+b2*xm**2+b3*xm**3)
        else: sh=np.clip(1+b1*xm+b2*(2*xm**2-1)+b3*(4*xm**3-3*xm),1e-9,None)
        return sig+B*sh/sh.sum()
    return edges,x,mu
NAMES=["N1","r21","r31","sc","s1","r2","f","al","n","B","b1","b2","b3"]
def fit(h,edges,mu,shape=None,free_width=True,cubic=False,start=None,nmin=None):
    def nll(*p):
        m=np.clip(mu(p),1e-9,None)
        return 2*np.sum(m-h+np.where(h>0,h*np.log(np.where(h>0,h,1)/m),0))
    tot=h.sum()
    st=dict(N1=0.3*tot,r21=0.35,r31=0.2,sc=0.999,s1=0.065,r2=1.8,f=0.6,al=1.5,n=3.,B=0.5*tot,b1=-0.3,b2=0.,b3=0.)
    if shape: st.update(shape)
    if start: st.update(start)
    m=Minuit(nll,*[st[k] for k in NAMES],name=NAMES); m.errordef=1
    m.limits["N1"]=(0,None);m.limits["B"]=(0,None);m.limits["r21"]=(0,2);m.limits["r31"]=(0,2)
    m.limits["sc"]=(0.99,1.01);m.limits["s1"]=(0.03,0.15);m.limits["r2"]=(1.05,4);m.limits["f"]=(0.05,0.98)
    m.limits["al"]=(0.3,5);m.limits["n"]=(nmin or 1.01,50)
    if not cubic: m.fixed["b3"]=True
    if shape is not None:
        for k in ["r2","f","al","n"]: m.fixed[k]=True
        if not free_width: m.fixed["s1"]=True; m.fixed["sc"]=True
    m.migrad(); 
    if not m.valid: m.migrad()
    m.hesse()
    v=m.values.to_dict(); e=m.errors.to_dict()
    cov=m.covariance
    c=cov["r21","r31"] if cov is not None else 0.
    r32=v["r31"]/v["r21"]; 
    e32=r32*np.sqrt(max((e["r21"]/v["r21"])**2+(e["r31"]/v["r31"])**2-2*c/(v["r21"]*v["r31"]),0))
    ndf=len(h)-m.nfit
    return dict(v=v,e=e,chi2=m.fval,ndf=ndf,valid=m.valid,r32=r32,e32=e32)
