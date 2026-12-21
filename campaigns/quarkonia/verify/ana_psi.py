import numpy as np, json
from iminuit import Minuit
from scipy.stats import crystalball, norm
P='/path/to/project'
C=dict(np.load(P+'/cache/quarkonia_verify/cache_psi.npz'))
MJ,MP=3.0969,3.6861
def fit1(vals,M,lo,hi,nb,shape=None,bkg="expo"):
    edges=np.linspace(lo,hi,nb+1); x=0.5*(edges[1:]+edges[:-1]); w=edges[1]-edges[0]; xm=(x-0.5*(lo+hi))/(0.5*(hi-lo))
    h=np.histogram(vals,edges)[0].astype(float)
    def mu(p):
        N,sc,s1,r2,f,al,n,B,b1,b2=p
        s=s1*M/MJ
        sig=N*w*(f*crystalball.pdf(x,al,n,loc=M*sc,scale=s)+(1-f)*norm.pdf(x,M*sc,s*r2))
        sh=np.exp(b1*xm+b2*xm**2) if bkg=="expo" else np.clip(1+b1*xm+b2*(2*xm*xm-1),1e-9,None)
        return sig+B*sh/sh.sum()
    def nll(*p):
        mm=np.clip(mu(p),1e-9,None); return 2*np.sum(mm-h+np.where(h>0,h*np.log(np.where(h>0,h,1)/mm),0))
    names=["N","sc","s1","r2","f","al","n","B","b1","b2"]
    st=dict(N=0.8*h.sum(),sc=0.999,s1=0.022,r2=2.,f=0.6,al=1.5,n=3.,B=0.2*h.sum(),b1=-0.1,b2=0.)
    if shape: st.update(shape)
    mn=Minuit(nll,*[st[k] for k in names],name=names)
    mn.limits["N"]=(0,None);mn.limits["B"]=(0,None);mn.limits["sc"]=(0.99,1.01);mn.limits["s1"]=(0.01,0.06);mn.limits["r2"]=(1.05,4)
    mn.limits["f"]=(0.05,0.98);mn.limits["al"]=(0.3,5);mn.limits["n"]=(2,50)
    if shape:
        for k in ["r2","f","al","n"]: mn.fixed[k]=True
    mn.migrad(); mn.hesse()
    return dict(v=mn.values.to_dict(),e=mn.errors.to_dict(),chi2=mn.fval,ndf=nb-mn.nfit,valid=mn.valid)
base=(C['pt']>21)&(abs(C['y'])<1.2)&(C['mu1_charge']*C['mu2_charge']<0)&C['mu1_softId']&C['mu2_softId']
dzc=(abs(C['mu1_dz'])<0.1)&(abs(C['mu2_dz'])<0.1)
s1=abs(C['mu1_dxy']/C['mu1_dxyErr']); s2=abs(C['mu2_dxy']/C['mu2_dxyErr'])
m=C['m']; nd=C['PV_ndof']; J=C['HLT_Dimuon20_Jpsi']; S=C['HLT_Dimuon13_PsiPrime']
res={}
def run(tag,sel,nb=8,bkg="expo",Jr=(2.92,3.28),Sr=(3.4,4.0),ed=None,pr=True):
    sj=sel&J; ss=sel&S
    if ed is None:
        ed=np.quantile(nd[sj&(m>3.0)&(m<3.2)],np.linspace(0,1,nb+1)); ed[0]=-1; ed[-1]=1e9
    ij=fit1(m[sj],MJ,*Jr,90,bkg=bkg); shp={k:ij['v'][k] for k in ["r2","f","al","n","s1","sc"]}
    ip=fit1(m[ss],MP,*Sr,120,shape={**shp},bkg=bkg)
    rows=[]
    for a,b in zip(ed[:-1],ed[1:]):
        c=(nd>=a)&(nd<b)
        fj=fit1(m[sj&c],MJ,*Jr,90,shape=shp,bkg=bkg); fp=fit1(m[ss&c],MP,*Sr,120,shape={**shp,"s1":ip['v']['s1'],"sc":ip['v']['sc']},bkg=bkg)
        r=fp['v']['N']/fj['v']['N']; e=r*np.hypot(fp['e']['N']/fp['v']['N'],fj['e']['N']/fj['v']['N'])
        rows.append([nd[sj&c].mean(),fj['v']['N'],fp['v']['N'],r,e,fj['chi2']/fj['ndf'],fp['chi2']/fp['ndf'],fj['valid']and fp['valid']])
    r=np.array(rows,float); x=r[:,0]; y=r[:,3]; e=r[:,4]; w=1/e**2
    A=np.vstack([np.ones_like(x),(x-80)/100]).T; cov=np.linalg.inv(A.T@(A*w[:,None])); be=cov@(A.T@(w*y)); chi=np.sum(w*(y-A@be)**2)
    sl=be[1]/be[0]; esl=np.sqrt(cov[1,1])/be[0]
    lf=y[-1]/y[0]; elf=lf*np.hypot(e[-1]/y[-1],e[0]/y[0])
    o=dict(NJ=float(r[:,1].sum()),NP=float(r[:,2].sum()),slope=float(sl),eslope=float(esl),chi2=float(chi),ndf=len(x)-2,lastfirst=[float(lf),float(elf)],rows=r.tolist(),incJ=[ij['chi2'],ij['ndf'],ij['v']['sc']*MJ,ij['v']['s1']],incP=[ip['chi2'],ip['ndf']])
    if pr: print("%-34s NJ %.3gM Npsi2S %.0fk slope %+.1f+-%.1f %%/100ndof (chi2 %.1f/%d) L/F %.3f+-%.3f ndof %.0f->%.0f  Jpsi m %.4f s %.1f MeV chi2/ndf J %.1f psi %.1f valid %d/%d"%(tag,o['NJ']/1e6,o['NP']/1e3,100*sl,100*esl,chi,len(x)-2,lf,elf,x[0],x[-1],ij['v']['sc']*MJ,1e3*ij['v']['s1'],ij['chi2']/ij['ndf'],ip['chi2']/ip['ndf'],r[:,7].sum(),len(r)),flush=True)
    res[tag]=o; return o
def pair(tag,sel,pcut=2,ncut=5,**kw):
    ed=np.quantile(nd[sel&J&(m>3.0)&(m<3.2)],np.linspace(0,1,9)); ed[0]=-1; ed[-1]=1e9
    p=run(tag+" prompt",sel&(s1<pcut)&(s2<pcut),ed=ed,**kw); n=run(tag+" nonprompt",sel&(s1>ncut)&(s2>ncut),ed=ed,**kw)
    d=p['slope']-n['slope']; ed_=np.hypot(p['eslope'],n['eslope'])
    sp=max(1,np.sqrt(p['chi2']/p['ndf'])); sn=max(1,np.sqrt(n['chi2']/n['ndf'])); eds=np.hypot(p['eslope']*sp,n['eslope']*sn)
    print("   => diff prompt-nonprompt %+.1f+-%.1f (%.1f sigma stat; %.1f sigma with chi2-scaled errors; prompt alone %.1f scaled)"%(100*d,100*ed_,d/ed_,d/eds,p['slope']/(p['eslope']*sp)),flush=True)
    res[tag+" diff"]=[d,ed_,eds]
run("all dz<0.1",base&dzc)
pair("nominal dz<0.1",base&dzc)
pair("no dz cut",base)
pair("cheb bkg",base&dzc,bkg="cheb")
pair("narrow ranges",base&dzc,Jr=(2.95,3.25),Sr=(3.45,3.95))
pair("prompt<1.5, nonprompt>4",base&dzc,pcut=1.5,ncut=4)
pair("Run2016G",base&dzc&~C['period']); pair("Run2016H",base&dzc&C['period'])
pair("pt 21-27",base&dzc&(C['pt']<27)); pair("pt>27",base&dzc&(C['pt']>=27))
pair("|y|<0.6",base&dzc&(abs(C['y'])<0.6))
pair("mu pt>5",base&dzc&(C['mu1_pt']>5)&(C['mu2_pt']>5))
med=np.median(C['PV_npvs'][base])
pair("low PU",base&dzc&(C['PV_npvs']<=med)); pair("high PU",base&dzc&(C['PV_npvs']>med))
json.dump(res,open("psi_res.json","w"),indent=1)
