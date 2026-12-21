import numpy as np, json, vfit as V
d=np.load('cache_base.npz'); shape=json.load(open('shape_cache.json'))
m=d['m']; pt=d['pt']; nd=d['PV_ndof']
iso1=d['mu1_pfRelIso03_chg']*d['mu1_pt']; iso2=d['mu2_pfRelIso03_chg']*d['mu2_pt']; iso=iso1+iso2
cell,nc=V.cells(nd,pt); B=iso>0; A=~B
R={}
def run(name,b,a,cell=cell,nc=nc,sel=None,**kw):
    if sel is None: sel=np.ones(len(m),bool)
    o=V.double_ratio(m[sel],cell[sel],nc,b[sel],a[sel],shape,**kw)
    R[name]={k:o[k] for k in ('dr32','e32','dr31','e31','dr21','e21','chi2_32','chi2_21','nvalid')}
    print(name,V.fmt(o),flush=True); return o
# variations of the fit
run('nominal',B,A)
run('cheb3',B,A,kind='cheb3'); run('fixws',B,A,fix_ws=True)
# by ndof bin: additive vs proportional
q=np.quantile(nd,np.linspace(0,1,9)); ib=np.clip(np.searchsorted(q,nd,side='right')-1,0,7)
ptc,npt=V.cells(np.zeros(len(m)),pt,nq=1)
byn=[]
for i in range(8):
    s=ib==i; o=run('ndof%d'%i,B,A,cell=ptc,nc=npt,sel=s); pB=B[s].mean()
    byn.append((float(np.median(nd[s])),float(pB),o['dr32'],o['e32'],o['dr31'],o['e31'],o['dr21'],o['e21']))
R['byndof']=byn
# pT ranges
for lo,hi in ((8,11.5),(11.5,18),(18,28)):
    run('pt%g-%g'%(lo,hi),B,A,sel=(pt>=lo)&(pt<hi))
# leading/trailing
run('lead_only',(iso1>0)&(iso2==0),A); run('trail_only',(iso2>0)&(iso1==0),A); run('both',(iso1>0)&(iso2>0),A)
# dose
for lo,hi in ((0,0.75),(0.75,1.5),(1.5,3),(3,6),(6,1e9)):
    run('dose%g-%g'%(lo,hi),(iso>lo)&(iso<=hi),A)
# rotated-cone track-jet control
for t in ('04','06'):
    r=d['saj_rot'+t]; print('P(rot%s)'%t, r.mean(), 'P(iso>0|rot)',B[r].mean(),'P(iso>0|!rot)',B[~r].mean())
    run('rot'+t,r,~r)
    run('nominal_given_norot'+t,B,A,sel=~r)
# mini iso and neutral
mini=d['mu1_miniPFRelIso_chg']*d['mu1_pt']+d['mu2_miniPFRelIso_chg']*d['mu2_pt']
run('mini',mini>0,mini==0)
neu=(d['mu1_pfRelIso03_all']-d['mu1_pfRelIso03_chg'])*d['mu1_pt']+(d['mu2_pfRelIso03_all']-d['mu2_pfRelIso03_chg'])*d['mu2_pt']
print('P(neu>0)',(neu>1e-3).mean())
run('neutral_at_chg0',(neu>1e-3)&A,(neu<=1e-3)&A)
json.dump(R,open('a1.json','w'),indent=1)
