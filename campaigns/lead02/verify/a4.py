import numpy as np, json, vfit as V, sys
r=np.load('raw_red.npz'); meta=json.load(open('raw_meta.json'))
prior=['737D2BD0']  # placeholder
m=r['m']; pt=r['pt']; y=r['y']; nd=r['PV_ndof']
q=(abs(r['mu1_dz'])<0.1)&(abs(r['mu2_dz'])<0.1)&(m>8.7)&(m<11.3)
base=r['HLT_Dimuon8_Upsilon_Barrel']&(abs(y)<1.2)&(pt>8)&(pt<28)&q
print('files',len(meta),'events read',sum(x['n_read'] for x in meta),'base',base.sum())
f=V.fit(V.hist(m[base]),[0.055,1.64,0.31,1.28,12.],'expq',free_shape=True)
print('raw inclusive: mass %.4f core sigma %.1f MeV n1 %.0f chi2 %.0f'%(V.M1*f['sc'],1e3*f['shape'][0],f['n1'],f['chi2']),np.round(f['shape'],3))
shape=list(f['shape'])
p1,p2=r['mu1_pt'],r['mu2_pt']
iso=r['mu1_pfRelIso03_chg']*p1+r['mu2_pfRelIso03_chg']*p2; B=iso>0; A=~B
R={'files':len(meta),'events_read':sum(x['n_read'] for x in meta),'base':int(base.sum())}
def run(name,b,a,sel=base,**kw):
    cell,nc=V.cells(nd[sel],pt[sel])
    o=V.double_ratio(m[sel],cell,nc,b[sel],a[sel],shape,**kw)
    R[name]={k:o[k] for k in ('dr32','e32','dr31','e31','dr21','e21','chi2_32','chi2_21','nvalid','ncell')}
    print(name,V.fmt(o),flush=True); return o
run('raw_nominal',B,A)
tk=r['mu1_tkRelIso']*p1+r['mu2_tkRelIso']*p2; T=tk>0
print('P(pf>0)=%.3f P(tk>0)=%.3f agree=%.3f P(tk>0|pf=0)=%.3f P(pf>0|tk=0)=%.3f'%(B[base].mean(),T[base].mean(),(B==T)[base].mean(),T[base&A].mean(),B[base&~T].mean()))
run('tkiso',T,~T)
run('tk>0_within_pf=0',T,~T,base&A)
run('pf>0_within_tk=0',B,A,base&~T)
i4=(r['mu1_pfRelIso04_all']-r['mu1_pfRelIso03_all'])*p1+(r['mu2_pfRelIso04_all']-r['mu2_pfRelIso03_all'])*p2
print('P(annulus0.3-0.4 all >0)',(i4>1e-3)[base].mean())
run('annulus03-04_all_within_pf=0',i4>1e-3,i4<=1e-3,base&A)
# low-pT electrons (coarse cells: 3 ndof x 2 pT)
def runc(name,b,a,sel=base):
    cell,nc=V.cells(nd[sel],pt[sel],nq=3,ptedges=(8,13.5,28))
    o=V.double_ratio(m[sel],cell,nc,b[sel],a[sel],shape)
    R[name]={k:o[k] for k in ('dr32','e32','dr31','e31','dr21','e21','chi2_32','chi2_21','nvalid','ncell')}
    print(name,V.fmt(o),flush=True); return o
runc('coarse_nominal',B,A)
for nm in ('le','lepv','leconv'):
    n=r[nm+'_mu1']+r[nm+'_mu2']; nr=r[nm+'_rot_mu1']+r[nm+'_rot_mu2']
    print(nm,'P(near)=%.4f P(rot)=%.4f (per cone %.4f vs %.4f)  P(near|B)=%.4f P(near|A)=%.4f'%((n>0)[base].mean(),(nr>0)[base].mean(),n[base].mean()/2,nr[base].mean()/4,(n>0)[base&B].mean(),(n>0)[base&A].mean()))
n=r['lepv_mu1']+r['lepv_mu2']
runc('lepv_near_vs_none',n>0,n==0)
runc('lepv_near_within_B',n>0,n==0,base&B)
run('nominal_no_le',B,A,base&((r['le_mu1']+r['le_mu2'])==0))
# resolution proxy
rel=np.hypot(r['mu1_ptErr']/p1,r['mu2_ptErr']/p2)/2
print('mean rel mass err proxy: A %.5f B %.5f'%(rel[base&A].mean(),rel[base&B].mean()))
fs=r['nfsr']>0; print('P(fsr)',fs[base].mean()); 
json.dump(R,open('a4.json','w'),indent=1)
