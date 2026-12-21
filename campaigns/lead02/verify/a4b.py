import numpy as np, json, vfit as V
r=np.load('raw_red.npz'); meta=json.load(open('raw_meta.json'))
m=r['m']; pt=r['pt']; y=r['y']; nd=r['PV_ndof']; p1,p2=r['mu1_pt'],r['mu2_pt']
q=(abs(r['mu1_dz'])<0.1)&(abs(r['mu2_dz'])<0.1)&(m>8.7)&(m<11.3)
base=r['HLT_Dimuon8_Upsilon_Barrel']&(abs(y)<1.2)&(pt>8)&(pt<28)&q
iso=r['mu1_pfRelIso03_chg']*p1+r['mu2_pfRelIso03_chg']*p2; B=iso>0; A=~B
tk=r['mu1_tkRelIso']*p1+r['mu2_tkRelIso']*p2; T=tk>0
npv=r['PV_npvs']
print('P(tk>0 | pf=0) by PV_npvs <=12, 13-18, 19-25, >25:',[round(T[base&A&(npv>=a)&(npv<=b)].mean(),3) for a,b in ((0,12),(13,18),(19,25),(26,99))])
print('P(pf>0) by PV_npvs at 60<ndof<80:',[round(B[base&(nd>60)&(nd<80)&(npv>=a)&(npv<=b)].mean(),3) for a,b in ((0,12),(13,18),(19,25),(26,99))])
x=tk[base&A&T]; print('tk sum pT in (tk>0,pf=0): quantiles 10/50/90 %:',np.round(np.quantile(x,[.1,.5,.9]),2))
x=iso[base&B]; print('pf chg sum pT in pf>0: quantiles 10/50/90 %:',np.round(np.quantile(x,[.01,.1,.5,.9]),2))
R={}
fwd=r['HLT_Dimuon13_Upsilon']&(abs(y)>1.2)&(abs(y)<2.4)&(pt>13)&(pt<40)&q
f=V.fit(V.hist(m[fwd]),json.load(open('shape_fw.json')),'expq',free_shape=True); shf=list(f['shape'])
print('raw forward N',fwd.sum(),'mass %.4f sigma %.0f MeV'%(V.M1*f['sc'],1e3*shf[0]))
def run(name,b,a,sel,shape,ptedges):
    cell,nc=V.cells(nd[sel],pt[sel],ptedges=ptedges)
    o=V.double_ratio(m[sel],cell,nc,b[sel],a[sel],shape)
    R[name]={k:o[k] for k in ('dr32','e32','dr31','e31','dr21','e21','chi2_32','chi2_21','nvalid','ncell')}
    print(name,V.fmt(o),flush=True)
pe=(13,15,17,19,22,25,29,34,40)
run('raw_forward',B,A,fwd,shf,pe); run('raw_forward_tk',T,~T,fwd,shf,pe)
json.dump(R,open('a4b.json','w'),indent=1)
