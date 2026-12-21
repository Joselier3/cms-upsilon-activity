import numpy as np, json, vfit as V
d=np.load('cache_base.npz'); shape=json.load(open('shape_cache.json'))
m=d['m']; pt=d['pt']; nd=d['PV_ndof']; N=len(m)
p1,p2=d['mu1_pt'],d['mu2_pt']
iso1=d['mu1_pfRelIso03_chg']*p1; iso2=d['mu2_pfRelIso03_chg']*p2
pz=p1*np.sinh(d['mu1_eta'])+p2*np.sinh(d['mu2_eta']); eta=np.arcsinh(pz/pt); phi=d['phi']
def dR(e,p): return np.hypot(e-eta,(p-phi+np.pi)%(2*np.pi)-np.pi)
dr1=dR(d['mu1_eta'],d['mu1_phi']); dr2=dR(d['mu2_eta'],d['mu2_phi'])
print('median dR(mu,Y): lead %.2f trail %.2f'%(np.median(dr1),np.median(dr2)))
cell,nc=V.cells(nd,pt)
# per-muon entries: other muon isolated
M=np.concatenate([m[iso2==0],m[iso1==0]]); C=np.concatenate([cell[iso2==0],cell[iso1==0]])
I=np.concatenate([iso1[iso2==0],iso2[iso1==0]]); DRm=np.concatenate([dr1[iso2==0],dr2[iso1==0]])
L=np.concatenate([np.ones((iso2==0).sum(),bool),np.zeros((iso1==0).sum(),bool)])
PT=np.concatenate([pt[iso2==0],pt[iso1==0]])
R={}
def run(name,sel):
    o=V.double_ratio(M[sel],C[sel],nc,(I>0)[sel],(I==0)[sel],shape)
    R[name]={k:o[k] for k in ('dr32','e32','dr31','e31','dr21','e21','chi2_32','nvalid','ncell')}; R[name]['pB']=float((I>0)[sel].mean()); R[name]['n']=int(sel.sum())
    print(name,'P(iso>0)=%.3f n=%d'%((I>0)[sel].mean(),sel.sum()),V.fmt(o),flush=True)
run('lead',L); run('trail',~L)
ed=[0,0.3,0.45,0.6,0.8,1.1,4]
for a,b in zip(ed[:-1],ed[1:]):
    s=(DRm>=a)&(DRm<b); run('dR%.2f-%.2f'%(a,b),s)
for a,b in ((0,0.45),(0.45,0.8),(0.8,4)):
    s=(DRm>=a)&(DRm<b); run('lead_dR%.2f-%.2f'%(a,b),s&L); run('trail_dR%.2f-%.2f'%(a,b),s&~L)
json.dump(R,open('a6.json','w'),indent=1)
