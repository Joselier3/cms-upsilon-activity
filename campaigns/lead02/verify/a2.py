import numpy as np, json, vfit as V
d=np.load('cache_red.npz'); s=np.load('cache_saj.npz'); shape=json.load(open('shape_cache.json'))
assert np.allclose(d['m'],s['m'])
m=d['m']; pt=d['pt']; y=d['y']; nd=d['PV_ndof']
q=(d['mu1_softId']>0)&(d['mu2_softId']>0)&(abs(d['mu1_dz'])<0.1)&(abs(d['mu2_dz'])<0.1)&(m>8.7)&(m<11.3)
base=d['HLT_Dimuon8_Upsilon_Barrel']&(abs(y)<1.2)&(pt>8)&(pt<28)&q
iso=d['mu1_pfRelIso03_chg']*d['mu1_pt']+d['mu2_pfRelIso03_chg']*d['mu2_pt']; B=iso>0; A=~B
R={}
def run(name,b,a,sel,shape=shape,ptedges=(8, 9.5, 11.5, 13.5, 15.5, 18, 21, 24, 28),**kw):
    cell,nc=V.cells(nd[sel],pt[sel],ptedges=ptedges)
    o=V.double_ratio(m[sel],cell,nc,b[sel],a[sel],shape,**kw)
    R[name]={k:o[k] for k in ('dr32','e32','dr31','e31','dr21','e21','chi2_32','chi2_21','nvalid','ncell')}
    print(name,V.fmt(o),flush=True); return o
print('SAJ min pt',np.percentile(s['ptmin'][base],[1,50]),'nclean mean',s['nclean'][base].mean())
for t in ('04','06'):
    r=s['rot'+t]
    print('P(rot%s)=%.3f P(iso>0|rot)=%.4f P(iso>0|!rot)=%.4f'%(t,r[base].mean(),B[base&r].mean(),B[base&~r].mean()))
    run('rot'+t,r,~r,base)
ring=s['ring']; print('P(ring)',ring[base].mean(),B[base&ring].mean(),B[base&~ring].mean())
run('ring0.5-0.8',ring,~ring,base)
run('nominal_no_rot_no_ring',B,A,base&~s['rot06']&~ring)
for lo,hi in ((8,11.5),(11.5,18),(18,28)):
    run('pt%g-%g'%(lo,hi),B,A,base&(pt>=lo)&(pt<hi))
run('RunG',B,A,base&~d['isH']); run('RunH',B,A,base&d['isH'])
json.dump(R,open('a2.json','w'),indent=1)
