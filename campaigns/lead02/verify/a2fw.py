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
# forward, disjoint events
fw=d['HLT_Dimuon13_Upsilon']&(abs(y)>1.2)&(abs(y)<2.4)&(pt>13)&(pt<40)&q
print('N forward',fw.sum(),'overlap with base',(fw&base).sum(),'P(B)',B[fw].mean())
f=V.fit(V.hist(m[fw]),shape,'expq',free_shape=True)
print('forward inclusive: valid',f['valid'],'mass %.4f'%(V.M1*f['sc']),'shape',np.round(f['shape'],4),'chi2 %.0f'%f['chi2'],'n1 %.0f'%f['n1'])
shf=list(f['shape']); json.dump(shf,open('shape_fw.json','w'))
pe=(13,15,17,19,22,25,29,34,40)
run('forward',B,A,fw,shape=shf,ptedges=pe)
run('forward_cheb3',B,A,fw,shape=shf,ptedges=pe,kind='cheb3')
rng=np.random.default_rng(3); r=rng.random(len(m))<0.5
run('forward_closure',r,~r,fw,shape=shf,ptedges=pe)
for lo,hi in ((1.2,1.6),(1.6,2.4)):
    run('forward_y%g-%g'%(lo,hi),B,A,fw&(abs(y)>lo)&(abs(y)<hi),shape=shf,ptedges=pe)
json.dump(R,open('a2fw.json','w'),indent=1)
