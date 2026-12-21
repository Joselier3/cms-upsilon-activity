import numpy as np, json, time, vfit as V
d=np.load('cache_base.npz')
m=d['m']; pt=d['pt']; y=d['y']
base=d['HLT_Dimuon8_Upsilon_Barrel']&(abs(y)<1.2)&(pt>8)&(pt<28)&(d['mu1_softId']>0)&(d['mu2_softId']>0)&(abs(d['mu1_dz'])<0.1)&(abs(d['mu2_dz'])<0.1)&(m>8.7)&(m<11.3)
print('N base',base.sum())
iso=d['mu1_pfRelIso03_chg']*d['mu1_pt']+d['mu2_pfRelIso03_chg']*d['mu2_pt']
print('P(iso>0)',(iso[base]>0).mean())
shape0=[0.062,1.8,0.5,1.5,2.5]
t=time.time()
f=V.fit(V.hist(m[base]),shape0,'expq',free_shape=True)
print('inclusive',f['valid'],'n1 %.0f'%f['n1'],'mass %.4f'%(V.M1*f['sc']),'shape',np.round(f['shape'],4),'chi2',round(f['chi2']),'r21 %.4f r32 %.4f'%(f['r21'],f['r32']),time.time()-t)
shape=list(f['shape']); json.dump(shape,open('shape_cache.json','w'))
mm=m[base]; nd=d['PV_ndof'][base]; cell,nc=V.cells(nd,pt[base]); B=iso[base]>0
t=time.time()
o=V.double_ratio(mm,cell,nc,B,~B,shape); print('NOMINAL',V.fmt(o),time.time()-t)
rng=np.random.default_rng(7); R=rng.random(len(mm))<0.5
o2=V.double_ratio(mm,cell,nc,R,~R,shape); print('closure',V.fmt(o2))
np.save('nom_cells.npy',np.array([o['d32'],o['e32c']]))
