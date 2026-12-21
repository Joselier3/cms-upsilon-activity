import numpy as np, json, vfit as V
d=np.load('cache_base.npz'); shape=json.load(open('shape_cache.json'))
m=d['m']; cell,nc=V.cells(d['PV_ndof'],d['pt'])
iso=d['mu1_pfRelIso03_chg']*d['mu1_pt']+d['mu2_pfRelIso03_chg']*d['mu2_pt']
pB=(iso>0).mean(); out=[]
rng=np.random.default_rng(11)
for i in range(12):
    R=rng.random(len(m))<pB   # same 76/24 split as the real one
    o=V.double_ratio(m,cell,nc,R,~R,shape); out.append((o['dr32'],o['e32'],o['dr31'],o['dr21'])); print(i,'%.4f +- %.4f'%(o['dr32'],o['e32']),flush=True)
out=np.array(out); print('mean %.4f rms %.4f mean quoted err %.4f ; 31 rms %.4f ; 21 rms %.4f'%(out[:,0].mean(),out[:,0].std(ddof=1),out[:,1].mean(),out[:,2].std(ddof=1),out[:,3].std(ddof=1)))
json.dump(out.tolist(),open('a7.json','w'))
