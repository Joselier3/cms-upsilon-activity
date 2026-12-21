import numpy as np, vfit as V, time
d=np.load('cache_red.npz')
m=d['m']; pt=d['pt']; y=d['y']
base=d['HLT_Dimuon8_Upsilon_Barrel']&(abs(y)<1.2)&(pt>8)&(pt<28)&(d['mu1_softId']>0)&(d['mu2_softId']>0)&(abs(d['mu1_dz'])<0.1)&(abs(d['mu2_dz'])<0.1)&(m>8.7)&(m<11.3)
x=d['mu1_pfRelIso03_chg'][base]; print(x[:10], (x>0).mean(), (x>1e-6).mean(), x.dtype, np.sort(x)[::len(x)//10])
keep={k:d[k][base] for k in d.files}
np.savez('cache_base.npz',**keep)
h=V.hist(m[base]); np.save('h_incl.npy',h); print(h[::20])
