import numpy as np, json, vfit as V
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
d=np.load('cache_base.npz'); shape=json.load(open('shape_cache.json'))
m=d['m']; pt=d['pt']; nd=d['PV_ndof']
iso=d['mu1_pfRelIso03_chg']*d['mu1_pt']+d['mu2_pfRelIso03_chg']*d['mu2_pt']; B=iso>0; A=~B
cell,nc=V.cells(nd,pt)
D=np.zeros(V.NB); var=np.zeros(V.NB); HB=np.zeros(V.NB); HAw=np.zeros(V.NB)
T=np.zeros((3,V.NB)); N3A=N2A=N1A=0; SA=np.zeros(V.NB)
for c in range(nc):
    s=cell==c; ha=V.hist(m[s&A]); hb=V.hist(m[s&B])
    fa=V.fit(ha,shape); fb=V.fit(hb,shape); w=fb['n1']/fa['n1']
    D+=hb-w*ha; var+=hb+w*w*ha; HB+=hb; HAw+=w*ha
    for k,(M,n) in enumerate(((V.M1,fa['n1']),(V.M2,fa['n1']*fa['r21']),(V.M3,fa['n1']*fa['r21']*fa['r32']))):
        T[k]+=w*n*V.peak(V.CEN,M,fa['sc'],shape[0]*fa['ws'],*shape[1:])*V.BW
    N1A+=w*fa['n1']; N2A+=w*fa['n1']*fa['r21']; N3A+=w*fa['n1']*fa['r21']*fa['r32']
x=V.XN
def lsq(deg):
    X=np.vstack([x**i for i in range(deg+1)]+[T[0],T[1],T[2]]).T
    W=1/np.sqrt(var); beta,res,rk,sv=np.linalg.lstsq(X*W[:,None],D*W,rcond=None)
    cov=np.linalg.inv((X*W[:,None]).T@(X*W[:,None])); chi2=np.sum(((D-X@beta)*W)**2)
    return beta,np.sqrt(np.diag(cov)),chi2,X
out={}
for deg in (3,4,5):
    b,e,chi2,X=lsq(deg)
    c1,c2,c3=b[-3:]; e1,e2,e3=e[-3:]
    print('deg %d chi2 %.0f/%d: coefficient on A-templates  1S %.4f+-%.4f  2S %.4f+-%.4f  3S %.4f+-%.4f  -> 3S/2S = %.4f, 3S/1S = %.4f, 2S/1S = %.4f'%(deg,chi2,V.NB-deg-4,c1,e1,c2,e2,c3,e3,(1+c3)/(1+c2),(1+c3)/(1+c1),(1+c2)/(1+c1)))
    out[deg]=dict(c=[c1,c2,c3],e=[e1,e2,e3],chi2=chi2)
    if deg==4: bb,XX=b,X
json.dump(out,open('a5.json','w'),indent=1)
np.save('a5_arrays.npy',np.array([D,var,XX[:,:5]@bb[:5],XX@bb,T[1],T[2],HB,HAw]))
