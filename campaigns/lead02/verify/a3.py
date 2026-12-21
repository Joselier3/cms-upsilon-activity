import numpy as np, json, vfit as V
r=np.load('raw_red.npz'); c=np.load('cache_base.npz'); meta=json.load(open('raw_meta.json'))
print('raw files',len(meta),'events read',sum(x['n_read'] for x in meta),'golden',sum(x['n_golden'] for x in meta))
m=r['m']; pt=r['pt']; y=r['y']; nd=r['PV_ndof']
q=(abs(r['mu1_dz'])<0.1)&(abs(r['mu2_dz'])<0.1)&(m>8.7)&(m<11.3)
base=r['HLT_Dimuon8_Upsilon_Barrel']&(abs(y)<1.2)&(pt>8)&(pt<28)&q
print('raw base',base.sum())
def key(run,ev): return run.astype(np.uint64)*np.uint64(10**11)+ev.astype(np.uint64)
kr=key(r['run'][base],r['event'][base]); kc=key(c['run'],c['event'])
print('dup keys raw',len(kr)-len(np.unique(kr)))
# restrict cache to lumi/run covered: match
inr=np.isin(kr,kc); print('raw base rows found in cache: %.4f'%inr.mean())
# cache rows from the same runs+lumis
rl_r=np.unique(r['run'].astype(np.uint64)*np.uint64(100000)+r['luminosityBlock'].astype(np.uint64))
rl_c=c['run'].astype(np.uint64)*np.uint64(100000)+c['luminosityBlock'].astype(np.uint64)
cs=np.isin(rl_c,rl_r); print('cache rows in my lumis',cs.sum(),'found in raw: %.4f'%np.isin(kc[cs],kr).mean())
o=np.argsort(kc); pos=np.searchsorted(kc[o],kr[inr]); ci=o[pos]
dm=m[base][inr]-c['m'][ci]; print('mass diff: max abs %.2e, frac>1MeV %.5f'%(abs(dm).max(),(abs(dm)>1e-3).mean()))
isor=(r['mu1_pfRelIso03_chg']*r['mu1_pt']+r['mu2_pfRelIso03_chg']*r['mu2_pt'])[base][inr]
isoc=c['mu1_pfRelIso03_chg'][ci]*c['mu1_pt'][ci]+c['mu2_pfRelIso03_chg'][ci]*c['mu2_pt'][ci]
print('iso flag agreement %.5f'%((isor>0)==(isoc>0)).mean(),'ndof equal %.5f'%(nd[base][inr]==c['PV_ndof'][ci]).mean())
