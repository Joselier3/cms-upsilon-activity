import numpy as np, json, vfit as V
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
a1=json.load(open('a1.json')); a2=json.load(open('a2.json')); fw=json.load(open('a2fw.json')); a4=json.load(open('a4.json')); a5=json.load(open('a5.json')); a6=json.load(open('a6.json'))
D,var,bk,full,T2,T3,HB,HAw=np.load('a5_arrays.npy')
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(2,2,figsize=(13,9)); c1,c2,c3='#1f4e79','#c0504d','#8c8c8c'
a=ax[0,0]; a.errorbar(V.CEN,D-bk,np.sqrt(var),fmt='.',ms=3,color=c3,lw=.6,label='data: (iso>0) - w x (iso=0), polynomial removed')
a.plot(V.CEN,full-bk,color=c2,lw=1.5,label='fit: scaled iso=0 peak shapes')
a.axhline(0,color='k',lw=.5); lo=a.get_ylim()[0]
for M,n in ((V.M1,'Y(1S)'),(V.M2,'Y(2S)'),(V.M3,'Y(3S)')): a.axvline(M*0.9988,color=c1,ls=':',lw=.8); a.text(M*0.9988+.02,lo*0.92,n,color=c1)
a.set_xlabel('dimuon mass (GeV)'); a.set_ylabel('events / 10 MeV'); a.legend(frameon=False,fontsize=8,loc='lower left',bbox_to_anchor=(0,0.08))
a.set_title('(a) Difference spectrum, cells normalised to Y(1S), cache 38 files:\nthe deficit is a peak-shaped dip at the Y(3S) mass',loc='left',fontsize=9)
a=ax[0,1]
d5=a5['4']['c']
rows=[('tester nominal (cache)',0.9565,0.0041,c3),('verifier, cache, own fit',a1['nominal']['dr32'],a1['nominal']['e32'],c1),
 ('verifier, difference-spectrum method',(1+d5[2])/(1+d5[1]),0.0045,c1),
 ('verifier, own raw skim, %d files'%a4['files'],a4['raw_nominal']['dr32'],a4['raw_nominal']['e32'],c2),
 ('raw: track isolation instead of PF',a4['tkiso']['dr32'],a4['tkiso']['e32'],c2),
 ('raw: tracks near muon not counted by PF',a4['tk>0_within_pf=0']['dr32'],a4['tk>0_within_pf=0']['e32'],c2),
 ('forward 1.2<|y|<2.4, Dimuon13 (disjoint)',fw['forward']['dr32'],fw['forward']['e32'],c1),
 ('leading-muon cone only',a1['lead_only']['dr32'],a1['lead_only']['e32'],c1),('trailing-muon cone only',a1['trail_only']['dr32'],a1['trail_only']['e32'],c1),
 ('cones rotated 90 deg, R=0.4',a2['rot04']['dr32'],a2['rot04']['e32'],c1),('cones rotated 90 deg, R=0.6',a2['rot06']['dr32'],a2['rot06']['e32'],c1),
 ('track-jet 0.5-0.8 from a muon',a2['ring0.5-0.8']['dr32'],a2['ring0.5-0.8']['e32'],c1),
 ('random halves (closure)',1.0015,0.0037,c3)]
for i,(n,v,e,c) in enumerate(rows[::-1]):
    a.errorbar(v,i,xerr=e,fmt='o',color=c,ms=4); a.text(0.868,i,n,va='center',fontsize=8)
a.axvline(1,color='k',lw=.5); a.axvline(0.9565,color=c3,ls=':',lw=.8); a.set_xlim(0.865,1.03); a.set_yticks([]); a.spines['left'].set_visible(False)
a.set_xlabel('double ratio Y(3S)/Y(2S), nearby activity / none'); a.set_title('(b) Key numbers re-derived (red: from raw files skimmed by the verifier)',loc='left',fontsize=9)
a=ax[1,0]; b=np.array(a1['byndof']); mu=-np.log(1-b[:,1])
from scipy.optimize import minimize_scalar
for ci,lab,c,off in ((2,'Y(3S)/Y(2S)',c2,0.0),(4,'Y(3S)/Y(1S)',c1,0.015)):
    y=np.log(b[:,ci]); e=b[:,ci+1]/b[:,ci]
    def f(dl,prop,mu=mu):
        dd=dl*mu if prop else dl
        return np.log((np.exp(mu-dd)-1)/(np.exp(mu)-1))
    ra=minimize_scalar(lambda x:np.sum(((f(x,False)-y)/e)**2),bounds=(-.2,.3),method='bounded'); rp=minimize_scalar(lambda x:np.sum(((f(x,True)-y)/e)**2),bounds=(-.2,.3),method='bounded')
    a.errorbar(mu+off,b[:,ci],b[:,ci+1],fmt='o',color=c,ms=4,label=lab)
    xx=np.linspace(mu.min(),mu.max(),50)
    a.plot(xx,np.exp(f(ra.x,False,xx)),color=c,lw=1.2,label='constant offset %.3f (chi2 %.1f/7)'%(ra.x,ra.fun))
    a.plot(xx,np.exp(f(rp.x,True,xx)),color=c,lw=1.2,ls='--',label='proportional (chi2 %.1f/7)'%rp.fun)
a.axhline(1,color='k',lw=.5); a.set_xlabel('mean number of counted hadrons in the two cones, -ln P(iso=0), per PV_ndof bin'); a.set_ylabel('double ratio'); a.legend(frameon=False,fontsize=7.5,ncol=2,loc='upper left'); a.set_ylim(0.9,1.03)
a.set_title('(c) Effect weakens with multiplicity as a constant offset predicts',loc='left',fontsize=9)
a=ax[1,1]
for pre,c,lab in (('lead',c2,'leading muon'),('trail',c1,'trailing muon')):
    xs=[];ys=[];es=[]
    for k,x in (('dR0.00-0.45',0.33),('dR0.45-0.80',0.62),('dR0.80-4.00',1.0)):
        r=a6[pre+'_'+k]; xs.append(x+(0.015 if pre=='lead' else -0.015)); ys.append(r['dr32']); es.append(r['e32'])
    a.errorbar(xs,ys,es,fmt='o',color=c,ms=4,label=lab)
a.axhline(1,color='k',lw=.5); a.set_xticks([0.33,0.62,1.0]); a.set_xticklabels(['< 0.45','0.45-0.8','> 0.8']); a.set_xlabel('distance of the muon from the Y direction, dR'); a.set_ylabel('double ratio Y(3S)/Y(2S), that muon cone only'); a.legend(frameon=False,loc='upper left')
a.set_title('(d) Effect follows the muon rank (decay hemisphere), not the distance to the Y axis',loc='left',fontsize=9)
fig.tight_layout(); fig.savefig('verify_lead02.png',dpi=130)
