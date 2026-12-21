import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
T=json.load(open("ups_trend_dz.json")); Ps=json.load(open("psi_res.json")); I=json.load(open("ups_iso.json"))
fig,ax=plt.subplots(1,3,figsize=(17,4.8))
for tag,mk,lab in (("nominal_16q","o","cache, 38 files (verifier fit)"),("RAW6files_8bins","s","verifier raw skim, 6 files")):
    r=np.array(T[tag]["rows"])
    ax[0].errorbar(r[:,0],r[:,2],r[:,3],fmt=mk,color="#2a6fb0",mfc="none" if mk=="s" else None,label="Y(2S)/Y(1S) "+lab)
    ax[0].errorbar(r[:,0],r[:,4],r[:,5],fmt=mk,color="#c4572e",mfc="none" if mk=="s" else None,label="Y(3S)/Y(1S) "+lab)
ax[0].set_xlabel("PV_ndof");ax[0].set_ylabel("dimuon yield ratio");ax[0].set_title("quarkonia-01: pT>8, |y|<1.2, |dz|<0.1");ax[0].legend(fontsize=7);ax[0].grid(alpha=.3)
tags=[k for k in I if not k.startswith("dose") and "both" not in k and "only" not in k]
y=np.arange(len(tags))
for k,c,o in (("r32","#c4572e",0.2),("r31","#6a4c93",0),("r21","#2a6fb0",-0.2)):
    ax[1].errorbar([I[t][k][0] for t in tags],y+o,xerr=[I[t][k][1] for t in tags],fmt="o",ms=3,color=c,label={"r32":"3S/2S","r31":"3S/1S","r21":"2S/1S"}[k])
ax[1].axvline(1,color="k",lw=.8);ax[1].set_yticks(y);ax[1].set_yticklabels(tags,fontsize=7);ax[1].invert_yaxis()
ax[1].set_xlabel("double ratio (iso>0)/(iso=0) at fixed PV_ndof, pT");ax[1].set_title("quarkonia-02");ax[1].legend(fontsize=7);ax[1].grid(alpha=.3)
for tag,c in (("nominal dz<0.1 prompt","#2a6fb0"),("nominal dz<0.1 nonprompt","#c4572e")):
    r=np.array(Ps[tag]["rows"]); w=1/r[:,4]**2; n=np.sum(w*r[:,3])/w.sum()
    ax[2].errorbar(r[:,0],r[:,3]/n,r[:,4]/n,fmt="o",color=c,label="%s: %+.1f+-%.1f %%/100 ndof"%(tag.split()[-1],100*Ps[tag]["slope"],100*Ps[tag]["eslope"]))
ax[2].set_xlabel("PV_ndof");ax[2].set_ylabel("psi(2S)/J/psi yield ratio / mean");ax[2].set_title("quarkonia-04: pT>21, |y|<1.2");ax[2].legend(fontsize=8);ax[2].grid(alpha=.3)
plt.tight_layout();plt.savefig("verify_quarkonia.png",dpi=130)
