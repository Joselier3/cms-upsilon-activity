import glob, numpy as np, pyarrow.parquet as pq, sys
P='/path/to/project'
which=sys.argv[1]
if which=="ups":
    dss=["MuOnia_Run2016G","MuOnia_Run2016H"]; trg=["HLT_Dimuon8_Upsilon_Barrel"]; mr=(8.4,11.6)
else:
    dss=["Charmonium_Run2016G","Charmonium_Run2016H"]; trg=["HLT_Dimuon20_Jpsi","HLT_Dimuon13_PsiPrime"]; mr=(2.7,4.1)
cols=["m","pt","y","mu1_pt","mu2_pt","mu1_eta","mu2_eta","mu1_phi","mu2_phi","mu1_charge","mu2_charge","mu1_softId","mu2_softId",
      "mu1_dz","mu2_dz","mu1_dxy","mu2_dxy","mu1_dxyErr","mu2_dxyErr","mu1_pfRelIso03_chg","mu2_pfRelIso03_chg",
      "run","luminosityBlock","event","PV_ndof","PV_npvs","nJet","npair"]+trg
acc={c:[] for c in cols}; acc["period"]=[]; acc["fidx"]=[]
k=0
for ds in dss:
    for f in sorted(glob.glob(f"{P}/cache/quarkonia_v1/{ds}/*.parquet")):
        t=pq.read_table(f,columns=cols)
        m=t["m"].to_numpy(zero_copy_only=False)
        tm=np.zeros(len(m),bool)
        for x in trg: tm|=t[x].to_numpy(zero_copy_only=False)
        s=tm&(m>mr[0])&(m<mr[1])
        for c in cols: acc[c].append(t[c].to_numpy(zero_copy_only=False)[s])
        acc["period"].append(np.full(s.sum(),ds.endswith("H"))); acc["fidx"].append(np.full(s.sum(),k,np.int16)); k+=1
        print(ds,f[-20:],len(m),s.sum(),flush=True)
np.savez(f"{P}/cache/quarkonia_verify/cache_{which}.npz",**{c:np.concatenate(v) for c,v in acc.items()})
