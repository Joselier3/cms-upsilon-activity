"""M1: load the PF-candidate slice (cache/lead02_pf), build track counts and true sphericity, match to quarkonia_v1 cache rows
for Jet/SoftActivityJet arrays. Writes pf_events.parquet."""
import glob, numpy as np, awkward as ak
a = ak.concatenate([ak.from_parquet(f) for f in sorted(glob.glob('../../cache/lead02_pf/*/*.parquet'))])
print(len(a), a.fields)
print('pvAssocQuality counts', np.unique(ak.to_numpy(ak.flatten(a.pf_pvAssocQuality)), return_counts=True))
pid = abs(a.pf_pdgId)
print('pdg', np.unique(ak.to_numpy(ak.flatten(pid)), return_counts=True))
ch = (pid == 211) | (pid == 11) | (pid == 13)
print('charged pt quantiles', np.quantile(ak.to_numpy(ak.flatten(a.pf_pt[ch])), [0, .01, .05, .25, .5, .9]))
for q in range(8):
    s = ch & (a.pf_pvAssocQuality == q)
    d = ak.to_numpy(ak.flatten(a.pf_dz[s]))
    if len(d): print(q, len(d), 'frac |dz|<0.1', (abs(d) < 0.1).mean(), '<0.2', (abs(d) < 0.2).mean())
ak.to_parquet(a, 'pf_all.parquet')
