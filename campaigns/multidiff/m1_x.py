import numpy as np, awkward as ak
z = dict(np.load('pf_ev.npz')); nd = z['PV_ndof']; npv = z['PV_npvs']
print('<n05_pup>', z['n05_pup'].mean(), ' N05(dz0.2 sub)', (z['n05_dz0.2'] - 0.4 * z['n05_sb']).mean(), 'var n_sb', z['n05_sb'].var(), z['n05_sb'].mean())
for a, b in ((30, 45), (60, 70), (75, 85), (100, 115), (130, 160)):
    s = (nd > a) & (nd < b); print(a, b, 'n05_pup mean %.1f rms %.1f | raw dz0.2 mean %.1f rms %.1f | dz0.1 rms %.1f | pup slope vs npvs %.3f' % (z['n05_pup'][s].mean(), z['n05_pup'][s].std(), z['n05_dz0.2'][s].mean(), z['n05_dz0.2'][s].std(), z['n05_dz0.1'][s].std(), np.polyfit(npv[s], z['n05_pup'][s], 1)[0]))
a = ak.from_parquet('pf_all.parquet', columns=['pf_pt', 'pf_dz', 'pf_puppiWeight', 'pf_pdgId', 'pf_eta', 'pf_pvAssocQuality'])
pid = abs(a.pf_pdgId); s = ((pid == 211)) & (abs(a.pf_eta) < 2.4) & (a.pf_pt > 0.5) & (a.pf_puppiWeight == 1)
dz = abs(ak.to_numpy(ak.flatten(a.pf_dz[s]))); print('puppi==1, pt>.5: frac |dz|<0.1 %.3f <0.2 %.3f <0.5 %.3f >1 %.3f' % ((dz < .1).mean(), (dz < .2).mean(), (dz < .5).mean(), (dz > 1).mean()))
s2 = ((pid == 211)) & (abs(a.pf_eta) < 2.4) & (a.pf_pt > 0.5) & (abs(a.pf_dz) < 0.05); pw = ak.to_numpy(ak.flatten(a.pf_puppiWeight[s2])); print('|dz|<0.05: frac puppi==1 %.3f, ==0 %.3f' % ((pw == 1).mean(), (pw == 0).mean()))
