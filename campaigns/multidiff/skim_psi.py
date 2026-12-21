"""Charmonium re-skim with jet and track-jet arrays (the quarkonia_v1 Charmonium skim lacks them).
usage: skim_psi.py <worker> <nworkers>.  Files are interleaved G/H so a partial run is balanced."""
import sys, numpy as np, awkward as ak
sys.path.insert(0, '/path/to/project/lib')
import cmsod
w, nw = int(sys.argv[1]), int(sys.argv[2])
TRIG = ['HLT_Dimuon13_PsiPrime', 'HLT_Dimuon20_Jpsi']
MU = ['pt', 'eta', 'phi', 'charge', 'softId', 'looseId', 'dz', 'dxy', 'dxyErr', 'pfRelIso03_chg', 'jetIdx']
EV = ['PV_ndof', 'PV_npvs', 'nJet', 'SoftActivityJetNjets2', 'SoftActivityJetNjets5', 'SoftActivityJetNjets10',
      'SoftActivityJetHT', 'SoftActivityJetHT2', 'SoftActivityJetHT5', 'SoftActivityJetHT10']
JAG = ['SoftActivityJet_pt', 'SoftActivityJet_eta', 'SoftActivityJet_phi', 'Jet_pt', 'Jet_eta', 'Jet_phi']
BR = ['Muon_' + x for x in MU] + EV + JAG + TRIG
MMU = 0.105658
def select(a):
    mu = ak.zip({k: a['Muon_' + k] for k in MU})
    mu = mu[(mu.pt > 3.0) & (abs(mu.eta) < 2.4) & mu.looseId]
    c = ak.combinations(mu, 2, fields=['a', 'b'])
    px = c.a.pt * np.cos(c.a.phi) + c.b.pt * np.cos(c.b.phi)
    py = c.a.pt * np.sin(c.a.phi) + c.b.pt * np.sin(c.b.phi)
    pz = c.a.pt * np.sinh(c.a.eta) + c.b.pt * np.sinh(c.b.eta)
    e = np.sqrt((c.a.pt * np.cosh(c.a.eta))**2 + MMU**2) + np.sqrt((c.b.pt * np.cosh(c.b.eta))**2 + MMU**2)
    m = np.sqrt(np.maximum(e**2 - px**2 - py**2 - pz**2, 0)); pt = np.sqrt(px**2 + py**2)
    y = 0.5 * np.log((e + pz) / (e - pz))
    ok = (m > 2.6) & (m < 4.2) & (c.a.charge * c.b.charge < 0) & (pt > 20) & (abs(y) < 1.25)
    ptk = ak.where(ok, pt, -1.0)
    best = ak.argmax(ptk, axis=1, keepdims=True)
    has = ak.fill_none(ak.max(ptk, axis=1), -1.0) > 0
    out = {}
    def first(x): return ak.to_numpy(ak.flatten(x[best][has]))
    out['m'] = first(m); out['pt'] = first(pt); out['y'] = first(y); out['phi'] = first(np.arctan2(py, px))
    for k in MU:
        if k == 'looseId': continue
        out['mu1_' + k] = first(c.a[k]); out['mu2_' + k] = first(c.b[k])
    ah = a[has]
    for k in ['run', 'luminosityBlock', 'event'] + EV + TRIG: out[k] = ak.to_numpy(ah[k])
    for k in JAG: out[k] = ah[k]
    return ak.zip(out, depth_limit=1)
jobs = []
fg, fh = cmsod.files('Charmonium_Run2016G'), cmsod.files('Charmonium_Run2016H')
for i in range(max(len(fg), len(fh))):
    if i < len(fh): jobs.append(('Charmonium_Run2016H', fh[i]))
    if i < len(fg): jobs.append(('Charmonium_Run2016G', fg[i]))
for i, (ds, u) in enumerate(jobs):
    if i % nw != w: continue
    cmsod.skim('multidiff_psi', ds, BR, select, triggers=TRIG, file_list=[u])
    print(i, ds, cmsod.skim_counts('multidiff_psi', ds), flush=True)
print('done')
