"""PFNano (record 31310) slice: Upsilon-trigger dimuon events with their PF candidates. usage: pf_skim.py <file_idx> <max_events>"""
import sys, os, json, time, numpy as np, awkward as ak, uproot
sys.path.insert(0, '../../lib'); import cmsod
fi, maxev = int(sys.argv[1]), int(sys.argv[2])
url = json.load(open('meta/filelists.json'))['31310']['files'][fi][0]
out = f'../../cache/lead02_pf/f{fi}'; os.makedirs(out, exist_ok=True)
MMU = 0.105658
PF = ['pt', 'eta', 'phi', 'pdgId', 'dz', 'pvAssocQuality', 'puppiWeight']
MU = ['pt', 'eta', 'phi', 'charge', 'softId', 'looseId', 'dz', 'pfRelIso03_chg', 'pfRelIso03_all', 'miniPFRelIso_chg', 'miniPFRelIso_all', 'pfRelIso04_all', 'tkRelIso', 'ptErr', 'isPFcand']
BR = ['PFCands_' + k for k in PF] + ['Muon_' + k for k in MU] + ['PV_ndof', 'PV_npvs', 'HLT_Dimuon8_Upsilon_Barrel', 'HLT_Dimuon13_Upsilon', 'run', 'luminosityBlock', 'event']
STEP = 2000
def get(t, a, b):
    for i in range(8):
        try: return t.arrays(BR, entry_start=a, entry_stop=b)
        except Exception as e:
            print('retry', i, repr(e)[:120], flush=True); time.sleep(5 + 5 * i); t = uproot.open(url, timeout=300)['Events']
    raise RuntimeError('failed')
t = uproot.open(url, timeout=300)['Events']
for a0 in range(0, min(maxev, t.num_entries), STEP):
    p = f'{out}/{a0:07d}.parquet'
    if os.path.exists(p + '.done'): continue
    t0 = time.time(); a = get(t, a0, a0 + STEP); n = len(a)
    a = a[cmsod.lumi_mask(a.run, a.luminosityBlock)]
    a = a[a.HLT_Dimuon8_Upsilon_Barrel | a.HLT_Dimuon13_Upsilon]
    mu = ak.zip({k: a['Muon_' + k] for k in MU}); mu['idx'] = ak.local_index(mu.pt)
    mu = mu[(mu.pt > 3) & (abs(mu.eta) < 2.4) & mu.softId & (abs(mu.dz) < 0.1)]
    c = ak.combinations(mu, 2, fields=['a', 'b'])
    px = c.a.pt * np.cos(c.a.phi) + c.b.pt * np.cos(c.b.phi); py = c.a.pt * np.sin(c.a.phi) + c.b.pt * np.sin(c.b.phi); pz = c.a.pt * np.sinh(c.a.eta) + c.b.pt * np.sinh(c.b.eta)
    e = np.sqrt((c.a.pt * np.cosh(c.a.eta))**2 + MMU**2) + np.sqrt((c.b.pt * np.cosh(c.b.eta))**2 + MMU**2)
    m = np.sqrt(np.maximum(e**2 - px**2 - py**2 - pz**2, 0)); pt = np.sqrt(px**2 + py**2)
    ok = (m > 8.6) & (m < 11.4) & (c.a.charge * c.b.charge < 0) & (pt > 8)
    best = ak.argmax(ak.where(ok, pt, -1.0), axis=1, keepdims=True); has = ak.any(ok, axis=1)
    cb = c[best][has]; ah = a[has]
    o = {'m': ak.flatten(m[best][has]), 'pt': ak.flatten(pt[best][has]), 'y': ak.flatten((0.5 * np.log((e + pz) / (e - pz)))[best][has]),
         'ueta': ak.flatten(np.arcsinh(pz / pt)[best][has]), 'uphi': ak.flatten(np.arctan2(py, px)[best][has])}
    for k in MU + ['idx']:
        o['mu1_' + k] = ak.flatten(cb.a[k]); o['mu2_' + k] = ak.flatten(cb.b[k])
    for k in ['PV_ndof', 'PV_npvs', 'HLT_Dimuon8_Upsilon_Barrel', 'HLT_Dimuon13_Upsilon', 'run', 'luminosityBlock', 'event']: o[k] = ah[k]
    pid = abs(ah.PFCands_pdgId); keep = ((pid == 211) | (pid == 11) | (pid == 13) | ((ah.PFCands_pt > 0.5) & ((pid == 22) | (pid == 130)))) & (abs(ah.PFCands_eta) < 3.0)
    for k in PF: o['pf_' + k] = ah['PFCands_' + k][keep]
    if len(ah): ak.to_parquet(ak.zip(o, depth_limit=1), p)
    open(p + '.done', 'w').write(json.dumps({'n_read': n, 'n_kept': len(ah)}))
    print(a0, n, len(ah), round(time.time() - t0, 1), flush=True)
print('done')
