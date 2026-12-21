"""Verifier raw skim (lead02 verify). Own selection, independent of tester code.
usage: vskim.py worker_index n_workers"""
import sys, os, numpy as np, awkward as ak
sys.path.insert(0, '/path/to/project/lib')
import cmsod
w, nw = int(sys.argv[1]), int(sys.argv[2])
prior = {('MuOnia_Run2016G', 5), ('MuOnia_Run2016G', 11), ('MuOnia_Run2016H', 7), ('MuOnia_Run2016H', 13),
         ('MuOnia_Run2016H', 17), ('MuOnia_Run2016H', 21)}
first = [('MuOnia_Run2016G', i) for i in (13, 14, 9, 2)] + [('MuOnia_Run2016H', i) for i in (16, 2, 12, 18, 19)]
rest = [(d, i) for d, n in (('MuOnia_Run2016G', 16), ('MuOnia_Run2016H', 22)) for i in range(n)
        if (d, i) not in first and (d, i) not in prior]
order = first + rest + sorted(prior)
mine = order[w::nw]
MU = ['pt', 'eta', 'phi', 'charge', 'softId', 'dz', 'dxy', 'ptErr', 'pfRelIso03_chg', 'pfRelIso03_all', 'pfRelIso04_all',
      'miniPFRelIso_chg', 'miniPFRelIso_all', 'tkRelIso', 'jetRelIso', 'jetIdx', 'fsrPhotonIdx', 'nTrackerLayers']
LE = ['pt', 'eta', 'phi', 'charge', 'convVtxRadius', 'convVeto', 'ID', 'dz', 'dxy', 'lostHits']
FS = ['pt', 'eta', 'phi', 'muonIdx']
EV = ['PV_ndof', 'PV_npvs', 'PV_npvsGood', 'PV_z', 'nElectron', 'nPhoton', 'nSV', 'nIsoTrack']
TR = ['HLT_Dimuon8_Upsilon_Barrel', 'HLT_Dimuon13_Upsilon']
branches = ['Muon_' + x for x in MU] + ['LowPtElectron_' + x for x in LE] + ['FsrPhoton_' + x for x in FS] + EV
MMU = 0.105658

def select(a):
    mu = ak.zip({k: a['Muon_' + k] for k in MU})
    mu = mu[mu.softId & (mu.pt > 3.0) & (abs(mu.eta) < 2.4)]
    pr = ak.combinations(mu, 2, fields=['a', 'b'])
    a1, b1 = pr.a, pr.b
    px = a1.pt * np.cos(a1.phi) + b1.pt * np.cos(b1.phi)
    py = a1.pt * np.sin(a1.phi) + b1.pt * np.sin(b1.phi)
    pz = a1.pt * np.sinh(a1.eta) + b1.pt * np.sinh(b1.eta)
    e = np.sqrt((a1.pt * np.cosh(a1.eta)) ** 2 + MMU ** 2) + np.sqrt((b1.pt * np.cosh(b1.eta)) ** 2 + MMU ** 2)
    m = np.sqrt(np.maximum(e ** 2 - px ** 2 - py ** 2 - pz ** 2, 0))
    pt = np.sqrt(px ** 2 + py ** 2)
    y = 0.5 * np.log((e + pz) / (e - pz))
    ok = (a1.charge * b1.charge < 0) & (m > 8.5) & (m < 11.5)
    npair = ak.sum(ok, axis=1)
    ptm = ak.where(ok, pt, -1.0)
    best = ak.argmax(ptm, axis=1, keepdims=True)
    ev = npair > 0
    out = {}
    def pick(x):
        return ak.to_numpy(ak.flatten(x[best][ev]))
    out['m'] = pick(m).astype('f4'); out['pt'] = pick(pt).astype('f4'); out['y'] = pick(y).astype('f4')
    out['npair'] = ak.to_numpy(npair[ev]).astype('i1')
    lead = a1.pt >= b1.pt
    for k in MU:
        x1 = ak.where(lead, a1[k], b1[k]); x2 = ak.where(lead, b1[k], a1[k])
        out['mu1_' + k] = pick(x1); out['mu2_' + k] = pick(x2)
    for k in EV + TR + ['run', 'luminosityBlock', 'event']:
        out[k] = ak.to_numpy(a[k][ev])
    res = ak.Array(out)
    for k in LE:
        res = ak.with_field(res, a['LowPtElectron_' + k][ev], 'le_' + k)
    for k in FS:
        res = ak.with_field(res, a['FsrPhoton_' + k][ev], 'fsr_' + k)
    return res

for d, i in mine:
    url = cmsod.files(d)[i]
    cmsod.skim('lead02_verify', d, branches, select, triggers=TR, file_list=[url], step=300000)
    print('done', d, i, flush=True)
