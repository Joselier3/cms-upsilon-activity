"""Reduce the chunked Charmonium re-skim (cache/multidiff_psi) -> psi_md.npz with topology ingredients."""
import glob, json, numpy as np, awkward as ak
from topo import ingredients
acc = {}; cnt = dict(chunks=0, n_read=0, n_golden=0, n_kept=0, files=set())
def add(k, v, t=None): acc.setdefault(k, []).append(np.asarray(v) if t is None else np.asarray(v).astype(t))
for ds in ['Charmonium_Run2016G', 'Charmonium_Run2016H']:
    for dn in sorted(glob.glob(f'../../cache/multidiff_psi/{ds}/*.done')):
        j = json.load(open(dn)); cnt['chunks'] += 1; cnt['files'].add(j['file'])
        for k in ('n_read', 'n_golden', 'n_kept'): cnt[k] += j[k]
        f = dn[:-5]
        if j['n_kept'] == 0: continue
        a = ak.from_parquet(f)
        a = a[(a.pt > 21) & (abs(a.y) < 1.2) & a.mu1_softId & a.mu2_softId & (abs(a.mu1_dz) < 0.1) & (abs(a.mu2_dz) < 0.1)]
        for k in ['m', 'pt', 'y', 'phi', 'PV_ndof', 'SoftActivityJetHT']: add(k, a[k], np.float32)
        for k in ['PV_npvs', 'nJet']: add(k, a[k], np.int16)
        add('run', a.run, np.int32); add('event', a.event, np.int64); add('isH', np.full(len(a), 'Run2016H' in ds), bool)
        add('tJ', a.HLT_Dimuon20_Jpsi, bool); add('tP', a.HLT_Dimuon13_PsiPrime, bool)
        s1 = abs(ak.to_numpy(a.mu1_dxy)) / np.maximum(ak.to_numpy(a.mu1_dxyErr), 1e-5); s2 = abs(ak.to_numpy(a.mu2_dxy)) / np.maximum(ak.to_numpy(a.mu2_dxyErr), 1e-5)
        add('dxysmax', np.maximum(s1, s2), np.float32)
        add('drmm', np.sqrt((a.mu1_eta - a.mu2_eta)**2 + ((a.mu1_phi - a.mu2_phi + np.pi) % (2 * np.pi) - np.pi)**2), np.float32)
        o = ingredients(a.SoftActivityJet_pt, a.SoftActivityJet_eta, a.SoftActivityJet_phi, a.Jet_pt, a.Jet_eta, a.Jet_phi, a.mu1_eta, a.mu1_phi, a.mu2_eta, a.mu2_phi, a.phi)
        for k, v in o.items(): add(k, v)
cnt['files'] = len(cnt['files']); print(cnt, sum(len(x) for x in acc['m']))
np.savez('psi_md.npz', **{k: np.concatenate(v) for k, v in acc.items()}); json.dump(cnt, open('psi_md.counts.json', 'w'))
