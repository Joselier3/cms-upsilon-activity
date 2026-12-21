"""Skim NanoAODSIM samples (events with >=2 loose muons). usage: mc_skim.py <recid> [max_events]"""
import sys, os, json, hashlib, time, numpy as np, awkward as ak, uproot
rec = sys.argv[1]; maxev = int(sys.argv[2]) if len(sys.argv) > 2 else 10**9
fl = json.load(open('meta/filelists.json'))[rec]['files']
out = f'../../cache/lead02_mc/{rec}'; os.makedirs(out, exist_ok=True)
BR = ['Muon_pt', 'Muon_eta', 'Muon_phi', 'Muon_charge', 'Muon_softId', 'Muon_looseId', 'Muon_dz', 'Muon_pfRelIso03_chg', 'Muon_pfRelIso03_all',
      'Muon_miniPFRelIso_chg', 'Muon_miniPFRelIso_all', 'Muon_pfRelIso04_all', 'Muon_tkRelIso', 'Muon_genPartIdx', 'Muon_ptErr', 'Muon_jetIdx',
      'GenPart_pt', 'GenPart_eta', 'GenPart_phi', 'GenPart_pdgId', 'GenPart_status', 'GenPart_genPartIdxMother', 'GenPart_statusFlags', 'GenPart_mass',
      'PV_ndof', 'PV_npvs', 'Pileup_nTrueInt', 'HLT_Dimuon8_Upsilon_Barrel', 'HLT_Dimuon13_Upsilon', 'nIsoTrack',
      'IsoTrack_pt', 'IsoTrack_eta', 'IsoTrack_phi', 'IsoTrack_fromPV', 'IsoTrack_pdgId', 'event']
ntot = 0
for url, size in sorted(fl, key=lambda x: -x[1]):
    if ntot >= maxev: break
    p = os.path.join(out, hashlib.md5(url.encode()).hexdigest()[:12] + '.parquet')
    if os.path.exists(p + '.json'):
        ntot += json.load(open(p + '.json'))['n_read']; continue
    for i in range(6):
        try:
            t = uproot.open(url, timeout=300)['Events']
            have = set(t.keys()); want = [b for b in BR if b in have]
            parts = []; n = 0
            for a in t.iterate(want, step_size=20000):
                n += len(a)
                parts.append(a[ak.sum(a.Muon_looseId & (a.Muon_pt > 3), axis=1) >= 2])
                print(rec, url[-20:], n, flush=True)
                if ntot + n >= maxev: break
            break
        except Exception as e:
            print('retry', i, repr(e)[:200], flush=True); time.sleep(10 + 10 * i)
    else:
        continue
    ak.to_parquet(ak.concatenate(parts), p); json.dump({'file': url, 'n_read': n, 'n_kept': int(sum(len(x) for x in parts))}, open(p + '.json', 'w'))
    ntot += n
print('done', rec, ntot)
