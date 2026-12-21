"""Chunk-resumable Charmonium re-skim (jets + track-jets). usage: skim_psi2.py <worker> <nworkers>
Writes cache/multidiff_psi/<dataset>/<filehash>_<start>.parquet (+ .done with counts) per 100k-event chunk, so a broken link loses one chunk only."""
import sys, os, json, time, hashlib, numpy as np, awkward as ak, uproot
sys.path.insert(0, '/path/to/project/lib')
import cmsod
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'skim_psi.py')).read()
exec(src.split('jobs = []')[0].replace("w, nw = int(sys.argv[1]), int(sys.argv[2])", ""))     # TRIG, MU, EV, JAG, BR, select
w, nw = int(sys.argv[1]), int(sys.argv[2]); STEP = 100000
jobs = []
fg, fh = cmsod.files('Charmonium_Run2016G'), cmsod.files('Charmonium_Run2016H')
for i in range(max(len(fg), len(fh))):
    if i < len(fh): jobs.append(('Charmonium_Run2016H', fh[i]))
    if i < len(fg): jobs.append(('Charmonium_Run2016G', fg[i]))
want = sorted(set(BR) | {'run', 'luminosityBlock', 'event'})
def opn(u):
    for i in range(20):
        try: return uproot.open(u, timeout=300)['Events']
        except Exception as e: print('open retry', i, repr(e)[:80], flush=True); time.sleep(10)
    raise RuntimeError('open failed')
for i, (ds, u) in enumerate(jobs):
    if i % nw != w: continue
    out = os.path.join(cmsod.CACHE, 'multidiff_psi', ds); os.makedirs(out, exist_ok=True); h = hashlib.md5(u.encode()).hexdigest()[:12]
    t = opn(u); n = t.num_entries
    for a0 in range(0, n, STEP):
        p = f'{out}/{h}_{a0:08d}.parquet'
        if os.path.exists(p + '.done'): continue
        t0 = time.time(); arr = None
        for k in range(12):
            try: arr = t.arrays(want, entry_start=a0, entry_stop=min(a0 + STEP, n)); break
            except Exception as e:
                print('retry', k, repr(e)[:80], flush=True); time.sleep(10); t = opn(u)
        if arr is None: print('giving up chunk', p, flush=True); continue
        nr = len(arr); arr = arr[cmsod.lumi_mask(arr['run'], arr['luminosityBlock'])]; ng = len(arr)
        arr = arr[ak.to_numpy(arr['HLT_Dimuon13_PsiPrime']) | ak.to_numpy(arr['HLT_Dimuon20_Jpsi'])]
        s = select(arr)
        if len(s): ak.to_parquet(s, p)
        json.dump({'file': u, 'start': a0, 'n_read': nr, 'n_golden': ng, 'n_kept': len(s)}, open(p + '.done', 'w'))
        print(i, ds, a0, nr, len(s), round(time.time() - t0, 1), flush=True)
print('done')
