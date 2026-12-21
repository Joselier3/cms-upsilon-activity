"""Shared helpers for the CMS Open Data leads project (2016 G+H UL NanoAODv9, 13 TeV).

Usage (always run with ~/.venvs/cmsod/bin/python, and sys.path.insert(0, '<project>/lib')):

    import cmsod
    cmsod.datasets()                       # {name: {recid, events, bytes, files:[{url,size}]}}
    for arrays, meta in cmsod.iterate("DoubleMuon_Run2016H", ["Muon_pt", "Muon_eta", ...],
                                      triggers=["HLT_Mu17_TrkIsoVVL_Mu8_TrkIsoVVL_DZ"],
                                      max_files=3):
        ...                                # arrays: awkward Array, golden-JSON already applied

    cmsod.skim(...)                        # resumable per-file skims to parquet in cache/

Data is streamed over XRootD (root://eospublic.cern.ch); only requested branches are downloaded.
Do NOT use the https://opendata.cern.ch/eos/... URLs for range reads: the portal answers 429.
Measured speed: ~18 kHz per stream for ~6 light branches (jets/many branches are slower).
"""
import json, os, time, hashlib
import numpy as np
import awkward as ak
import uproot

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
META = os.path.join(ROOT, "meta")
CACHE = os.path.join(ROOT, "cache")

_ds = None
_golden = None


def datasets():
    global _ds
    if _ds is None:
        _ds = json.load(open(os.path.join(META, "datasets.json")))
    return _ds


def files(dataset, max_files=None, offset=0, stride=1):
    """File URLs for a dataset. Use stride/offset to take a spread-out sample."""
    fs = [f["url"].replace("https://opendata.cern.ch/", "root://eospublic.cern.ch//")
          for f in datasets()[dataset]["files"]][offset::stride]
    return fs[:max_files] if max_files else fs


def golden():
    global _golden
    if _golden is None:
        raw = json.load(open(os.path.join(META, "golden2016.json")))
        _golden = {int(r): np.array(v, dtype=np.int64) for r, v in raw.items()}
    return _golden


def lumi_mask(run, lumi):
    """Boolean mask: event is in a validated (golden JSON) luminosity section."""
    run = np.asarray(run)
    lumi = np.asarray(lumi)
    mask = np.zeros(len(run), dtype=bool)
    g = golden()
    for r in np.unique(run):
        rng = g.get(int(r))
        if rng is None:
            continue
        sel = run == r
        l = lumi[sel]
        ok = np.zeros(len(l), dtype=bool)
        for lo, hi in rng:
            ok |= (l >= lo) & (l <= hi)
        mask[sel] = ok
    return mask


def open_events(url, retries=6):
    last = None
    for i in range(retries):
        try:
            return uproot.open(url, timeout=120)["Events"]
        except Exception as e:  # network hiccups on the portal are common
            last = e
            time.sleep(5 + 10 * i)
    raise last


def branch_names(dataset, pattern=None):
    """List branch names of the first file (filter with a substring)."""
    t = open_events(files(dataset, 1)[0])
    ks = list(t.keys())
    return [k for k in ks if pattern in k] if pattern else ks


def iterate(dataset, branches, triggers=None, max_files=None, offset=0, stride=1,
            step=400000, apply_golden=True, file_list=None):
    """Yield (arrays, meta) chunks. run/luminosityBlock/event are always included.

    triggers: list of HLT_* branch names; events passing ANY are kept (missing ones are skipped).
    meta: dict(file=url, n_read=events read in chunk before any selection, n_golden=...).
    """
    fl = file_list if file_list is not None else files(dataset, max_files, offset, stride)
    for url in fl:
        t = open_events(url)
        have = set(t.keys())
        trig = [x for x in (triggers or []) if x in have]
        want = sorted(set(branches) | {"run", "luminosityBlock", "event"} | set(trig))
        want = [b for b in want if b in have]
        for i in range(6):
            try:
                for arr in t.iterate(want, step_size=step):
                    n_read = len(arr)
                    if apply_golden:
                        arr = arr[lumi_mask(arr["run"], arr["luminosityBlock"])]
                    n_g = len(arr)
                    if triggers:
                        if not trig:
                            arr = arr[:0]
                        else:
                            m = np.zeros(len(arr), dtype=bool)
                            for x in trig:
                                m |= ak.to_numpy(arr[x])
                            arr = arr[m]
                    yield arr, {"file": url, "n_read": n_read, "n_golden": n_g}
                break
            except Exception:
                if i == 5:
                    raise
                time.sleep(10 + 10 * i)
                t = open_events(url)


def skim(tag, dataset, branches, select, triggers=None, file_list=None, **kw):
    """Resumable skim. `select(arrays) -> awkward Array or dict of numpy arrays` runs per chunk.

    Each input file is written to cache/<tag>/<dataset>/<hash>.parquet plus a .json with counts,
    so a re-run skips finished files. Returns list of parquet paths.
    """
    out_dir = os.path.join(CACHE, tag, dataset)
    os.makedirs(out_dir, exist_ok=True)
    fl = file_list if file_list is not None else files(dataset, kw.pop("max_files", None),
                                                       kw.pop("offset", 0), kw.pop("stride", 1))
    paths = []
    for url in fl:
        h = hashlib.md5(url.encode()).hexdigest()[:12]
        p = os.path.join(out_dir, h + ".parquet")
        paths.append(p)
        if os.path.exists(p + ".json"):
            continue
        parts, n_read, n_gold = [], 0, 0
        for arr, meta in iterate(dataset, branches, triggers=triggers, file_list=[url], **kw):
            n_read += meta["n_read"]
            n_gold += meta["n_golden"]
            s = select(arr)
            if isinstance(s, dict):
                s = ak.Array(s)
            if len(s):
                parts.append(s)
        if parts:
            ak.to_parquet(ak.concatenate(parts), p)
        json.dump({"file": url, "n_read": n_read, "n_golden": n_gold,
                   "n_kept": int(sum(len(x) for x in parts))}, open(p + ".json", "w"))
    return [p for p in paths if os.path.exists(p)]


def skim_counts(tag, dataset):
    d = os.path.join(CACHE, tag, dataset)
    tot = {"files": 0, "n_read": 0, "n_golden": 0, "n_kept": 0}
    if not os.path.isdir(d):
        return tot
    for f in os.listdir(d):
        if f.endswith(".json"):
            j = json.load(open(os.path.join(d, f)))
            tot["files"] += 1
            for k in ("n_read", "n_golden", "n_kept"):
                tot[k] += j[k]
    return tot
