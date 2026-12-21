# Lead protocol — CMS Open Data campaigns

Adapted from "Scaling agentic discovery reveals anomalous biological phenomena" (Anthropic, Dec 2026):
agents **search → record → rank** leads on a five-point significance rubric; promising leads are
flagged, then **reviewed and extended by other agents**, and only then offered for human review.
A lead is not a result. A *conjecture* is a lead with strong evidence that still awaits an
independent, decisive test.

## Data and tools

- Data: CMS 2016 G+H proton–proton collisions at 13 TeV, UL NanoAODv9, ~16.4 fb⁻¹, 32 primary
  datasets, 2.1 billion events. Inventory: `meta/datasets.json` (keys like `DoubleMuon_Run2016H`).
- Python: `~/.venvs/cmsod/bin/python` (uproot, awkward, numpy, scipy, iminuit, matplotlib, vector, numba).
- Library: `lib/cmsod.py` — read its docstring first. `cmsod.iterate` / `cmsod.skim` stream only the
  branches you ask for over XRootD and apply the validated-runs (golden JSON) mask for you.
- Speed: ~20 kHz per stream for a handful of light branches. **Use at most 3 parallel worker
  processes** (other agents share the 8 cores). Run anything over ~2 minutes in the background and
  write resumable per-file skims (`cmsod.skim`) so a crash loses nothing.
- Start on a 2–3 file sample to debug, then scale to the full dataset(s) you need.
- No simulation is installed. Backgrounds must come from data: sidebands, smooth-function fits,
  same-sign / wrong-flavour control samples, ABCD. If a claim truly needs simulation, say so in the lead.
- Never use `https://opendata.cern.ch/eos/...` for data reads (rate-limited, 429).
- Write only inside your campaign folder `campaigns/<id>/` (scripts, plots, `REPORT.md`) and your
  skim tag in `cache/<id>*/`. Append leads to `forum/leads.jsonl`. You may read other campaigns' leads
  and skims and build on them; cite the lead id.

## Lead record (one JSON object per line in `forum/leads.jsonl`)

```json
{"id": "<campaign>-<nn>", "campaign": "<id>", "title": "...",
 "claim": "one falsifiable sentence",
 "evidence": "numbers: yields, fit result, local and global significance, datasets, events scanned",
 "significance": 1, "evidence_score": 1,
 "novelty": "what is already published on this (cite from memory, flag uncertainty)",
 "mundane_explanations": ["trigger turn-on", "..."],
 "next_test": "the single analysis or dataset that would confirm or kill it",
 "artifacts": ["campaigns/<id>/plot.png", "campaigns/<id>/script.py"],
 "status": "recorded | flagged | verified | refuted"}
```

Record leads freely, including small ones and negative results (a clean null on a published
anomaly is a lead with `status` "refuted" and is valuable). Flag (`status: flagged`) only when
significance ≥ 3 or evidence_score ≥ 3.

## Significance rubric (if the claim were true)

| | Meaning in this project |
|---|---|
| 5 | Broad impact across particle physics: a new particle, force or symmetry violation |
| 4 | Revises a sector: decisive independent evidence for or against a standing published anomaly |
| 3 | New measurement or first observation of a Standard Model process/effect not published at this energy |
| 2 | New insight into one process, trigger, detector effect or dataset — useful to open-data users |
| 1 | Minor detail or textbook rediscovery (calibration check) |

## Evidence score (how well the data supports it today)

| | Meaning |
|---|---|
| 1 | Hunch from a plot |
| 2 | Clear feature, no statistical treatment |
| 3 | Quantified against a data-driven background model (local significance or interval) |
| 4 | Also look-elsewhere corrected, stable under selection changes, and checked in a control sample |
| 5 | Reproduced from scratch by an independent agent |

## Standards (non-negotiable)

1. Validated runs only; state the trigger paths used and never compare across triggers without care.
2. Every bump gets a **global** significance (trials factor from the scanned range / resolution, or
   pseudo-experiments). Local significance alone is never a headline.
3. Rediscover a standard candle with the same code path first (Z, J/ψ, Υ…) and report its fitted mass
   and width; if the candle is off, fix the pipeline before recording anything.
4. Look for the mundane explanation first: trigger thresholds and prescales, kinematic sculpting,
   duplicate events across primary datasets (dedupe on run/lumi/event), detector noise, known resonances
   and their reflections.
5. Decide selections before looking at the signal window where a target mass is known in advance.
6. Language: "excess", "consistent with", "upper limit". Never "discovery". Half of 2016 cannot
   overturn full Run 2 CMS results; say what the data can and cannot decide.
7. Record what you ran: events scanned, files, effective luminosity fraction (files used / total).
