# Verifier verdict — lead quarkonia-02b (retest of quarkonia-02), 2026-12-20

**Verdict: the tester's outcome "survives" is justified.** Every number I re-derived reproduces, including from
raw files I skimmed myself, and I found no mundane mechanism that produces the effect. It survives as an
*observation*; its cause is not identified, and the dissociation reading is not established.

All code is mine (`vskim.py`, `vfit.py`, `a0.py`–`a7.py`, `vplots.py`); the tester's scripts were not read.
REPORT.md was used for the selection only. Double ratios are (yield ratio with nearby activity) / (without),
at fixed `PV_ndof` and Υ pT (8 × 8 cells), statistical errors.

![summary](verify_lead02.png)

## What I ran

- **Own raw skim**: MuOnia Run2016G files 0, 1, 2, 3, 4, 6, 8, 9, 13, 14 and Run2016H files 2, 12, 16, 18, 19
  (15 of 38 files, 27.6M events read, 27.4M in validated runs, 38% of G+H; none of the six files the previous
  verifier used). Triggers `HLT_Dimuon8_Upsilon_Barrel` (barrel sample) and `HLT_Dimuon13_Upsilon` (forward sample).
  Own pair selection: soft-ID muons pT > 3 GeV, opposite charge, highest-pT pair with 8.5 < m < 11.5.
- **Cache validation**: 99.95% of the `cache/quarkonia_v1` rows in my luminosity sections are in my raw selection,
  masses agree (0.07% differ by more than 1 MeV, a different pair choice), isolation flag agrees in 99.997%,
  `PV_ndof` identical, no duplicated events.
- **Candle**: Υ(1S) at 9.4487 GeV (raw) / 9.4488 GeV (cache), core width 55 MeV, 4.51M fitted Υ(1S) in the cache;
  forward sample 9.440 GeV, 102 MeV.
- Fit: binned Poisson likelihood, Gaussian + Crystal Ball per state, exponential-quadratic background,
  width scale and mass scale free per fit.

## Numbers the conclusion rests on

| Quantity (Υ(3S)/Υ(2S) unless stated) | Tester | Verifier |
|---|---|---|
| Nominal, cache 38 files | 0.9565 ± 0.0041 | 0.9574 ± 0.0036; Υ(3S)/Υ(1S) 0.9448 ± 0.0032; Υ(2S)/Υ(1S) 0.9858 ± 0.0026 |
| **Nominal, own raw skim, 15 files** | not done | **0.9565 ± 0.0059** (−7.4σ); 0.9395 ± 0.0053; 0.9814 ± 0.0042 |
| Random splits (closure) | 0.9990 ± 0.0042 | 10 random 76/24 splits: mean 1.0002, spread 0.0033 |
| Forward, Dimuon13, 1.2 < \|y\| < 2.4, pT 13–40 | 0.944 ± 0.007 | cache 0.941 ± 0.007; **own raw 0.940 ± 0.012**; Υ(2S)/Υ(1S) 1.002 ± 0.005 |
| Rotated cones, track-jets, R = 0.4 / 0.6 | 0.9988 ± 0.0050 / 1.0003 ± 0.0043 | 0.9985 ± 0.0044 / 1.0001 ± 0.0037 |
| Leading / trailing cone only | 0.952 ± 0.005 / 0.979 ± 0.005 | 0.952 ± 0.005 / 0.979 ± 0.005 |
| Dose (0–0.75, 0.75–1.5, 1.5–3, 3–6 GeV) | 0.973, 0.964, 0.949, 0.924 | 0.972, 0.964, 0.950, 0.920 |
| pT 8–11.5, 11.5–18, 18–28 | 0.953, 0.967, 0.942 | 0.954, 0.969, 0.943 |
| Neutral only, no charged activity | 0.987 ± 0.006; Υ(2S)/Υ(1S) 0.975 ± 0.004 | 0.987 ± 0.005; 0.974 ± 0.004 |
| Mini-isolation | 0.959 ± 0.005 | 0.959 ± 0.004 |
| Cubic background; fixed width | 0.9554 | 0.9563; 0.9578 |

## Attacks on "survives" — what I looked for and did not find

1. **Fit or background-shape artefact.** New method with no background model per category: subtract the
   iso = 0 spectrum, scaled per cell to the Υ(1S) yield, from the iso > 0 spectrum, sum the cells, and describe
   the result with a plain polynomial plus the three peak shapes (linear least squares, χ² 225/252). The
   remainder is a peak-shaped dip at the Υ(3S) mass (panel a): Υ(3S)/Υ(2S) = 0.957, Υ(3S)/Υ(1S) = 0.949,
   Υ(2S)/Υ(1S) = 0.992, the same for polynomial degree 3, 4, 5. A smooth background mismodelling cannot make
   a 70 MeV wide dip.
2. **A nearby track degrading the muon** (momentum, ID, vertex). Raw-file test the tester could not do:
   tracks within 0.3 of a muon that the PF isolation does not count (track isolation > 0 while PF charged = 0,
   22% of the isolated events; their rate grows from 13% to 32% with pileup, so they are mostly pileup tracks)
   leave the ratios unchanged: 0.998 ± 0.012, Υ(3S)/Υ(1S) 1.002 ± 0.010. The muon momentum-error estimate is
   the same in both categories (0.742% vs 0.743%). So it is particles from the Υ vertex that matter, not the
   presence of a track next to the muon.
3. **Dependence on the PF variable.** Track isolation (`Muon_tkRelIso`, never used before) gives
   0.958 ± 0.006 in the barrel and 0.939 ± 0.012 forward. It agrees with the PF flag in 93% of events, so this
   is a consistency check, not independent evidence.
4. **Kinematic or trigger sculpting.** Any effect that varies smoothly with the Υ mass must move Υ(2S)/Υ(1S)
   about 1.7 times more than Υ(3S)/Υ(2S) (mass gaps 0.56 and 0.33 GeV). Observed: −1.4% against −4.3% in the
   barrel, +0.2 ± 0.5% against −5.9% forward. A mass-smooth effect can account for at most about 0.8 of the
   4.3 points. Neither trigger has an isolation requirement.
5. **Hidden multiplicity.** Rotated-cone control reproduced. Caution: it only works after removing the
   track-jets that contain the muons; without that step the other muon falls into the rotated cone and the
   "control" gives 1.034 ± 0.004 (Υ(2S)/Υ(1S) 1.065), a pure kinematic artefact.
6. **Photon conversions from χb feed-down** counted as charged hadrons. Disfavoured: the neutral component has
   the opposite state ordering (Υ(1S) most affected) and a smaller size; removing the 1.7% of events with a
   low-pT electron candidate near a muon leaves 0.956 ± 0.006. The electron-tagged sample itself has no power
   (± 0.3).
7. **Trials.** The nominal split was fixed by the first explorer; the raw-file and forward reproductions are on
   disjoint events. No trials concern.

## What I add or correct

- **Constant offset is better supported than the tester states.** Across the eight `PV_ndof` bins the effect
  weakens from 0.944 ± 0.008 to 0.964 ± 0.018 (Υ(3S)/Υ(1S): 0.929 to 0.972). A constant offset fits
  (χ² 4.3/7 and 6.2/7); an offset proportional to the local density does not (21.2/7 and 39.8/7). My density
  proxy includes background events, so my offsets (0.029 and 0.038) are larger than the tester's 0.024 and
  0.031; the model preference does not depend on that.
- **The effect follows the muon rank, not the distance to the Υ axis** (panel d). Leading muon: 0.949 ± 0.007,
  0.958 ± 0.007, 0.948 ± 0.021 for ΔR(μ, Υ) < 0.45, 0.45–0.8, > 0.8; trailing muon: 0.964 ± 0.034,
  0.987 ± 0.007, 0.977 ± 0.006. The leading-muon cone also holds more vertex hadrons for all states
  (P = 0.495 against 0.415; 0.46 against 0.42 at equal muon |η| in the Υ(1S) window). This is what particles
  moving with the Υ give once a laboratory pT threshold is applied: only those emitted into the forward decay
  hemisphere pass it. The state difference is then roughly a fifth of the Υ-correlated activity.
- **Υ(2S)/Υ(1S) is not understood.** It is +4.4 ± 1.0% when the non-isolated muon is within 0.3 of the Υ axis
  and −0.5% beyond 0.45; forward it is +0.2 ± 0.5%. Transition pions predict a negative value that grows
  with pT. The claim should not lean on any Υ(2S)/Υ(1S) number.
- The isolation counts hadrons below 0.5 GeV too (1% of non-zero sums are under 0.22 GeV, 10% under 0.51).
- The sign flips above 6 GeV of nearby charged pT (1.04 ± 0.03, Υ(2S)/Υ(1S) 1.16 ± 0.02): jet kinematics take over.
  The claim holds for soft activity only.

## Limits of this verification

- Same dataset (MuOnia 2016G+H), same NanoAOD isolation family. The forward sample is statistically
  independent, not systematically independent. No other primary dataset and no other year was read.
- No inclusive Υ(nS) simulation exists on the portal, so a state-dependent accompaniment in standard
  generators cannot be ruled in or out. I did not re-run the tester's Z → Υγ simulation check, the
  PF-candidate slice, the background-injection closure or the pion toy.
- Raw skim stopped at 15 of 38 files for time (link at about 1.7 MB/s).

## Novelty

The CMS 7 TeV study (JHEP 11 (2020) 001) did, as far as I recall, split by the number of particles in a cone
around the Υ and by isolation, and reported no clear dependence at a precision of several percent (about 70%
sure of this). A 4% state-dependent difference at fixed multiplicity is below that sensitivity, so I think it
is unpublished at this precision (about 60% sure). I am not aware of a measurement of a constant,
multiplicity-independent deficit of hadrons around Υ(3S) (about 55% sure). "No published measurement"
should read "none known to the agents; not checked against the literature".

## Scores

Significance 3 (unchanged). Evidence 5 for the observation (reproduced from raw files by an independent agent);
the interpretation stays open.

## Run notes

- Three XRootD skim workers, stopped by me after 15 files. For a few minutes a fourth, local-only process
  (cache reduction or a fit) ran beside them, which is one over the protocol limit.
- Skim: `cache/lead02_verify/` (0.9 GB). Results: `a1.json`, `a2.json`, `a2fw.json`, `a4.json`, `a4b.json`,
  `a5.json`, `a6.json`. The entries `rot04`/`rot06` in `a1.json` are the uncleaned rotated-cone version
  described in point 5 and must not be used; the valid ones are in `a2.json`.
- `cache_red.npz` (8 GB, all-rapidity reduction used by `a2fw.py`) was deleted to save disk; `vreduce_cache.py` regenerates it in 3 minutes.
