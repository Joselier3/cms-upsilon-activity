# Lead quarkonia-02 retest: is the Υ(3S) "more isolated" than the Υ(2S)?

**Judgment: survives** as an observation. No mundane explanation I could test accounts for it. The
dissociation-by-nearby-particles reading is only partly coherent with the data and is not established.

CMS Open Data, MuOnia Run2016G+H, UL NanoAODv9, validated runs. All numbers are double ratios
(yield ratio with nearby activity) / (yield ratio without), measured at fixed `PV_ndof` and fixed
Υ pT, uncertainties statistical.

## Nominal definition (stated before scanning variants)

- Sample: `HLT_Dimuon8_Upsilon_Barrel`, |y| < 1.2, 8 < pT < 28 GeV, both muons soft-ID and |dz| < 0.1 cm,
  8.7 < m < 11.3 GeV: 14.01M dimuons from `cache/quarkonia_v1` (38/38 files, 100% of G+H).
- Split: `iso` = Σ over both muons of `Muon_pfRelIso03_chg × pT`; category A `iso = 0`, category B `iso > 0`
  (no upper cut; P(B) = 75.6%).
- 64 cells (8 `PV_ndof` quantiles × 8 pT bins), one three-peak fit per cell and category (shape fixed from
  the inclusive fit, exponential-quadratic background), relative-error weighted mean over cells.
- Candle: Υ(1S) at 9.4495 GeV (scale 0.9988), core width 62.3 MeV, 4.57M fitted Υ(1S).

| Ratio | Nominal double ratio | Deviation |
|---|---|---|
| Υ(3S)/Υ(2S) | 0.9565 ± 0.0041 | −10.5σ |
| Υ(3S)/Υ(1S) | 0.9448 ± 0.0032 | −17σ |
| Υ(2S)/Υ(1S) | 0.9874 ± 0.0026 | −4.8σ |

Random-halves closure: 0.9990 ± 0.0042. About 95 splits were examined in this retest; the nominal one
was fixed first, and a −10.5σ local deviation stays above 9σ after that trials factor.

![summary](summary_double_ratios.png)

## Table of tests

| # | Test | Result (Υ(3S)/Υ(2S) unless stated) | Supports |
|---|---|---|---|
| 1a | Neutral component only (`pfRelIso03_all − chg`), events with no charged activity | 0.987 ± 0.006; Υ(2S)/Υ(1S) 0.975 ± 0.004 | neutral: different pattern, see below |
| 1b | Charged split inside neutral = 0 / neutral > 0 | 0.959 ± 0.006 / 0.955 ± 0.006 | physics (not tied to neutrals) |
| 1c | Mini-isolation (R = 0.2) charged > 0 vs = 0 | 0.959 ± 0.005 | physics |
| 1d | Annulus only (0.2 < ΔR < 0.3) vs none; inner (R < 0.2) vs none | 0.971 ± 0.005; 0.948 ± 0.005 | physics (spread over the cone) |
| 1e | Jet (pT > 15) not containing a muon within 0.8 of a muon / of the Υ axis | 1.001 ± 0.011 / 0.997 ± 0.018 | neutral |
| 1f | Track-jet 0.4 < ΔR < 0.8 from a muon | 0.987 ± 0.005 (−2.8σ) | physics, weak |
| 1g | Muon inside a jet (`Muon_jetIdx ≥ 0`) | 1.048 ± 0.006; Υ(2S)/Υ(1S) 1.092 ± 0.004 | artefact of that variable (jet pT threshold × muon pT, scales with Δm) |
| 1h | Isolated track (PV) within 0.3 of a muon (1.7% of events) | 1.020 ± 0.024 | no power |
| 2a | Peak position, width, tail per category (free fits) | mass 9.4496 vs 9.4495; σ 63.4 ± 0.3 vs 62.1 ± 0.3 MeV; α 1.55 ± 0.01 vs 1.54 ± 0.01 | no migration |
| 2b | Free shape per fit; shape from A for both; shape from B for both; cubic background | 0.9548; 0.9565; 0.9565; 0.9554 (± 0.004) | physics |
| 2c | Background injection: smooth displaced-dimuon shape added to category A up to 1×, 2×, 4× the B/S of category B | fitted/original 0.9996, 0.9985, 0.9960 | fit is not biased by background level |
| 2d | Background injection with the raw (noisy) template | 0.988 ± 0.008 | consistent with 2c |
| 3a | Sub-bins of \|cos θ_HX\| (4), trailing muon pT (4), max \|η_μ\| (4), ΔR(μμ) (4), \|Δη(μμ)\| (4) | 0.929–0.962 in 17 of 20 bins; 0.899 ± 0.009 at ΔR > 1.6; 0.977 ± 0.014 and 0.982 ± 0.018 in the two lowest-statistics bins | not kinematic |
| 3b | Cone–cone overlap | 0.00% of events have ΔR(μμ) < 0.6; 0.29% < 0.7 | lead quarkonia-05 geometry does not apply |
| 4a | Toy: transition pions inside a muon cone (pion pT > 0.5 GeV), pT 8–11.5 / 11.5–18 / 18–28 | 2S→1S: 4.5% / 18.5% / 53%; 3S→1S: 11% / 24% / 52%; 3S→2S: 0.0% / 0.4% / 23% | feed-down shifts Υ(3S)/Υ(2S) by ≤ 0.4% |
| 4b | Simulation, Z→Υ(nS)γ, P(charged iso > 0) for 1S / 2S / 3S, pT 20–35 | 0.600 / 0.597 / 0.597 (± 0.004); 3S vs 2S odds ratio, pT 20–50: 1.00 ± 0.013 | no mass-dependent isolation response |
| 4c | Simulation, Υ(2S)→Υ(1S)ππ and Υ(3S)→Υ(1S)ππ | leading-minus-trailing cone occupancy 0.11 / 0.19 / 0.25 and 0.09 / 0.11 / 0.17 by pT | pions follow the leading muon, as in the toy |
| 5a | PF candidates: what the isolation counts | charged hadrons, \|dz\| < 0.1–0.2 cm, pT ≳ 0.5 GeV (same zero/non-zero flag in 89% of muons) | definition understood |
| 5b | PF candidates: cones rotated ±90° in φ, Υ(1S) window, background-subtracted | real cones 0.45 (leading), 0.42 (trailing); rotated 0.40; excess 0.05 ± 0.02 and 0.03 ± 0.02 | 10% of in-cone particles are Υ-correlated |
| 5c | PF candidates: state differences | error on Υ(2S)−Υ(3S) mean count ≈ 0.06; effect is 0.024 | no power (needs ≈ 30× more) |
| 5d | PF candidates: hidden multiplicity at fixed `PV_ndof`, iso > 0 vs iso = 0 | all PV charged hadrons outside the cones: 0.996 ± 0.005; rotated cones: 1.13 ± 0.02 | global multiplicity is fixed; same-η density is not |
| 5e | Full-statistics rotated-cone control with NanoAOD track-jets (R = 0.4 / 0.6) | 0.9988 ± 0.0050 / 1.0003 ± 0.0043 | activity 90° away does nothing: effect is local |
| 5f | Nominal split after vetoing track-jets within 0.8 of the muons and in the rotated cones | 0.952 ± 0.007 | physics |
| 6a | `HLT_Dimuon13_Upsilon`, 1.2 < \|y\| < 2.4, pT 13–40 (disjoint events, endcap muons) | 0.944 ± 0.007 (−7.9σ); Υ(2S)/Υ(1S) 0.999 ± 0.005 | independent replication |
| 6b | `HLT_Dimuon13_Upsilon` and not `Dimuon8_Upsilon_Barrel`, \|y\| < 1.2 | 0.969 ± 0.019 | compatible, no power |
| 6c | Run2016G / Run2016H; low / high `PV_npvs` | 0.957 / 0.958; 0.955 / 0.960 (± 0.006) | no pileup or period dependence |
| 7a | Ordering by binding energy | Υ(3S)/Υ(2S) −4.4%, Υ(2S)/Υ(1S) −1.3% | sign yes; Υ(2S)/Υ(1S) is smaller than transition pions alone predict (−0.8 / −2.2 / −4.5% by pT) |
| 7b | Dose (charged pT sum 0–0.75, 0.75–1.5, 1.5–3, 3–6 GeV) | 0.973, 0.964, 0.949, 0.924 (± 0.005–0.010) | physics |
| 7c | Leading-muon cone only / trailing only / both | 0.952 ± 0.005 / 0.979 ± 0.005 / 0.938 ± 0.008 | stronger near the Υ direction |
| 7d | pT ranges 8–11.5, 11.5–18, 18–28 (cone-to-Υ distance 0.69, 0.48, 0.31 for the leading muon) | 0.953 ± 0.008, 0.967 ± 0.006, 0.942 ± 0.008 | does not follow the cone-to-Υ distance |
| 7e | Additive vs density-proportional deficit (see below) | Υ(1S)−Υ(3S): additive χ² 52/63, proportional 75/63. Υ(2S)−Υ(3S): 51/63 vs 55/63 | against a density-driven effect for Υ(3S) vs Υ(1S); undecided for Υ(3S) vs Υ(2S) |

## What the tests say

### It is not a fit, kinematic, trigger or pileup artefact

- The signal shape is the same in both categories and no shape or background choice moves the number
  by more than 0.002.
- Adding a smooth background to the clean category until its background level matches (or is four times)
  that of the non-isolated category changes Υ(3S)/Υ(2S) by −0.04% (−0.4%).
- The effect is present in every bin of every muon-level kinematic variable tried.
- It replicates in disjoint events at 1.2 < |y| < 2.4 recorded by a different trigger: 0.944 ± 0.007.
- Residuals of the summed cell fits show percent-level waves common to both categories (`t2_residuals.png`).

### It is local to the muons, not a hidden multiplicity

- `PV_ndof` fixes the global multiplicity: the number of PV charged hadrons outside the cones is the same
  in both categories (0.996 ± 0.005, PF slice).
- The density in the same η band 90° away is 13 ± 2% higher in non-isolated events. If the ratios followed
  that density with the slope seen versus `PV_ndof` (d ln r / d ln ndof = −0.15 for 3S/2S), it would give 0.982.
- The direct test rules this out: a track-jet in the rotated cones changes Υ(3S)/Υ(2S) by 0.0 ± 0.4%.

### The neutral component shows a different, expected pattern

With no charged activity, neutral energy near the muons lowers Υ(2S)/Υ(1S) by 2.5 ± 0.4% and
Υ(3S)/Υ(2S) by 1.3 ± 0.6%. That ordering (1S most affected) is what radiative feed-down photons from χb
states give. The charged effect has the opposite ordering (3S the odd one out).

### Transition pions explain part of the Υ(1S) numbers, none of Υ(3S)/Υ(2S)

- The isolation counts charged hadrons above about 0.5 GeV. Pions from Υ(3S)→Υ(2S)π⁺π⁻ are too soft:
  1.5% of Υ(2S) × (0%, 0.4%, 23%) gives a shift of at most 0.4% in the highest pT range and nothing below.
- For Υ(1S) (about 9% from ππ transitions) the toy predicts a double ratio falling from −0.8% to −4.5% with
  pT. The data for Υ(2S)/Υ(1S) are −1.5%, −2.1%, +0.6%. So the three-state pattern is not understood at the
  few-percent level, and "Υ(2S)/Υ(1S) is nearly unaffected" is not a clean statement.
- GenPart in the two transition samples does not keep the pions or the parent, so the toy could only be
  checked qualitatively against simulation.

### Additive or proportional?

![additive](t8_additive_vs_multiplicative.png)

Writing μ = ln(1 + N(iso>0)/N(iso=0)) for the Poisson-equivalent mean number of counted particles in the
two cones, μ runs from 0.46 to 2.0 across the `PV_ndof` bins.

| Difference | Constant offset | Proportional to μ | Both free: offset, slope |
|---|---|---|---|
| Υ(2S) − Υ(3S) | 0.024 ± 0.003, χ² 50.8/63 | χ² 55.3/63 | 0.016 ± 0.006, 0.010 ± 0.007 |
| Υ(1S) − Υ(3S) | 0.031 ± 0.002, χ² 52.3/63 | χ² 74.8/63 | 0.025 ± 0.005, 0.007 ± 0.006 |
| Υ(1S) − Υ(2S) | 0.008 ± 0.002, χ² 55.6/63 | χ² 60.3/63 | 0.010 ± 0.004, −0.002 ± 0.005 |

- The Υ(3S) has about 0.024 fewer charged hadrons (pT > 0.5 GeV) in the two muon cones than the Υ(2S), out
  of about 0.9. A constant offset describes it; a deficit proportional to the local density is disfavoured
  by Δχ² = 4.5 against Υ(2S) and by Δχ² = 22 against Υ(1S).
- A constant offset is what particles produced together with the Υ(1S) and Υ(2S) would give. A break-up by
  surrounding particles should grow with their density.

### Coherence of the dissociation reading

| Expectation | Data |
|---|---|
| Ordered by binding energy | Sign yes. Size no: Υ(2S)/Υ(1S) leaves no room for 2S break-up once transition pions are counted |
| Grows with density of nearby particles | Deepens with the charged pT sum, but the offset does not grow with the local density |
| Stronger close to the Υ direction | Leading-muon cone −4.8%, trailing −2.1%; but flat in pT while the cone-to-Υ distance halves |
| Independent of pileup | Yes |
| Local, not global | Yes: nothing in rotated cones, nothing from jets |

## What could not be done

- **No re-skim from raw files.** The link to `eospublic` delivered 0.3–1.2 MB/s today. `Muon_ptErr`,
  `tkRelIso`, `pfRelIso04_all`, `miniPFRelIso_all`, `jetRelIso`, `jetPtRelv2`, third leptons and other
  primary datasets were therefore not tested. All data numbers come from `cache/quarkonia_v1`, which the
  verifier had matched to raw files.
- **PF-candidate sample: 120,000 of 35.3M events** (one file, 0.34%), 17k dimuons. Enough to learn what the
  isolation counts and the underlying-event level, not enough for the state difference.
- **No inclusive Υ(nS)→μμ simulation exists on the portal** (searched: only ππ transitions, χb, Z→Υγ,
  Υ+J/ψ). The Z→Υγ check is at pT 20–50 GeV in a different event topology.
- The entry "Dimuon13 all y, pT 28–40 only" in `t6.json` is invalid (my binning helper folded all pT into
  two bins) and is not used.

## Single best next test

Read the full PF-candidate MuOnia Run2016G sample (record 31310, 127 files, about 390 GB) and compare,
per state and at fixed multiplicity, the ΔR profile of charged candidates around each muon with rotated
cones, split by candidate pT and charge. A constant excess for Υ(2S) and Υ(1S) that sits at low pT and
follows the Υ direction would point to accompanying particles; a deficit for Υ(3S) that scales with the
profile would point to an environment effect.

## Files

- Scripts: `l2.py` (fits, cells), `reduce2.py`, `reduce3.py`, `t0.py`–`t10.py`, `toy_fd.py`, `mc_skim.py`,
  `mc_ana.py`, `pf_skim.py`, `pf_ana.py`
- Results: `t0.json` … `t10.json`, `toy_fd.json`, `mc_ana.json`, `pf_ana.json`, `pf_ana2.json`
- Plots: `summary_double_ratios.png`, `t8_additive_vs_multiplicative.png`, `t2_residuals.png`, `pf_profiles.png`
- Caches: `cache/lead02_mc/` (records 73734, 73736, 75550, 75552, 75554), `cache/lead02_pf/` (record 31310)
- Reduced samples: `ups2.npz` (5 GB), `ups3.npz`
