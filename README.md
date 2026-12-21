# Upsilon(nS) ratios versus event activity, momentum and topology in CMS Open Data at 13 TeV

A detector-level study of how the yields of the excited Υ states, relative to the Υ(1S), depend on how busy the proton-proton collision is. It uses the public CMS 2016 G+H data (NanoAOD, 13 TeV, about 16.4 fb⁻¹).

**How this was made.** The analysis was planned, coded and run by AI agents (Anthropic's Claude), directed by one person who is not a particle physicist. Each main result was then re-derived by a second, independent agent that wrote its own code and tried to break the result. No physicist has reviewed any of it. It is published to ask for exactly that review.

**What this is not.** It is not a CMS result, not a corrected measurement, and not a discovery claim. There is no efficiency or acceptance correction and no simulation of ordinary Υ production. The multiplicity axis is a reconstructed track count.

## The question

In busier proton-proton collisions the excited Υ states become rarer relative to the Υ(1S). CMS measured this at 7 TeV ([arXiv:2007.04277](https://arxiv.org/abs/2007.04277)); LHCb and ATLAS have 13 TeV results in other regions or observables ([arXiv:2501.12611](https://arxiv.org/abs/2501.12611), [arXiv:2611.13643](https://arxiv.org/abs/2611.13643)). Whether this reflects a small droplet of hot matter, scattering off nearby particles, or production and feed-down effects is open. A recent constraint analysis ([arXiv:2606.30959](https://arxiv.org/abs/2606.30959)) names the missing measurement: the ratios as a function of multiplicity, event shape and momentum at the same time.

We found no result of this kind from CMS data in proton-proton collisions at 13 TeV. This repository is an attempt at a detector-level version from the open data.

## Findings

Ratios are written R21 = Υ(2S)/Υ(1S), R31 = Υ(3S)/Υ(1S), R32 = Υ(3S)/Υ(2S). Selection: Υ momentum 8 to 50 GeV, |y| < 1.2, 14.6 million dimuons, 4.8 million Υ(1S).

| # | Finding | Numbers | Status |
|---|---|---|---|
| 1 | The ratios fall with multiplicity in every momentum slice from 8 to 50 GeV. The fall weakens with momentum but does not vanish. | Slope of R21 from −1.94 ± 0.07 (8–9 GeV) to −0.62 ± 0.06 (20–50 GeV), R31 from −1.82 ± 0.06 to −0.92 ± 0.05, in 10⁻³ per reconstructed track. All momenta together, highest over lowest activity bin: 0.743 ± 0.005 (R21), 0.586 ± 0.006 (R31). | Reproduced independently, on the skim and on raw files |
| 2 | Events with a Υ(1S) have more tracks than events with a Υ(2S) or Υ(3S). The difference shrinks with momentum and stays positive. | 1.61 ± 0.02 and 2.85 ± 0.03 tracks for 8–50 GeV; 2.52 ± 0.09 and 4.44 ± 0.15 at 8–9 GeV; 0.58 ± 0.05 and 1.19 ± 0.06 at 20–50 GeV. | Reproduced, including with a method that needs no background model |
| 3 | The published pattern "no multiplicity dependence in jet-like events" appears here only when all momenta are combined. Inside each momentum slice below 20 GeV the jet-like slopes are as large as the inclusive ones. | Jet-like, all momenta: R21 slope −0.00 ± 0.08. Jet-like at fixed momentum: −2.7 ± 0.3 (8–9 GeV), −2.0 ± 0.1 (11–15 GeV), −1.1 ± 0.1 (15–20 GeV). | Reproduced. Uses a proxy for sphericity, see limits |
| 4 | At fixed multiplicity and momentum, R32 is about 4% lower when charged particles lie close to the decay muons. Present in every topology class and activity quartile. Cause not identified. | 0.957 ± 0.004, three independent determinations. Rotated-cone control 1.000 ± 0.004. | Reproduced. Could be mundane (feed-down, reconstruction) |
| 5 | At fixed multiplicity and momentum, the ratios may be 5–8% lower in isotropic than in jet-like events. | 0.95 (R21), 0.925 (R31), verifier's best estimate. | **Indication only.** The first classifier failed a control and was replaced after seeing data; the size depends on binning and on how the proxy is built; no global significance |

**Added 2026-12-21, a bias found after first publication.** The requirement that both muons come from the chosen primary vertex favours the heavier states when the Υ's own collision is quiet (their muons are harder, and the primary vertex is the one with the largest sum of track pT²). This makes the falls in findings 1 and 2 too steep below 15 GeV: slopes by about 13% at 8–9 GeV and 6% at 11–15 GeV, under 1% at 20–50 GeV; the all-momenta ratios in finding 1 become about 0.76 and 0.61 after correction; the track-count differences in finding 2 shrink by 7–12%. Findings 3 and 4 are unchanged in their conclusions (finding 4 moves by 0.002). The numbers in the table above are **not** corrected. This check was done by one agent and has not been independently re-derived. See [campaigns/dzcheck/REPORT.md](campaigns/dzcheck/REPORT.md).

Where to read more:

- Findings 1, 2, 3, 5: [campaigns/multidiff/REPORT.md](campaigns/multidiff/REPORT.md) and its check, [campaigns/multidiff/verify/VERDICT.md](campaigns/multidiff/verify/VERDICT.md). Tables in [campaigns/multidiff/tables/](campaigns/multidiff/tables/).
- Finding 4: [campaigns/lead02/REPORT.md](campaigns/lead02/REPORT.md) and [campaigns/lead02/verify/VERDICT.md](campaigns/lead02/verify/VERDICT.md).
- First pass, including charmonium: [campaigns/quarkonia/REPORT.md](campaigns/quarkonia/REPORT.md) and [campaigns/quarkonia/verify/VERDICT.md](campaigns/quarkonia/verify/VERDICT.md).

![Ratios versus activity in momentum slices](campaigns/multidiff/plots/M2_ratios_vs_activity.png)

![Ratios by topology class](campaigns/multidiff/plots/M4_ratios_by_topology.png)

## How finding 3 relates to published work

CMS at 7 TeV reported that the multiplicity dependence nearly disappears for transverse sphericity below 0.55. With all momenta combined we see the same thing. In this dataset the reason is the momentum mix: jet-like events are mostly high-momentum ones, where the slope is small, and inside the jet-like class the mean momentum rises with multiplicity (16.6 to 20.7 GeV from the lowest to the highest bin).

We cannot say whether the same explanation applies to the 7 TeV analysis. That analysis used real tracks and unfolding; we use a proxy built from at most six stored track-jets. The 7 TeV paper also does not state whether the decay muons enter its sphericity. If they do, a second effect adds to the first, because the opening angle of the muons depends on the mass of the state.

## Limits

- **Multiplicity axis.** `PV_ndof` mapped to a count of reconstructed charged tracks (pT > 0.4 GeV, |η| < 2.4) on one file with particle-level information. Resolution 25–30%. No tracking-efficiency or particle-level correction. This flattens slopes.
- **Yields, not cross sections.** No acceptance or efficiency correction. A toy puts the acceptance ratio between Υ(3S) and Υ(1S) at up to 1.13 at 8–9 GeV and 1.00 above 15 GeV. This biases intercepts and absolute slopes at low momentum, not relative slopes. Polarisation was not varied.
- **Vertex requirement.** Both muons must lie within 0.1 cm of the primary vertex so that the track count belongs to the Υ's own collision. Only 55% of Υ(1S) pass at 8–10 GeV, 69% at 10–15 GeV, 89% at 15–35 GeV. The pass probability is slightly state-dependent at low activity, which biases slopes and intercepts below 15 GeV as described under Findings. The correction is a model, confirmed by the data to 20–40%. Not rechecked for finding 5, for the mean-momentum result or for charmonium.
- **Momentum reach.** The trigger starts at 8 GeV. Most of the published effect is below that.
- **Straight-line fits are poor below 15 GeV.** The dependence is convex, so a fitted slope depends on the fitted range by up to a factor of about four. Use the binned tables for comparisons.
- **Event shape is a proxy.** Spearman correlation 0.84–0.86 with a track-based sphericity; about 40% migration between neighbouring classes.
- **No simulation of inclusive Υ production** was found on the Open Data portal, so feed-down is not separated.
- **Comparisons with published results are not like-for-like:** different energies, momentum ranges and multiplicity definitions. The reports say where only sign and trend can be compared.
- **Charmonium** is trend only (two differently prescaled triggers); its topology split used 10% of the data.

## Questions for people who know this physics or this detector

1. Is finding 3 already known, or already understood, for the 7 TeV result?
2. Is there a standard explanation for finding 4, for example decay products of heavier bottomonium states feeding the Υ(2S) more than the Υ(3S), or a reconstruction effect?
3. Is a detector-level table like [M2_ratios_binned.csv](campaigns/multidiff/tables/M2_ratios_binned.csv) usable as input for model comparisons, and if not, what is the minimum it would need?
4. Are trigger and muon efficiencies for the 2016 quarkonium triggers available anywhere for open-data users?

Corrections are welcome through GitHub issues.

## Layout

| Path | Contents |
|---|---|
| `PROTOCOL.md` | Rules every agent worked under: data access, statistical standards, record format |
| `lib/cmsod.py` | Reader for the open data over XRootD, with the validated-run filter and a resumable skimmer |
| `meta/` | File lists of the 32 datasets and the CMS validated-run list for 2016 |
| `campaigns/quarkonia/` | First pass: Υ and charmonium ratios versus activity |
| `campaigns/lead02/` | Stress test of the local-activity effect (finding 4) |
| `campaigns/multidiff/` | Multi-differential package (findings 1, 2, 3, 5) |
| `campaigns/dzcheck/` | Check of the vertex requirement, added after first publication |
| `campaigns/*/verify/` | Independent re-derivation of each campaign |
| `forum/leads.jsonl`, `forum/verdicts.jsonl` | One record per claim and one per verification |

`campaigns/multidiff/REPORT_before_verification.md` is the report as first written, kept so the corrections made after verification are visible.

## Reproducing

Data: the CMS Open Data listed under "Data used" below, read over `root://eospublic.cern.ch`.

Software: Python with uproot, awkward, numpy, scipy, iminuit, matplotlib, pyarrow, xrootd and fsspec-xrootd.

The scripts are the agents' working files, not a packaged pipeline. Intermediate skims (about 20 GB) are not included; `campaigns/quarkonia/skim.py` rebuilds the main one in a few hours on a desktop machine. Some scripts contain the placeholder `/path/to/project`; replace it with the location of this folder.

## Data used

All data are from the CMS Collaboration, released in 2024 on the [CERN Open Data portal](https://opendata.cern.ch) under the CC0 waiver. CMS asks that each dataset be cited by its DOI.

Collision data (2016, 13 TeV, UL NanoAODv9):

| Dataset | Portal record | DOI |
|---|---|---|
| `/MuOnia/Run2016G-UL2016_MiniAODv2_NanoAODv9-v1/NANOAOD` | [30527](https://opendata.cern.ch/record/30527) | [10.7483/OPENDATA.CMS.LJVC.UTM7](https://doi.org/10.7483/OPENDATA.CMS.LJVC.UTM7) |
| `/MuOnia/Run2016H-UL2016_MiniAODv2_NanoAODv9-v1/NANOAOD` | [30560](https://opendata.cern.ch/record/30560) | [10.7483/OPENDATA.CMS.0UTR.A7KQ](https://doi.org/10.7483/OPENDATA.CMS.0UTR.A7KQ) |
| `/Charmonium/Run2016G-UL2016_MiniAODv2_NanoAODv9-v1/NANOAOD` | [30519](https://opendata.cern.ch/record/30519) | [10.7483/OPENDATA.CMS.OAXV.2BRS](https://doi.org/10.7483/OPENDATA.CMS.OAXV.2BRS) |
| `/Charmonium/Run2016H-UL2016_MiniAODv2_NanoAODv9-v1/NANOAOD` | [30552](https://opendata.cern.ch/record/30552) | [10.7483/OPENDATA.CMS.JIO5.7GB6](https://doi.org/10.7483/OPENDATA.CMS.JIO5.7GB6) |
| MuOnia, Run2016G, NanoAOD with particle-flow candidates (used for the track-count calibration and the event-shape validation) | [31310](https://opendata.cern.ch/record/31310) | none listed on the portal |
| Validated runs, `Cert_271036-284044_13TeV_Legacy2016_Collisions16_JSON.txt` | [14220](https://opendata.cern.ch/record/14220) | none listed on the portal |

Simulation (RunIISummer20UL16NanoAODv9), used only in the stress test of finding 4:

| Dataset | Portal record | DOI |
|---|---|---|
| `Y2SToY1SPiPi_TuneCP5_13TeV-pythia8-evtgen` | [73734](https://opendata.cern.ch/record/73734) | [10.7483/OPENDATA.CMS.AINI.4PV2](https://doi.org/10.7483/OPENDATA.CMS.AINI.4PV2) |
| `Y3SToY1SPiPi_TuneCP5_13TeV-pythia8-evtgen` | [73736](https://opendata.cern.ch/record/73736) | [10.7483/OPENDATA.CMS.XXSP.1AGJ](https://doi.org/10.7483/OPENDATA.CMS.XXSP.1AGJ) |
| `ZToUpsilon1SGamma_TuneCP5_13TeV-amcatnloFXFX-pythia8` | [75550](https://opendata.cern.ch/record/75550) | [10.7483/OPENDATA.CMS.I08N.VVX4](https://doi.org/10.7483/OPENDATA.CMS.I08N.VVX4) |
| `ZToUpsilon2SGamma_TuneCP5_13TeV-amcatnloFXFX-pythia8` | [75552](https://opendata.cern.ch/record/75552) | [10.7483/OPENDATA.CMS.IKVM.0KC3](https://doi.org/10.7483/OPENDATA.CMS.IKVM.0KC3) |
| `ZToUpsilon3SGamma_TuneCP5_13TeV-amcatnloFXFX-pythia8` | [75554](https://opendata.cern.ch/record/75554) | [10.7483/OPENDATA.CMS.4RQZ.2ZLS](https://doi.org/10.7483/OPENDATA.CMS.4RQZ.2ZLS) |

## Method in brief

One agent explored and recorded leads with a significance score and an evidence score. A second agent, given only the claim and the definitions, re-derived the key numbers with its own code, partly from raw files it skimmed itself, varied the selection and the fit model, ran closure tests, and checked every comparison with published work. Verdicts are "reproduced", "partially reproduced" or "refuted". Two things this caught: an isolation effect in charmonium that turned out to be cone geometry, and the first event-shape classifier in finding 5, which was biased by the decay muons.

## Acknowledgement

This work uses data released by the CMS Collaboration through the CERN Open Data portal. It is independent of CMS and has not been reviewed or endorsed by the collaboration.
