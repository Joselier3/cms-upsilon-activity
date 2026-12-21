# Campaign `quarkonia` — excited-to-ground quarkonium ratios versus event activity

CMS Open Data, 2016 G+H, 13 TeV, UL NanoAODv9. Six leads posted to `forum/leads.jsonl`
(`quarkonia-01` … `quarkonia-06`). Nothing here is beyond the Standard Model; the two strongest
leads are Standard Model effects measured in a regime CMS has, to my knowledge, not published.

## What was scanned

| Dataset | Files | Events read | Validated | Luminosity fraction |
|---|---|---|---|---|
| MuOnia_Run2016G + H | 38 / 38 | 73.40M | 72.53M | 100% |
| Charmonium_Run2016G + H | 67 / 69 | 129.82M | 128.07M | 97.4% |

- Skim: best opposite-sign loose-muon pair (pT > 3 GeV, |η| < 2.4) in 8.3–11.7 GeV (MuOnia) or
  2.6–4.2 GeV (Charmonium), tag `cache/quarkonia_v1/`. No duplicates on (run, event).
- Υ sample: `HLT_Dimuon8_Upsilon_Barrel`, pT > 8 GeV, |y| < 1.2, both muons soft-ID, |dz| < 0.1 cm:
  14.7M dimuons, 4.80M fitted Υ(1S). Cross-check with `HLT_Dimuon13_Upsilon`.
- ψ sample: J/ψ from `HLT_Dimuon20_Jpsi` (7.94M fitted), ψ(2S) from `HLT_Dimuon13_PsiPrime` (383k
  fitted), both cut to pT > 21 GeV, |y| < 1.2. The two paths differ, so only trends are used.
- Activity proxy: `PV_ndof` of the primary vertex (about twice the number of vertex tracks). Its
  correlation with `PV_npvs` is −0.007. `PV_npvs` is used as the pileup control.

## Candle checks

| Candle | Fitted mass | Scale offset | Core width | Fit quality |
|---|---|---|---|---|
| Υ(1S) | 9.4495 GeV | −0.12% | 62 MeV | χ²/ndf 1393/249 on 12M events |
| J/ψ | 3.0940 GeV | −0.09% | 20 MeV | χ²/ndf 853/51 on 8M events |
| ψ(2S) | scale tied to J/ψ | — | 23.5 MeV | χ²/ndf 128/95 |

The Υ(2S) and Υ(3S) positions are fixed to the PDG mass ratios with one common scale and fit well.
The poor χ² of the high-statistics peaks is sub-percent shape mismodelling (Crystal Ball plus
Gaussian); free-shape and cubic-background variations move the ratios by less than 1.5%.
Inclusive Υ ratios (yield × dimuon branching, not efficiency-corrected): 2S/1S = 0.3535 ± 0.0004,
3S/1S = 0.2163 ± 0.0004.

Plots: `ups_candle.png`, `psi_candle.png`.

## Leads

### quarkonia-01 (flagged, significance 3, evidence 4): Υ(nS)/Υ(1S) falls with vertex activity

![](ups_ratio_vs_activity.png)

| PV_ndof bin mean | Υ(2S)/Υ(1S) | Υ(3S)/Υ(1S) | Υ(3S)/Υ(2S) |
|---|---|---|---|
| 20 | 0.4092 ± 0.0016 | 0.2829 ± 0.0013 | 0.691 |
| 166 | 0.3037 ± 0.0022 | 0.1622 ± 0.0018 | 0.534 |
| last / first | 0.742 ± 0.006 | 0.573 ± 0.007 | 0.77 |

- 16 bins, monotonic and convex. Mean PV_ndof per state: 74.2 (1S), 71.3 (2S), 69.1 (3S).
- Eleven variations (background order, free signal shape, dz, soft ID, sip3d, muon pT, run period,
  pileup half) keep last/first within 0.734–0.754 (2S) and 0.567–0.590 (3S).
- pT dependence, last/first over PV_ndof 32 → 136:

| pT [GeV] | 2S/1S | 3S/1S |
|---|---|---|
| 8–10 | 0.685 ± 0.008 | 0.518 ± 0.010 |
| 10–13 | 0.730 ± 0.007 | 0.561 ± 0.008 |
| 13–18 | 0.795 ± 0.006 | 0.659 ± 0.007 |
| 18–26 | 0.884 ± 0.008 | 0.769 ± 0.008 |
| > 26 | 0.953 ± 0.012 | 0.900 ± 0.014 |

- Pileup control: versus `PV_npvs` the ratios rise by 4%, which tracks the mean pT rising from 14.1
  to 15.2 GeV with luminosity. At fixed PV_ndof and pT the high/low pileup double ratio is
  1.013 ± 0.005, 1.003 ± 0.004, 0.996 ± 0.005 in three pT ranges.
- The 7 TeV CMS trend holds at 13 TeV with a comparable size and the same fading at high pT. The
  activity axis is not an efficiency-corrected track count, so the curves cannot be overlaid.

### quarkonia-02 (flagged, significance 3, evidence 4): Υ(3S) is more isolated than Υ(2S)

![](ups_local_activity.png)

At fixed PV_ndof (8 bins) and pT (8 bins, 8–28 GeV), comparing events with charged particle-flow pT
within ΔR < 0.3 of either muon (0 < sum < 4 GeV) to events with none:

| Ratio | Double ratio | Deviation from 1 |
|---|---|---|
| Υ(3S)/Υ(2S) | 0.961 ± 0.004 | −9.9σ |
| Υ(3S)/Υ(1S) | 0.951 ± 0.003 | −16σ |
| Υ(2S)/Υ(1S) | 0.989 ± 0.003 | −4.5σ |

- Dose-response for 3S/2S with nearby charged pT 0–1, 1–2, 2–4, 4–8 GeV: 0.970, 0.953, 0.943, 0.888.
- Present in each pT range: 0.957 ± 0.008 (8–11.5), 0.964 ± 0.006 (11.5–18), 0.950 ± 0.008 (18–28).
- Stable (0.956–0.961) under 24 ndof bins, free signal shape, cubic background, run period, pileup
  half, jet veto, tight dz and sip3d.
- Closure: four random half-splits give 0.992, 0.997, 0.999, 1.003 (± 0.004); odd/even events 0.995.
- About 60 tests were looked at in this family; the global significance stays above 8σ.
- Track-jet counts toward, transverse to and away from the Υ show no 3S/2S effect at fixed ndof
  (0.991, 0.995, 0.993, ± 0.007), so the effect is tied to the muon cones.
- Mundane explanations tested and found too small: residual multiplicity difference inside a bin,
  decay geometry (P(iso>0) varies as pT^0.1, so the 3.3% mass difference gives < 0.4%), feed-down
  pions, radiative tails. Not excluded: an unidentified track-associated component under the Υ(2S)
  peak, or a state-dependent bias in the particle-flow isolation that only simulation would show.
- The pattern (3S differs, 2S and 1S nearly equal) is not a simple ordering by size of the state, so
  I do not claim an interpretation.

### quarkonia-03 (recorded, significance 2, evidence 3): the suppression follows the underlying event, not jets

At fixed PV_ndof and narrow pT, events with at least one jet (pT > 20 GeV, cleaned of the muons)
versus none:

| pT [GeV] | 2S/1S | 3S/1S | 3S/2S |
|---|---|---|---|
| 8–11.5 | 1.079 ± 0.008 | 1.092 ± 0.013 | 1.009 ± 0.014 |
| 11.5–18 | 1.062 ± 0.005 | 1.078 ± 0.007 | 1.015 ± 0.008 |
| 18–28 | 1.045 ± 0.006 | 1.038 ± 0.007 | 0.993 ± 0.008 |

The fall with PV_ndof is the same with jets vetoed (pT 10–15: 2S/1S last/first 0.704, 3S/1S 0.519)
as with a jet (0.671, 0.513). A jet event has a quieter underlying event at fixed ndof, which
would also raise 3S/2S by about 4%; that is not seen, so the simple picture is incomplete.

### quarkonia-04 (flagged, significance 3, evidence 3): prompt ψ(2S)/J/ψ falls, nonprompt stays flat

![](psi_ratio_vs_activity.png)

| Sample | Slope per 100 PV_ndof | Last / first (ndof 27 → 149) |
|---|---|---|
| All | −7.5 ± 0.6% | 0.911 ± 0.008 |
| Prompt-enriched (both muons \|dxy\|/σ < 2) | −9.1 ± 0.9% | 0.898 ± 0.012 |
| Prompt, tighter (\|dxy\|/σ < 1) | −8.3 ± 1.0% | 0.910 ± 0.014 |
| Nonprompt (a muon with \|dxy\|/σ > 5) | −2.2 ± 1.1% | 0.966 ± 0.016 |

- Prompt minus nonprompt: −6.9 ± 1.4% per 100 ndof, 4.9σ statistical. The points scatter more than
  their statistical errors around a straight line (χ² 26/6), partly real curvature and partly the
  J/ψ fit quality. Scaling the errors by 2.1 leaves the prompt slope at about 5σ and the
  prompt–nonprompt difference at 2.4σ.
- Stable in pT bins (−8.6, −11.2, −12.4% per 100 ndof), run period and with a free J/ψ shape.
- Pileup control: prompt 1.008 ± 0.011, nonprompt 0.990 ± 0.014.
- The prompt sample still contains b-decay charmonia because NanoAOD has no dimuon vertex; that
  dilutes the trend, so the true prompt slope is somewhat steeper.

### quarkonia-05 (refuted, mundane): ψ(2S)/J/ψ rising with near-muon activity is cone geometry

The same local-activity test on charmonium gives a double ratio of 1.079 ± 0.011 (prompt-enriched)
and 1.090 ± 0.024 (nonprompt). At pT 21–30 GeV the two isolation cones overlap, and the ψ(2S)
muons are 20% further apart, which makes the union of the cones 6.7% larger and predicts about
1.07. It appears equally in prompt and nonprompt. The Υ cones do not overlap below 28 GeV, so
`quarkonia-02` is not affected. The "prompt-tight" entry for this test in `psi_results.json` (1.89)
is a set of failed low-statistics fits and should be ignored.

### quarkonia-06 (recorded, significance 2, evidence 4): PV_ndof is a pileup-free activity proxy

`PV_ndof` is uncorrelated with `PV_npvs`, and no ratio depends on pileup once PV_ndof and pT are
fixed. `SoftActivityJetNjets2` reproduces the trend (last/first 0.80 and 0.67).
`SoftActivityJetNjets5`, `SoftActivityJetHT` and `nJet` follow the Υ pT instead and are not usable
as multiplicity axes. This line was appended to the forum with status "verified"; it should read
"recorded", since no independent agent has reproduced it.

## What I could not do

- No efficiency-corrected multiplicity: PV_ndof is a detector-level quantity, and NanoAOD has no
  track collection. Direct comparison with the CMS 7 TeV curves needs simulation or AOD tracks.
- No lifetime fit for charmonium, only a muon impact-parameter split.
- No acceptance or efficiency corrections, so absolute ratios are not cross-section ratios.
- ψ(2S)/J/ψ below 21 GeV: there is no J/ψ path matched to `HLT_Dimuon8_PsiPrime_Barrel` in the skim.
- Two Charmonium_Run2016G files were missing when the charmonium numbers were made (97.4%). The
  machine was suspended for several hours mid-run and one worker was terminated. A refill worker
  was started afterwards (not by me); rerunning `reduce_psi.py psi.npz` and
  `analyse_psi.py psi.npz psi` will pick up the remaining files.
- `ups3_results.json` holds the robustness table with inverse-variance weights; the headline
  0.961 ± 0.004 uses relative-error weights (`ups3_closure.json`). The two differ by 0.002.

## Single best next test

Repeat `quarkonia-02` with real tracks (MiniAOD or AOD, 2016–2018): count charged particles in
cones around the Υ momentum and around each muon as a function of ΔR for Υ(1S), Υ(2S) and Υ(3S)
separately, at fixed corrected multiplicity. That decides whether the 4% Υ(3S) isolation difference
is a property of the collision or of the NanoAOD isolation variable.

## Files

- Skim and reduction: `skim.py`, `reduce_ups.py`, `reduce_psi.py` (`reduce.py` is the early generic version)
- Fits: `upsfit.py`, `psifit.py`
- Analyses: `analyse_ups.py` (01, 06), `analyse_ups2.py` (03, pileup), `analyse_ups3.py` and
  `analyse_ups4.py` (02), `analyse_psi.py` (04, 05), `plot_ups.py`
- Results: `ups_results.json`, `ups2_results.json`, `ups3_results.json`, `ups3_closure.json`,
  `ups4_results.json`, `psi_results.json`, `leads_quarkonia.json`
- Reduced samples: `ups.npz` (1.9 GB), `psi.npz`
