# Verification of campaign multidiff (M1 to M7)

Independent verifier, 2026-12-20. All code in this folder was written from scratch before the producer's scripts were opened (they were never opened; only `REPORT.md`, `md_config.json` and the CSV tables were read).
Everything is detector level and uncorrected, as in the report.

## Verdicts

| Item | Verdict | One line |
|---|---|---|
| M1 | reproduced | Slope 0.549 +- 0.003 per unit of PV_ndof (producer 0.550). The report says the two muons are counted; its numbers match a count without them. |
| M2 | reproduced | Slopes and intercepts agree within 0.03 x 10^-3 on the same cache and within 1 sigma on my own raw skim (24% of the data). |
| M3 | reproduced | Differences agree within 0.05 tracks with two methods, one of which uses no sideband model; stable when the mass intervals move. |
| M4 | partially reproduced | (i) holds and is stronger in finer pT bins. (ii) has the right sign but is smaller here (0.94 / 0.91, or 0.95 / 0.92 in finer cells) and depends on the classifier (0.985 / 0.990 without the isotropic remainder term). |
| M5 | reproduced | End points only: 3S-1S mean pT 0.60 to 2.64 GeV, 2S-1S 0.34 to 1.40 GeV. |
| M6 | not checked | |
| M7 | reproduced | 0.957 +- 0.004 overall; classes and quartiles within 0.005 of the table. Cache only. |

## Data used

- Cache `cache/quarkonia_v1` (38 MuOnia files, 14,615,466 selected dimuons, same count as the producer).
- Own raw skim over XRootD with `lib/cmsod.py`, 2 workers: 12 MuOnia files not at the start of the lists (Run2016G 9, 11, 13, 14, 15; Run2016H 7, 12, 13, 16, 18, 19, 20), 17.42M events read, 17.16M in validated runs, 3.51M selected dimuons (24% of the data). Trigger HLT_Dimuon8_Upsilon_Barrel. Skim in `cache/multidiff_verify/`.
- Cache validated against raw: event counts read and in validated runs are identical per file; 99.96% of the cache's selected dimuons are in my skim; PV_ndof, PV_npvs and the track-jet sums are identical for all matched events; mass and pT differ for 0.07% (a different pair chosen in multi-pair events). My skim keeps 2% more dimuons (highest-pT opposite-sign soft-ID pair).
- Candle, own fit: Y(1S) at 9.4490 GeV on the cache and 9.4492 GeV on raw, core width 58 MeV, 4.82M Y(1S) (producer 9.4495 GeV, 4.78M).
- Fit model: two Crystal Ball functions per state (common tail, PDG mass ratios), exponential-of-quadratic background, binned Poisson likelihood, 10 MeV bins, 8.7 to 11.3 GeV. Tail shape fixed per pT slice, width and scale free in every bin.

## M2. Slopes of R21 and R31 versus activity

Slopes b in 10^-3 per detector-level track, intercepts a, linear fit to 12 quantile bins of PV_ndof.

| pT [GeV] | producer a21, b21 | verifier, cache | verifier, raw 24% | producer a31, b31 | verifier, cache | verifier, raw 24% |
|---|---|---|---|---|---|---|
| 8-9 | 0.380, -1.94 +- 0.07 | 0.382, -1.97 +- 0.07 | 0.375, -1.84 +- 0.15 | 0.234, -1.82 +- 0.06 | 0.238, -1.87 +- 0.06 | 0.228, -1.71 +- 0.13 |
| 9-11 | 0.383, -1.89 +- 0.05 | 0.383, -1.87 +- 0.05 | 0.380, -1.84 +- 0.11 | 0.246, -1.93 +- 0.04 | 0.248, -1.92 +- 0.04 | 0.244, -1.93 +- 0.09 |
| 11-15 | 0.404, -1.70 +- 0.04 | 0.405, -1.66 +- 0.04 | 0.405, -1.70 +- 0.08 | 0.269, -1.77 +- 0.03 | 0.270, -1.77 +- 0.03 | 0.273, -1.79 +- 0.07 |
| 15-20 | 0.430, -1.21 +- 0.05 | 0.432, -1.20 +- 0.05 | 0.428, -1.21 +- 0.10 | 0.302, -1.47 +- 0.04 | 0.304, -1.47 +- 0.04 | 0.302, -1.43 +- 0.08 |
| 20-50 | 0.474, -0.62 +- 0.06 | 0.475, -0.62 +- 0.06 | 0.477, -0.53 +- 0.12 | 0.355, -0.92 +- 0.05 | 0.357, -0.92 +- 0.05 | 0.359, -0.98 +- 0.10 |
| 30-50 | -0.34 +- 0.14 | 0.512, -0.36 +- 0.14 | 0.515, -0.32 +- 0.29 | -0.58 +- 0.12 | 0.398, -0.58 +- 0.12 | 0.406, -0.80 +- 0.25 |
| 8-50 | 0.414, -1.48 +- 0.02 | 0.415, -1.46 +- 0.02 | 0.413, -1.44 +- 0.05 | 0.281, -1.60 +- 0.02 | 0.283, -1.59 +- 0.02 | 0.283, -1.61 +- 0.04 |

pT-inclusive last/first bin: 0.744 and 0.588 on the cache, 0.745 and 0.580 on raw (producer 0.743, 0.586).

Variations (8-9, 9-11 and 20-50 GeV): cubic exponent, cubic polynomial background, range 8.9-11.1, free signal shape, low / high pileup, Run G / H, two random halves, abs(y) < 0.6, both muons pT > 4.5 GeV, 6 and 24 activity bins. Largest shift of b: 0.10 (random half, 1 sigma). Permuting PV_ndof inside a slice gives slopes between -0.11 and +0.14 +- 0.07 (six trials, consistent with zero).

Things the producer already said and I confirm:
- The linear form is poor below 15 GeV. At 8-9 GeV the slope is -3.08 +- 0.15 for N_trk < 50 and -0.74 above (R31: -3.11 and -0.57). The quoted b is therefore an average that depends on the fitted range by a factor of about 4. It should not be compared with a slope fitted over another multiplicity range without saying so.
- Requiring both muons above 4.5 GeV moves a21 from 0.382 to 0.393 at 8-9 GeV and leaves b/a unchanged (-5.14 to -5.09 x 10^-3). This supports the statement that acceptance moves intercepts but not relative slopes. I did not rerun the acceptance toy.

Not testable here: the 25-30% resolution of the axis (flattens slopes) and efficiency differences between states.

## M3. Mean activity per state

Two methods. (a) Fit the three yields in 24 quantile bins of activity and average the bin means with the yields as weights; this uses no assumption on the activity of the background. (b) Five mass intervals and a fraction matrix, own code, background mean linear in mass.

| pT [GeV] | producer 1S-2S, 1S-3S | (a) yields in bins | (b) interval matrix | (b) on raw 24% |
|---|---|---|---|---|
| 8-50 | 1.61 +- 0.02, 2.85 +- 0.03 | 1.58 +- 0.03, 2.80 +- 0.04 | 1.57 +- 0.02, 2.79 +- 0.03 | 1.54 +- 0.05, 2.83 +- 0.07 |
| 8-9 | 2.52 +- 0.09, 4.44 +- 0.15 | 2.46 +- 0.12, 4.32 +- 0.17 | 2.43 +- 0.09, 4.34 +- 0.15 | 2.40 +- 0.19, 4.34 +- 0.32 |
| 9-11 | 2.35 +- 0.06, 4.35 +- 0.10 | 2.32 +- 0.08, 4.32 +- 0.11 | 2.31 +- 0.06, 4.20 +- 0.10 | 2.30 +- 0.13, 4.40 +- 0.21 |
| 11-15 | 1.92 +- 0.04, 3.43 +- 0.06 | 1.91 +- 0.05, 3.37 +- 0.07 | 1.88 +- 0.04, 3.38 +- 0.06 | 1.84 +- 0.09, 3.32 +- 0.13 |
| 15-20 | 1.22 +- 0.05, 2.32 +- 0.06 | 1.19 +- 0.06, 2.28 +- 0.07 | 1.18 +- 0.05, 2.27 +- 0.06 | 1.17 +- 0.10, 2.23 +- 0.12 |
| 20-50 | 0.58 +- 0.05, 1.19 +- 0.06 | 0.53 +- 0.06, 1.14 +- 0.07 | 0.56 +- 0.05, 1.16 +- 0.06 | 0.45 +- 0.10, 1.24 +- 0.12 |

Background subtraction:
- Method (a) agrees with (b) everywhere within 0.12 tracks, so the linear interpolation of the background activity is adequate.
- Splitting each sideband in two shows the background mean is nearly flat in mass (46.86, 46.65 below the peaks; 46.81, 46.71 above, pT 8-50) and 5 tracks above the signal means. A fit with seven intervals and a quadratic background mean gives 1.60 +- 0.03 and 2.84 +- 0.05.
- Moving the intervals (narrow peaks, wide peaks, far sidebands) moves the pT-inclusive differences by at most 0.02 and 0.03 tracks, and by up to 0.14 and 0.19 in single slices (1 sigma).
- My pT-inclusive numbers are 0.03 to 0.05 below the producer's with a different signal shape. The quoted systematic of 0.01 on 1S-2S is too small; 0.04 is more realistic.

Nulls: random halves agree; permuted activity gives -0.03 +- 0.03 and 0.02 +- 0.03; PV_npvs fails pT-inclusively (-0.078 +- 0.007, -0.094 +- 0.010) and passes in slices, as reported.
One trap: with signal fractions taken from the full slice, low and high pileup halves looked different (1S-3S 4.91 against 3.81 at 8-9 GeV). The signal-to-background ratio differs between the halves (1.65 against 1.46). With fractions fitted in each half the difference goes away (4.42 +- 0.20 against 4.22 +- 0.23). The producer's statement of no pileup dependence holds.

## M4. Topology

Own proxies from the six stored track-jets: muon-inclusive; "Upsilon as one object" with track-jets within dR < 0.4 of a muon dropped (the producer's replacement); the same with the muon momentum subtracted from the jet instead of dropping it; recoil only; and one without the isotropic term for the unstored remainder.
On the 18.3k PF events my muon-free proxy has Spearman 0.83 with the track-based value (producer 0.86) and class purities 66 / 52 / 60 / 60%.

### (i) Does the multiplicity dependence weaken in jet-like events? Reproduced.

| | producer | verifier, cache | verifier, raw 20% |
|---|---|---|---|
| jet-like, pT 8-50, muon-inclusive proxy: b21, b31 | -0.004 +- 0.083, -0.31 +- 0.07 | -0.00 +- 0.08, -0.30 +- 0.07 | +0.34 +- 0.18, -0.49 +- 0.16 |
| isotropic, pT 8-50, same proxy | -1.48 +- 0.05, -1.50 +- 0.04 | -1.40 +- 0.04, -1.47 +- 0.04 | -1.44 +- 0.10, -1.50 +- 0.08 |
| jet-like, muon-free proxy, b21 at 8-9, 9-11, 11-15, 15-20, 20-50 | -2.71, -2.44, -2.02, -1.12, -0.13 | -2.79 +- 0.29, -2.52 +- 0.19, -2.05 +- 0.12, -1.10 +- 0.12, -0.13 +- 0.11 | -2.50 +- 0.65, -2.65 +- 0.43, -1.87 +- 0.28, -1.04 +- 0.27, +0.25 +- 0.24 |
| same, b31 | -2.99, -2.90, -2.35, -1.73, -0.63 | -3.23, -3.14, -2.46, -1.69, -0.61 | -3.02, -3.38, -2.28, -1.56, -0.90 |

- The pT mix explanation checks out: in the pT-inclusive jet-like class the mean pT rises from 16.6 to 20.7 GeV between the lowest and highest activity bin.
- The same thing happens inside the 20-50 GeV slice (25.4 to 29.6 GeV). In finer bins the jet-like b21 is -0.53 +- 0.16 (20-25), -0.50 +- 0.21 (25-30), -0.38 +- 0.20 (30-50), against -0.84, -0.77, -0.36 for all events. So the producer's -0.13 +- 0.11 at 20-50 GeV is itself diluted by the pT mix; the conclusion is slightly stronger than reported.
- With the muon-free proxy the pT-inclusive jet-like slopes are reduced but not zero: -0.47 +- 0.06 and -0.89 +- 0.05 (recoil-only: -0.93 +- 0.09, -1.36 +- 0.08). The exact zero appears only with the muons in the tensor.
- Mean-activity differences in the jet-like class, own code: muon-inclusive, pT 8-50: -0.02 +- 0.04 and 0.10 +- 0.05; at 11-15 GeV 0.70 +- 0.11 and 1.13 +- 0.17. Muon-free: 0.15 +- 0.03 and 0.42 +- 0.03 inclusive; 0.73 +- 0.05 and 1.40 +- 0.07 at 11-15; 0.07 +- 0.05 and 0.37 +- 0.06 at 20-50. All within 1 sigma of the table.
- Jets containing the muons: with cleaning (Muon_jetIdx and dR > 0.4) the classes are 58.3 / 32.5 / 9.2%, the producer's 58 / 33 / 9. Without cleaning the no-jet class would be 43%. The cleaning was applied. For track-jets, 97.9% and 95.4% of the two muons are matched to a stored track-jet; the lower rate in the 3S window (92.4% against 95.2% at 8-9 GeV) is what the background fraction predicts (sidebands 88%), not a difference between states.

### (ii) Does a topology dependence survive at fixed pT and activity? Sign yes, size smaller and classifier dependent.

Double ratio R(class)/R(jet-like), cells of 10 pT bins x 6 PV_ndof bins, weights from cell yields.

| | R21 | R31 | R32 |
|---|---|---|---|
| producer, isotropic / jet-like | 0.919 +- 0.011 | 0.885 +- 0.018 | 0.955 +- 0.021 |
| verifier, same definition | 0.941 +- 0.008 | 0.910 +- 0.011 | 0.966 +- 0.012 |
| 12 activity bins | 0.948 +- 0.009 | 0.923 +- 0.012 | 0.973 +- 0.014 |
| coarse cells (5 pT x 4) | 0.931 +- 0.007 | 0.886 +- 0.010 | 0.950 +- 0.011 |
| own raw skim (20%), coarse cells | 0.929 +- 0.017 | 0.896 +- 0.023 | 0.965 +- 0.026 |
| own raw skim (20%), fine cells (21 cells) | 0.964 +- 0.021 | 0.967 +- 0.029 | 1.010 +- 0.033 |
| abs(y) < 0.6 | 0.942 +- 0.011 | 0.924 +- 0.017 | |
| random halves | 0.950 / 0.930 +- 0.012 | 0.929 / 0.891 +- 0.018 | |
| low / high pileup | 0.942 / 0.944 | 0.924 / 0.898 | |
| no charged hadron near either muon | 0.925 +- 0.013 | 0.898 +- 0.017 | |
| recoil-only proxy | 0.937 +- 0.005 | 0.920 +- 0.006 | 0.982 +- 0.007 |
| muon momentum subtracted from the jet | 0.972 +- 0.008 | 0.958 +- 0.012 | |
| no isotropic remainder term | 0.985 +- 0.009 | 0.990 +- 0.014 | |
| labels permuted in cell | 0.998 +- 0.007 | 1.016 +- 0.011 | |
| S2 / S1 and S3 / S1 | 0.963 +- 0.003, 0.949 +- 0.004 | 0.952 +- 0.004, 0.942 +- 0.006 | 0.988, 0.993 |

Findings:
- The deficit is there with my code, in both random halves, both pileup halves and central rapidity. It is about two thirds of the producer's size.
- It shrinks as the cells get finer: R21 0.931, 0.941, 0.948 and R31 0.886, 0.910, 0.923 for 20, 60 and 120 cells. The isotropic class sits 4.0, 2.0 and 0.5 tracks higher inside the cells and 0.7 to 0.1 GeV lower in pT. The producer's 0.919 / 0.885 is close to my coarse-cell number, so part of it is residual multiplicity and pT inside the cells. My best estimate at fixed pT and PV_ndof is 0.95 / 0.925.
- It depends on how the proxy is built. Without the isotropic term for the track-jets that NanoAOD does not store it is 0.985 +- 0.009 / 0.990 +- 0.014. That variant is a poorer proxy (Spearman 0.75), but dilution alone does not take 0.94 to 0.985. A good part of the signal comes from the scalar pT outside the six leading track-jets, which is a measure of diffuse soft activity.
- Splits at fixed pT, PV_ndof and that remainder still give 0.967 +- 0.002 / 0.964 +- 0.003 for the upper against the lower half of the proxy, so something survives. At fixed pT, PV_ndof and proxy, more scalar pT in the rest of the event goes with higher ratios (1.018 / 1.012 with 6 more tracks). The data cannot tell "shape" from "soft against hard activity", which the producer says.
- R32 is close to 1 (0.97 to 1.00) in most variants: the 2S and 3S move together relative to the 1S. This differs from the multiplicity dependence, where R32 falls.
- It is not the local effect of lead quarkonia-02b: the isotropic class has 7.5 points fewer events with a hadron near a muon, and the double ratio is the same with no hadron near either muon.
- True multiplicity at fixed PV_ndof on the PF sample: isotropic minus jet-like +1.0 +- 0.5 tracks (producer +0.03 +- 0.26). Either way this is worth less than 1%.
- My sideband check (ratio of upper to lower sideband counts, isotropic over jet-like) is 1.039 for the muon-free proxy and 1.60 for the muon-inclusive one. The producer's control is defined differently (0.996). A 4% difference over 2.2 GeV of mass corresponds to about +1.5% across the 1S-3S gap, opposite in sign to the deficit. The muon-inclusive proxy is confirmed unusable: 1.145 / 1.260 here.
- Subtracting the muon momentum from its track-jet instead of dropping the jet gives a sideband ratio of 1.27; that variant is sculpted and I do not rely on it.
- Jets: back-to-back jet over no jet 1.068 +- 0.004 / 1.070 +- 0.006 (producer 1.082 / 1.092), sideband ratio 1.14, 1.3 more vertices. Not clean, as reported.

No global significance was computed by either side. With the cell-to-cell chi2 (58 to 79 for 39 cells) the errors need a factor of about 1.3; my S4/S1 values are then about 5 to 6 sigma from 1 locally for one classifier, and 1.7 and 0.7 sigma (unscaled) for the variant without the remainder term.

## M1. Calibration of PV_ndof

Own count on `cache/lead02_pf` (18,648 events after my selection): charged PF candidates, abs(eta) < 2.4, pT > 0.5 GeV with abs(dz) < 0.2 cm minus a 0.5-1.0 cm sideband, plus the 0.4-0.5 GeV band from puppiWeight == 1 scaled by 1.089 (producer 1.09).

| | producer | verifier |
|---|---|---|
| linear fit, muons not counted | 0.55 +- 0.24 + (0.550 +- 0.003) x | 0.57 +- 0.26 + (0.547 +- 0.003) x, chi2 39/10 |
| linear fit, muons counted | | 2.57 +- 0.26 + (0.549 +- 0.003) x |
| pT > 0.5 only | slope 0.491 | 0.490 |
| low / high pileup | 0.547 / 0.552 | 0.547 / 0.550 |
| dN/dnpvs at fixed ndof | 0.05, 0.03, 0.09 (+- 0.03 to 0.04) | 0.07, 0.02, 0.05 (+- 0.03 to 0.04) |
| correlation | 0.82 | 0.82 |
| first / last bin mean | 14.8 / 90.2 | 14.6 / 89.8 without muons; 16.7 / 92.0 with |

The report's caveat "the two muons are counted" does not match its own table: the numbers are reproduced only when the muon candidates are left out. This is a 2-track offset of the axis. It does not change any slope b; it changes intercepts a by about 0.004. It also happens to match the CMS 7 TeV definition, which excludes the muon tracks.
The calibration was checked on the same single-file PF sample; I did not skim PF candidates from raw.

## M5 and M7 (quick checks, cache only)

- M5: mean pT per state in the lowest, a middle and the highest activity bin: 14.53 / 14.87 / 15.13, 14.91 / 15.87 / 16.60, 15.07 / 16.47 / 17.71 GeV; 3S-1S 0.60 +- 0.02 to 2.64 +- 0.06, 2S-1S 0.34 +- 0.02 to 1.40 +- 0.04. Matches.
- M7: hadron near a muon over none, 8 < pT < 28: Y(3S)/Y(2S) 0.957 +- 0.004, Y(3S)/Y(1S) 0.942 +- 0.003, Y(2S)/Y(1S) 0.985 +- 0.003; closure with permuted labels 0.994 +- 0.004. Classes S1 to S4: 0.953, 0.959, 0.972, 0.969 +- 0.018. Activity quartiles: 0.949, 0.961, 0.972, 0.963. Matches. Y(3S)/Y(1S) goes from 0.938 +- 0.005 in the lowest quartile to 0.969 +- 0.010 in the highest (2.8 sigma), a little more than the "hint" in the report. The claim about biased relative-error weights was not checked.

## Comparison with published results

I opened the three sources (arXiv:2007.04277, arXiv:2611.13643, arXiv:2606.30959) to check the numbers the report took from notes.

| Comparison in the report | Check | Fair? |
|---|---|---|
| CMS 7 TeV ratios fall 22 +- 3% and 42 +- 4%; here 25.7% and 41.4% "consistent in size" | Numbers are right. The CMS values come from an exponential fit evaluated at the centres of the first and last bins, 3 and 125 corrected tracks. Here it is last over first bin across 14 to 89 reconstructed tracks, roughly 17 to 110 corrected, with pT > 8 instead of 7. | Partly. The same fall over about three quarters of the multiplicity range means a steeper dependence per track here, not agreement. The report's own table says this is not a test; the summary line "consistent in size" is looser. |
| CMS mean N_track 33.9 / 33.0 / 32.0; here 41.3 / 39.7 / 38.5 | Numbers are right. CMS differences are 0.9 and 1.9 corrected tracks; here 1.6 and 2.8 reconstructed. | Fair as stated ("larger differences"). They are about twice as large. |
| CMS: no dependence and equal means (22.4 +- 0.1 for all three) below sphericity 0.55; "reproduced with the same kind of muon-inclusive sphericity" | I reproduce the numbers. The paper text does not say whether the muons enter its sphericity, and its N_track explicitly excludes the muon tracks. | Not established. "Same kind of sphericity" is an assumption. If CMS left the muons out, the opening-angle artefact does not apply to the published result, and only the pT-mix argument remains. That argument stands on its own. |
| ATLAS 13 TeV: 3.6 +- 0.4 and 4.9 +- 1.1 at the lowest pT; here 2.5 and 4.4 at 8-9 GeV | Numbers are right. The ATLAS bin is below 4 GeV, abs(y) < 1.6, particles above 0.5 GeV, corrected and pileup subtracted. | Only as a statement of sign and trend. The two numbers are from different pT regions and should not be read side by side. |
| Campanini: b about -1 to -1.6; R21 nearly flat at 20-50 GeV; "here R21 is still falling (-0.62 +- 0.06)" | His Table 1: b21 = -1.24, -1.41, -1.31, -0.97, -0.34 +- 0.25 and b31 = -1.18, -1.49, -1.60, -1.52, -1.15 +- 0.21 for 7-9 to 20-50 GeV, per corrected track at 7 TeV. | The 20-50 GeV values differ by 1.1 sigma (0.6 after a 0.8 efficiency factor). This is a more precise number, not a disagreement, and should not be called a surprise. Below 15 GeV the slopes here are 10-55% larger before the efficiency factor and at most 25% larger after it; given the range dependence of b found above, this is not a like-for-like test. |
| Campanini jet-like: "almost none"; "not supported at fixed pT" | His fit: -0.06 +- 0.24 and -0.48 +- 0.20 (jet-like), -0.76 +- 0.13 and -0.99 +- 0.10 (isotropic). Here pT-inclusive: -0.00 +- 0.08 and -0.30 +- 0.07 with the muon-inclusive proxy, -0.47 +- 0.06 and -0.89 +- 0.05 with the muon-free one. | Fair. Both of my pT-inclusive values are within 2 sigma of his. At fixed pT below 20 GeV the jet-like slopes are clearly not zero. |
| LHCb | Not opened. | Qualitative only, as stated. |

## What I could not break, and what I could

Could not break: M2 slopes, M3 differences, M4 (i), M5 end points, M7.
Weakened: M4 (ii). It is an indication of a 5-8% lower excited-to-ground ratio in the isotropic class, not 8-12%, and one reasonable construction of the proxy removes most of it.
Corrections to the report: the muon statement in M1; the systematic on the pT-inclusive M3 difference; "same kind of sphericity" for CMS; the R21 20-50 GeV "surprise".

## Not done

- M6 (charmonium).
- The acceptance toy, polarisation, and any efficiency difference between states.
- PF candidates from raw files; the calibration and the proxy validation rest on one Run2016G file.
- Pseudo-experiments for a global significance of M4 (ii).
- The producer's scripts were not read, so I cannot say why the double ratio differs by 0.02 to 0.025 between the two implementations beyond the cell-size effect shown above.

## Files

- Plots: `plots/V_M2_slopes.png`, `plots/V_M3_differences.png`, `plots/V_M4_topology.png`.
- Code: `skim_raw.py`, `reduce.py`, `fitlib.py`, `m2v.py`, `m3v.py`, `m3v_lib.py`, `m4v.py`, `m4b.py`, `m1v.py`, `extras.py`, `ex2.py`, `valid.py`, `iso.py`, `mkplots.py`.
- Logs: `m4v.log`, `m4b_iso.log`, `m4b_rem.log`, `m4raw.log`, `m2raw.log`, `m3raw.log`, `extras.log`.
