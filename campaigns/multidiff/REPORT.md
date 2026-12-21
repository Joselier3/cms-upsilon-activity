# Campaign multidiff: Upsilon and charmonium ratios versus activity, pT and event topology

CMS Open Data, 13 TeV, 2016 G+H, UL NanoAODv9 (MuOnia, Charmonium), validated runs only. Run on 2026-12-20, about 1.5 hours.
Everything here is **detector level and uncorrected**: no tracking-efficiency correction, no acceptance or efficiency correction of the yields, no simulation.
All numbers are ratios of fitted raw yields. Language: "consistent with", "excess", "deficit"; nothing here is a discovery claim.

**Bias found 2026-12-21, after this report was written:** the vertex requirement (both muons within 0.1 cm of the primary vertex) makes the slopes and mean-activity differences below 15 GeV too steep: b21 and b31 by about 13% at 8-9 GeV and 6% at 11-15 GeV, under 1% at 20-50 GeV; intercepts at 8-9 GeV drop 5-7% after correction; the M3 differences shrink by 7-12%. The numbers and tables in this report are **not** corrected. No qualitative conclusion changes. Details and corrected headline values: `../dzcheck/REPORT.md`.

**Revised 2026-12-21 after independent verification** (`verify/VERDICT.md`). Five items were reproduced with code written from scratch (M1, M2, M3, M5, M7), M4 partially, M6 was not checked. Changes made here: the M4 (ii) effect size (smaller in the verifier's hands), the M1 statement about the muons, the M3 systematic, and four comparisons with published results. The text as first written is kept in `REPORT_before_verification.md`.

Nominal definitions (written down before any ratio was looked at):
HLT_Dimuon8_Upsilon_Barrel, 8 < pT < 50 GeV, |y| < 1.2, soft-ID muons, both |dz| < 0.1 cm, 8.7 < m < 11.3 GeV, 14.62M dimuons;
three-peak binned Poisson fit (Crystal Ball + Gaussian per state, PDG mass ratios, common scale, exponential-of-quadratic background), tail shape fixed per pT slice;
pT slices 8-9, 9-11, 11-15, 15-20, 20-50 GeV (fine: 10 slices); activity = 12 quantile bins of PV_ndof (6 inside topology classes);
systematic variations: cubic background, fit range 8.9-11.1, free signal shape, Run G / Run H, low / high pileup, two random halves.
Candles: Y(1S) at 9.4495 GeV (scale 0.9989), sigma 62 MeV, 4.78M Y(1S); J/psi at 3.0940 GeV, sigma 19.9 MeV, 7.94M.

## One-page summary

| Item | What | Headline (stat, then model systematic) | Status |
|---|---|---|---|
| M1 | PV_ndof calibrated against PV-associated charged tracks, pT > 0.4 GeV, abs(eta) < 2.4, on 19,107 Upsilon-trigger events with PF candidates | N_trk = 0.55(0.24) + 0.550(0.003) x PV_ndof; quadratic form used for the axis; spread at fixed ndof 9-12 tracks (25-30%); slope 0.547 / 0.552 in low / high pileup | Works as a relative axis. Not efficiency corrected; calibration sample is one Run2016G file with low pileup |
| M2 | R21, R31, R32 versus N_trk in 5 (and 10) pT slices, binned and linear fits R = a + b N | b21 from -1.94(0.07) at 8-9 GeV to -0.62(0.06) at 20-50 GeV, b31 from -1.82(0.06) to -0.92(0.05), in 10^-3 per track; pT-inclusive last/first bin 0.743(0.005), 0.586(0.006), 0.789(0.009) over N_trk 14 to 89 | Solid. Linear form is a poor description below 15 GeV (convex) |
| M3 | Mean N_trk per state from five mass intervals, versus pT | 1S-2S = 1.61(0.02), 1S-3S = 2.85(0.03), 2S-3S = 1.24(0.04) tracks for 8-50 GeV; 2.52, 4.44, 1.92 at 8-9 GeV falling to 0.58, 1.19, 0.61 at 20-50 GeV; no pileup dependence | Solid |
| M4 | Same ratios in topology classes (transverse-sphericity proxy from track-jets; jet classes), triple-differential table | (i) the multiplicity dependence does **not** vanish in jet-like events at fixed pT. (ii) At fixed pT and N_trk, isotropic / jet-like = 0.919(0.011) for R21 and 0.885(0.018) for R31 with a muon-free sphericity; the verifier finds 0.941(0.008) and 0.910(0.011) with the same definition, about 0.95 / 0.925 in finer cells, and 0.985 / 0.990 for a proxy without the isotropic remainder term. The pre-stated muon-inclusive sphericity is biased by the decay opening angle and is not usable | (i) reproduced. (ii) indication only, 5-8%: pre-stated classifier failed a control, replacement chosen after seeing data, size depends on cell size and on how the proxy is built |
| M5 | Mean Upsilon pT per state versus N_trk, pT > 8 GeV | mean pT(3S) - mean pT(1S) grows from 0.62(0.02) to 2.64(0.06) GeV, 2S - 1S from 0.35(0.02) to 1.41(0.04) GeV | Differences solid; absolute hardening of one state not established (truncated at 8 GeV, pileup-dependent at low N) |
| M6 | psi(2S)/J/psi versus N_trk, pT > 21 GeV, prompt- and nonprompt-enriched, by topology | prompt-enriched slope -0.162(0.016)(0.012) % per track (last/first 0.898(0.012)); nonprompt-enriched -0.040(0.021) % per track; by topology only on 10% of the data, no significant difference between classes | Trend only. Topology part statistically weak |
| M7 | Local-activity double ratio (lead quarkonia-02b) by topology class and activity quartile | Y(3S)/Y(2S), hadron near the muons / none: 0.958(0.004) overall (lead02: 0.9565); 0.953(0.006) jet-like to 0.977(0.010) in the third class; 0.946(0.006) lowest to 0.963(0.012) highest activity quartile | Reproduced; present in every class and quartile, no significant dependence on either |

## M1. Activity axis

Sample: `cache/lead02_pf` (PF candidates for Upsilon-trigger events), matched by run and event to the main skim; PV_ndof is identical in both for 100% of 19,107 events.
Track count: charged PF candidates, abs(eta) < 2.4, pT > 0.5 GeV with abs(dz) < 0.2 cm to the PV, pileup subtracted with a 0.5-1.0 cm sideband; the 0.4-0.5 GeV band has no stored dz, so it uses puppiWeight == 1 scaled by the dz / puppi ratio measured at 0.5-0.6 GeV (1.09).

- Linear: N_trk(pT > 0.4) = 0.55 +- 0.24 + (0.550 +- 0.003) PV_ndof, chi2 46/10. Quadratic (used for the axis): 2.62 + 0.4906 x + 0.00035 x^2, chi2 20/9.
- pT > 0.5 only: slope 0.491. Window abs(dz) < 0.1 / 0.3 cm: slope 0.519 / 0.558. This +-4% is the scale uncertainty of the mapping.
- Spread of N_trk at fixed PV_ndof: 9-12 tracks, about 25-30%; correlation 0.82.
- Pileup: slope 0.547 +- 0.004 (low) and 0.552 +- 0.004 (high); dN/dnpvs at fixed ndof 0.05 +- 0.03, 0.03 +- 0.04, 0.09 +- 0.04 in three ndof ranges; correlation of PV_ndof with PV_npvs about 0.
- The activity range of the 12 quantile bins is N_trk 14 to 89 (means of first and last bin).

Limits: one Run2016G file, median 13 reconstructed vertices against 19 in the full sample; no tracking efficiency or fake-rate correction, so "N_trk" is a reconstructed count, roughly 10-25% below the corrected N_track of the CMS 7 TeV paper at the same true multiplicity (this factor is not measured here). The two muon candidates are **not** included in the count (corrected after verification: the table is reproduced only without them; with them the intercept is 2.57 instead of 0.55 and the slope is unchanged). This matches the CMS 7 TeV definition, which also excludes the muon tracks.

## M2. Ratios versus activity in pT slices

Slopes b in 10^-3 per detector-level track (stat; the model systematic is at most 0.04 except where noted), intercepts a:

| pT [GeV] | a21 | b21 | a31 | b31 | b32 | chi2/ndf (21, 31) |
|---|---|---|---|---|---|---|
| 8-9 | 0.380 | -1.94 +- 0.07 | 0.234 | -1.82 +- 0.06 | -2.84 +- 0.22 | 115/10, 205/10 |
| 9-11 | 0.383 | -1.89 +- 0.05 | 0.246 | -1.93 +- 0.04 | -3.09 +- 0.15 | 195/10, 366/10 |
| 11-15 | 0.404 | -1.70 +- 0.04 | 0.269 | -1.77 +- 0.03 | -2.44 +- 0.11 | 136/10, 333/10 |
| 15-20 | 0.430 | -1.21 +- 0.05 | 0.302 | -1.47 +- 0.04 | -1.91 +- 0.12 | 50/10, 116/10 |
| 20-50 | 0.474 | -0.62 +- 0.06 | 0.355 | -0.92 +- 0.05 | -1.10 +- 0.13 | 7.5/10, 15.5/10 |
| 8-50 | 0.414 | -1.48 +- 0.02 | 0.281 | -1.60 +- 0.02 | -2.05 +- 0.06 | 336/10, 817/10 |

The quoted slope errors are the fit errors and do not cover the non-linearity; the relative slopes b/a are -5.1, -4.9, -4.2, -2.8, -1.3 (R21) and -7.8, -7.8, -6.6, -4.9, -2.6 (R31) in 10^-3 per track. Finest high-pT bin 30-50 GeV: b21 = -0.34 +- 0.14, b31 = -0.58 +- 0.12. The 15-17 GeV fine bin has one unstable fit variant (sys 0.2).
Checks: Run G / H, low / high pileup and random halves agree; slopes with PV_ndof permuted are consistent with zero (largest -0.26 +- 0.13).

Acceptance: a toy with the trigger-like muon cuts gives A(3S)/A(1S) = 1.08-1.13 at 8-9 GeV, 1.05-1.08 at 9-11, about 1.02 at 11-15 and 1.00 above 15 GeV (A(2S)/A(1S) 1.05-1.08 at 8-9). This multiplies a and b by the same factor, so **intercepts and absolute slopes are biased high by up to 13% below 11 GeV, while b/a and any last/first ratio are not affected**, as long as the acceptance does not depend on multiplicity (polarisation is assumed zero in the toy). The verifier did not rerun the toy, but found that requiring both muons above 4.5 GeV moves a21 from 0.382 to 0.393 at 8-9 GeV and leaves b/a unchanged.

Range dependence (from the verifier): because the dependence is convex, a linear slope depends strongly on the fitted range. At 8-9 GeV b21 is -3.08 +- 0.15 for N_trk < 50 and -0.74 above (b31: -3.11 and -0.57). A slope quoted here must not be compared with one fitted over a different multiplicity range without saying so. Above 15 GeV intercepts can be compared with other work at the 1-2% level; efficiency differences between states are not evaluated.

## M3. Mean activity per state

Method: mean of the approximate N_trk in five mass intervals (low sideband, three peaks, high sideband); signal and background fractions from the fit; background mean linear in mass; the 5 x 5 fraction matrix is solved for the per-state means.

| pT [GeV] | 1S-2S | 1S-3S | 2S-3S |
|---|---|---|---|
| 8-50 | 1.61 +- 0.02 (0.04) | 2.85 +- 0.03 (0.06) | 1.24 +- 0.04 |
| 8-9 | 2.52 +- 0.09 | 4.44 +- 0.15 | 1.92 +- 0.17 |
| 9-11 | 2.35 +- 0.06 | 4.35 +- 0.10 | 1.99 +- 0.11 |
| 11-15 | 1.92 +- 0.04 | 3.43 +- 0.06 | 1.51 +- 0.07 |
| 15-20 | 1.22 +- 0.05 | 2.32 +- 0.06 | 1.11 +- 0.07 |
| 20-50 | 0.58 +- 0.05 | 1.19 +- 0.06 | 0.61 +- 0.07 |

Means for 8-50 GeV: 41.3, 39.7, 38.5 tracks. High-minus-low pileup differences are all consistent with zero; random halves and permuted activity pass.
A null on PV_npvs fails for the pT-inclusive sample (-0.074 +- 0.007, a pT-luminosity correlation through the trigger) and passes inside each pT slice (at most 2 sigma); pT-inclusive numbers should therefore be read with the pT mix in mind.
Verification: a second method that needs no model of the background activity (yields fitted in 24 activity bins) agrees within 0.12 tracks everywhere. The verifier's pT-inclusive values are 0.03-0.05 lower with a different signal shape, so the systematic on 1S-2S is 0.04, not the 0.01 first quoted.

## M4. Topology

Classifiers:
- Sphericity proxy: linearised transverse sphericity of the stored track-jets (SoftActivityJet, pT > 1 GeV, at most 6 stored) plus an isotropic term for the remaining scalar sum. Classes S1 < 0.55 (jet-like, proxy boundary matched in quantiles to the true boundary), S2, S3, S4 > 0.85 (isotropic).
- Jets: J0 no jet with pT > 20 GeV away from the muons (58%), JA at least one such jet back-to-back with the Upsilon (33%), JO jets but none away (9%).

Validation on the PF sample (truth = charged PV tracks, pT > 0.5 GeV):

| Proxy | Spearman with truth | class purity S1/S2/S3/S4 |
|---|---|---|
| muon-inclusive (pre-stated nominal) | 0.84 | 80 / 58 / 59 / 58 % |
| Upsilon as one object, muons removed | 0.86 | 83 / 56 / 56 / 53 % |
| recoil only | 0.70 | |

Migration between neighbouring classes is about 40%, so any class dependence is diluted.

**Failure of the pre-stated classifier.** With the muons inside the tensor, the sphericity depends on the opening angle of the two muons, which depends on the mass. At fixed fine pT and N_trk it gives S4/S1 = 1.108 +- 0.017 (R21) and 1.190 +- 0.022 (R31), but a control built from the mass sidebands predicts 1.064 and 1.104 of the same sign and the chi2 between cells is 300-480 for about 45 cells. It is an artefact to first order and is not used for conclusions. The replacement ("Upsilon as one object": the dimuon enters as a single vector, track-jets matched to the muons removed) was introduced after seeing this. Its sideband control is 0.996 / 0.994.

(i) Does the multiplicity dependence weaken or vanish in jet-like events?
- pT-inclusive, pre-stated proxy: b21 = -0.004 +- 0.083, b31 = -0.31 +- 0.07 in S1 against -1.48 +- 0.05, -1.50 +- 0.04 in S4. This reproduces the published "no dependence in jet-like events" pattern.
- At fixed pT it is not there: S1 slopes -1.73 +- 0.25 / -1.74 +- 0.21 at 11-15 GeV (pre-stated proxy); with the muon-free proxy -2.71 +- 0.31 / -2.99 +- 0.27 (8-9), -2.44 +- 0.20 / -2.90 +- 0.17 (9-11), -2.02 +- 0.13 / -2.35 +- 0.11 (11-15), -1.12 +- 0.13 / -1.73 +- 0.11 (15-20), -0.13 +- 0.11 / -0.63 +- 0.09 (20-50).
- So the flatness of the pT-inclusive jet-like sample comes from the pT mix (jet-like events are the high-pT ones, where the slope is small, and inside a class pT rises with N_trk) together with the opening-angle bias. In this dataset the dependence weakens with pT, not with jet-likeness. Slopes are steeper in S1 than in S4 at the same pT, but the classes cover different N_trk ranges and the dependence is convex, so that comparison is not clean.
- Verification: reproduced on the cache and on an independent raw skim. The -0.13 +- 0.11 at 20-50 GeV is itself diluted by the pT mix (mean pT rises from 25.4 to 29.6 GeV across activity inside that slice); in finer bins the jet-like b21 is -0.53 +- 0.16 (20-25), -0.50 +- 0.21 (25-30), -0.38 +- 0.20 (30-50). With the muon-free proxy the pT-inclusive jet-like slopes are reduced but not zero (-0.47 +- 0.06, -0.89 +- 0.05); the exact zero appears only with the muons in the tensor.
- Jets, pT-inclusive: J0 -1.79 +- 0.03 / -1.86 +- 0.02, JA -1.46 +- 0.06 / -1.55 +- 0.05; at 20-50 GeV J0 -0.86 +- 0.09 / -1.16 +- 0.07, JA -0.71 +- 0.10 / -0.95 +- 0.08. Present in both.

(ii) Does a topology dependence survive at fixed pT and fixed activity? Double ratios R(class)/R(S1) averaged over cells of 10 pT x 6 activity bins (weights from cell populations), muon-free proxy:

| | R21 | R31 | R32 | sideband control | labels permuted (closure) |
|---|---|---|---|---|---|
| S2/S1 | 0.957 +- 0.005 | 0.940 +- 0.007 | 0.981 +- 0.007 | 0.999 / 0.999 | 1.003 +- 0.004 / 1.003 +- 0.005 |
| S3/S1 | 0.939 +- 0.006 | 0.921 +- 0.009 | 0.979 +- 0.011 | 0.996 / 0.993 | 1.009 +- 0.005 / 0.996 +- 0.007 |
| S4/S1 | 0.919 +- 0.011 (0.003) | 0.885 +- 0.018 (0.013) | 0.955 +- 0.021 | 0.996 / 0.994 | 1.010 +- 0.009 / 0.989 +- 0.015 |

- Present in every pT slice with enough events (S4/S1 R21 0.90 +- 0.03, 0.90 +- 0.02, 0.95 +- 0.02, 0.93 +- 0.03 for 8-9, 9-11, 11-15, 15-20 GeV). Not measurable for S4 at 20-50 GeV.
- Residual multiplicity inside the six activity bins: the isotropic class sits 2.5 tracks higher on average, worth 0.990 / 0.984; corrected S4/S1 = 0.929 / 0.899. On the PF sample the true track count at fixed PV_ndof and pT differs between these classes by +0.03 +- 0.26 tracks, so the finite resolution of the axis does not produce it.
- The recoil-only proxy gives the same sign and size (S4/S1 0.922 +- 0.008 / 0.892 +- 0.010, control 0.983 / 0.973).
- The chi2 between cells is 64/29 to 116/56, so the stat errors of the averages are too small by a factor of about 1.4-1.5; with that, and after the residual-multiplicity correction, the S4/S1 deficits are about 4 standard deviations each and S2/S1 and S3/S1 about 6, before trials. The classifier was changed once after seeing data and four classifiers were examined; the limiting uncertainty is the classifier, not statistics.
- **Verification weakened this result.** With independent code and the same definition: S4/S1 = 0.941 +- 0.008 (R21), 0.910 +- 0.011 (R31), 0.966 +- 0.012 (R32). The deficit shrinks as cells get finer (R21 0.931, 0.941, 0.948 and R31 0.886, 0.910, 0.923 for 20, 60 and 120 cells), so part of the number above is residual multiplicity and pT inside the cells; best estimate 0.95 / 0.925. A proxy without the isotropic remainder term gives 0.985 +- 0.009 / 0.990 +- 0.014, so much of the signal comes from scalar pT outside the six leading track-jets, a measure of diffuse soft activity. The sign is the same in both random halves, both pileup halves, at abs(y) < 0.6, and with no hadron near either muon (so it is not the lead quarkonia-02b effect). R32 stays near 1. No global significance was computed by either side.
- Reading: at the same pT and reconstructed multiplicity, events in which the activity is spread isotropically have about 5-8% lower excited-to-ground ratios than events dominated by the Upsilon and one recoil. This variable is correlated with the scalar pT sum of the rest of the event relative to the Upsilon pT; the result does not separate "shape" from "how much pT flows in the underlying event".
- Jets: JA/J0 = 1.082 +- 0.006 (0.009) / 1.092 +- 0.009, but the sideband control already gives 1.028 / 1.044 and the true track count differs by +2.1 tracks at fixed ndof. Not clean; no claim.

Mean activity per state in classes (M3 method): with the pre-stated proxy the jet-like, pT-inclusive differences vanish (1S-2S +0.01 +- 0.04, 1S-3S +0.15 +- 0.05), as in the published 7 TeV result, but at fixed pT they are still there (11-15 GeV: 0.69 +- 0.11 and 1.08 +- 0.16). Muon-free proxy, jet-like: 0.18 +- 0.03 and 0.47 +- 0.03 pT-inclusive; 1.02 +- 0.11 / 1.83 +- 0.17 at 8-9 GeV, 0.78 +- 0.05 / 1.42 +- 0.07 at 11-15, 0.07 +- 0.05 / 0.41 +- 0.06 at 20-50; isotropic class 1.48 +- 0.10 / 2.63 +- 0.16 pT-inclusive. Jets: J0 1.77 +- 0.03 / 3.08 +- 0.03, JA 1.65 +- 0.07 / 2.82 +- 0.09.

## M5. Mean pT per state versus activity

For 8 < pT < 50 GeV, over N_trk 14 to 89: mean pT 14.52 to 15.08 GeV (1S), 14.87 to 16.48 (2S), 15.15 to 17.72 (3S). Differences 2S-1S 0.35 +- 0.02 to 1.41 +- 0.04 GeV, 3S-1S 0.62 +- 0.02 to 2.64 +- 0.06 GeV; slope of 3S-1S 0.0312 +- 0.0006 GeV per track (0.0189 for 8-30 GeV). Stable against pileup, run period and random halves.

Limits: the trigger removes everything below 8 GeV, where most of the cross-section is; these are means of a truncated spectrum and cannot be compared with a full mean pT. The mean pT of the Y(1S) alone differs between pileup halves by 1.1 GeV in the lowest activity bin, so the sign of the trend of a single state is not established. The differences between states are the same statement as the pT dependence of the slopes in M2, seen from the other side.

## M6. Charmonium

J/psi from HLT_Dimuon20_Jpsi, psi(2S) from HLT_Dimuon13_PsiPrime (different prescales: only the trend is meaningful), pT > 21 GeV, abs(y) < 1.2.

Full skim (7.94M J/psi, 383k psi(2S)), slope of the ratio relative to its mean, % per track, over N_trk 16 to 84:
- all: -0.134 +- 0.011 (chi2 20.5/6); last/first 0.911 +- 0.008
- prompt-enriched: -0.162 +- 0.016 (sys 0.012; chi2 28.8/6, error scaled 0.034); last/first 0.898 +- 0.012; Run G / H -0.181 / -0.157, low / high pileup -0.170 / -0.165, random halves -0.151 / -0.183
- nonprompt-enriched: -0.040 +- 0.021; last/first 0.966 +- 0.016
- by number of jets (pT > 15 GeV, includes the jet of the J/psi): prompt slope -0.27 +- 0.13 (at most 1 jet, 4% of events), -0.10 +- 0.04 (2 jets), -0.147 +- 0.017 (3 or more). No significant difference.

Topology (sphericity proxy and jet classes) needs branches that were not in the existing skim. The re-skim reached 13.9M of about 133M events (9 of 69 files, 10%) at the available network speed: 862k J/psi, 42k psi(2S). Prompt-enriched slopes, % per track:
jet-like S1 (muon-free proxy, 65% of events) -0.23 +- 0.08; S2 -0.24 +- 0.11; S3+S4 -0.00 +- 0.16; no jet -0.08 +- 0.09; back-to-back jet -0.15 +- 0.07.
All classes are compatible with the inclusive slope and with each other within 1.5 sigma. The proxy boundaries were validated only on Upsilon events (at pT > 21 GeV the quarkonium dominates the tensor and two thirds of the events are "jet-like"); in-sample terciles give -0.53 +- 0.13, -0.21 +- 0.11, -0.17 +- 0.09.

## M7. Local-activity double ratio by topology and activity

Definition as in lead quarkonia-02b: 8 < pT < 28 GeV, B = at least one PV charged hadron in the muon isolation cones, A = none; double ratio B/A per cell of PV_ndof x pT.

| Split | Y(2S)/Y(1S) | Y(3S)/Y(1S) | Y(3S)/Y(2S) | closure Y(3S)/Y(2S) |
|---|---|---|---|---|
| all | 0.985 +- 0.003 | 0.944 +- 0.004 | 0.958 +- 0.004 (0.002) | 1.003 +- 0.006 |
| muon-free S1 jet-like | 0.981 +- 0.004 | 0.934 +- 0.005 | 0.953 +- 0.006 | 1.001 +- 0.008 |
| S2 | 0.982 +- 0.005 | 0.942 +- 0.007 | 0.960 +- 0.008 | 1.005 +- 0.012 |
| S3 | 0.984 +- 0.007 | 0.960 +- 0.010 | 0.977 +- 0.010 | 0.979 +- 0.014 |
| S4 isotropic (5 cells only) | 0.964 +- 0.024 | 0.959 +- 0.035 | 0.997 +- 0.039 | not available |
| J0 no jet | 0.985 +- 0.003 | 0.945 +- 0.004 | 0.959 +- 0.004 | 1.003 +- 0.005 |
| JA back-to-back jet | 0.974 +- 0.010 | 0.924 +- 0.013 | 0.952 +- 0.014 | 0.963 +- 0.023 |
| N_trk about 20 (lowest quartile) | 0.984 +- 0.005 | 0.930 +- 0.006 | 0.946 +- 0.006 | 0.999 +- 0.006 |
| about 34 | 0.982 +- 0.005 | 0.942 +- 0.007 | 0.959 +- 0.007 | 1.005 +- 0.009 |
| about 47 | 0.981 +- 0.006 | 0.953 +- 0.008 | 0.973 +- 0.009 | 1.008 +- 0.012 |
| about 71 (highest quartile) | 1.005 +- 0.008 | 0.967 +- 0.012 | 0.963 +- 0.012 | 0.989 +- 0.022 |

The deficit is present in all classes and quartiles that have enough cells. Lowest against highest quartile differ by 1.3 sigma, lowest against third quartile by 2.5 sigma, S1 against S3 by 2.0 sigma: at most a hint that the deficit shrinks with activity, no significant dependence on topology or activity. The splits are one-dimensional (class, or quartile); a joint class x quartile grid was not run. The lead02 relative-error weights give the same numbers within 0.003 but showed a closure bias of 2-4% in small splits, so population weights are primary here; both are in the table file.

## Comparison with published results

Published numbers were first taken from the campaign brief and survey notes; the verifier then opened arXiv:2007.04277, arXiv:2611.13643 and arXiv:2606.30959 and confirmed the numbers. The "Reading" column below is revised after that check. None of the comparisons is like-for-like in the multiplicity definition.

| Published | Their result | Here | Reading |
|---|---|---|---|
| CMS 7 TeV (pT > 7 GeV, abs(y) < 1.2, efficiency-corrected N_track pT > 0.4, abs(eta) < 2.4) | R21 and R31 fall by 22 +- 3 % and 42 +- 4 % from the lowest to the highest multiplicity bin | 13 TeV, pT 8-50: fall of 25.7 +- 0.5 % and 41.4 +- 0.6 % over detector-level N_trk 14 to 89 | Not a like-for-like agreement. The CMS values come from an exponential fit evaluated at 3 and 125 corrected tracks; ours is last over first bin across 14 to 89 reconstructed tracks (roughly 17 to 110 corrected), pT > 8 instead of 7. A similar fall over about three quarters of the range means a steeper dependence per track here |
| CMS 7 TeV | mean N_track 33.9 / 33.0 / 32.0 for 1S / 2S / 3S, about one track per state | 41.3 / 39.7 / 38.5: differences 1.6 and 2.9, pT-inclusive above 8 GeV | Same ordering; differences about twice as large (CMS 0.9 and 1.9 corrected tracks; different energy, pT range, track definition) |
| CMS 7 TeV | no multiplicity dependence and equal mean multiplicities for sphericity < 0.55 | reproduced with a muon-inclusive sphericity and pT-inclusive sample (b21 = 0.00 +- 0.08; differences +0.01 +- 0.04, +0.15 +- 0.05); **not** there at fixed pT, and the muon-inclusive sphericity fails a sideband control | The published pattern is reproduced, and in this dataset it is explained by the pT mix; with a muon-inclusive classifier the decay-angle dependence adds to it. The CMS paper does not say whether the muons enter its sphericity (its N_track excludes them), so the decay-angle part is an assumption about their method and may not apply. The pT-mix argument stands without it. Whether it applies to the 7 TeV analysis (tracks, unfolded) cannot be told from here |
| ATLAS 13 TeV (charged particles 0.5 < pT < 10 GeV, abs(eta) < 2.5, corrected) | Y(1S) events have 3.6 +- 0.4 and 4.9 +- 1.1 more charged particles than Y(2S) and Y(3S) at the lowest Upsilon pT (29.5 +- 0.7 for the 1S); difference shrinks with pT and stays positive | 2.5 +- 0.1 and 4.4 +- 0.15 tracks at 8-9 GeV, falling to 0.58 +- 0.05 and 1.19 +- 0.06 at 20-50 GeV, uncorrected and with the pT > 0.4 threshold | Same sign and same pT trend only. The ATLAS numbers are for Upsilon pT below 4 GeV, abs(y) < 1.6, corrected and pileup subtracted; this sample starts at 8 GeV. The two sets of numbers are from different pT regions and must not be read side by side |
| LHCb 13 TeV (forward) | ratios fall with multiplicity, more at low pT | same qualitative pattern at central rapidity for pT > 8 GeV | Qualitative only |
| Campanini (fit of R = a + b N to CMS-type data) | b21, b31 about -1 to -1.6 x 10^-3 per track; R21 nearly flat at 20-50 GeV while R31 still falls; almost no dependence in jet-like events | b from -1.9 at 8-9 GeV to -0.6 / -0.9 at 20-50 GeV per detector-level track; at 30-50 GeV b21 = -0.34 +- 0.14, b31 = -0.58 +- 0.12; jet-like at fixed pT not flat | His Table 1: b21 = -1.24, -1.41, -1.31, -0.97, -0.34 +- 0.25 and b31 = -1.18, -1.49, -1.60, -1.52, -1.15 +- 0.21 (7-9 to 20-50 GeV, per corrected track, 7 TeV). Same ordering (R31 keeps falling where R21 flattens). At 20-50 GeV our b21 is 1.1 sigma from his: a more precise number, not a tension. Below 15 GeV ours are 10-55% larger before an efficiency factor (about 0.75-0.9, unmeasured) and at most 25% larger after; given the range dependence of b this is not a like-for-like test. His jet-like fit (-0.06 +- 0.24, -0.48 +- 0.20) agrees with our pT-inclusive values within 2 sigma; at fixed pT below 20 GeV the jet-like slopes are clearly not zero |
| Earlier in this project (quarkonia-01, -04, -02b) | last/first 0.742 +- 0.006, 0.573 +- 0.007; prompt psi(2S)/J/psi last/first 0.898 +- 0.012; double ratio 0.9565 +- 0.0041 | 0.743 +- 0.005, 0.586 +- 0.006; 0.898 +- 0.012; 0.958 +- 0.004 | Reproduced with independent code paths for the Upsilon |

## What this does and does not establish

Establishes, at detector level, for 2016 G+H:
- a usable linear map from PV_ndof to a CMS-like reconstructed track count, independent of pileup at the level tested (M1);
- the dependence of R21, R31, R32 on activity in five and ten pT slices with slopes in per-track units, and that it weakens steadily with pT but is still non-zero at 20-50 GeV for both ratios (M2);
- mean-activity differences between the states that shrink with pT and stay positive up to 50 GeV (M3);
- that the excited states have a harder truncated pT spectrum at higher activity relative to the Y(1S) (M5);
- that in this dataset the "no dependence in jet-like events" pattern is a property of the pT-inclusive sample and of a sphericity that contains the decay muons, not of jet-like events at fixed pT (M4);
- that the local-activity deficit of lead quarkonia-02b does not depend strongly on topology or activity (M7). The verifier finds Y(3S)/Y(1S) going from 0.938 +- 0.005 in the lowest activity quartile to 0.969 +- 0.010 in the highest (2.8 sigma), a little more than a hint.

Indicates, but does not establish:
- a roughly 5-8% lower excited-to-ground ratio in isotropic than in jet-like events at fixed pT and reconstructed multiplicity (M4; revised down from 4-12% after verification, and one reasonable construction of the proxy removes most of it). The classifier was replaced after the pre-stated one failed; class purity is 53-83%; the errors need a factor of about 1.4 for cell-to-cell scatter; "shape" is not separated from the pT sum of the rest of the event. It needs a pre-registered repeat on other data (2016 B-F or 2017-18) or with real tracks.

Does not establish:
- any corrected cross-section ratio, corrected multiplicity, or absolute intercept below 15 GeV (acceptance up to 13% between states);
- anything below pT = 8 GeV (Upsilon) or 21 GeV (charmonium), where most of the published effect is;
- a cause. Feed-down from chi_b states, comover-type break-up and plain kinematic correlations between pT, recoil and multiplicity are not separated by any of these measurements;
- a topology dependence for charmonium (only 10% of the data could be re-read with jets).

Not done: efficiency correction of the track count (needs simulation or tracks for many more events); PF-based calibration on more than one file or at high pileup; sphericity from real tracks in the full sample (NanoAOD stores only six track-jets); charmonium topology on the full sample (network: about 1 MB/s; the chunked skim `skim_psi2.py` is resumable from `cache/multidiff_psi`); a joint topology x activity grid for M7; polarisation variations of the acceptance toy; global significance for the M4 double ratio by pseudo-experiments.

## Tables (`campaigns/multidiff/tables/`)

- `M1_ndof_to_ntrack.csv`, `M1_mapping_fits.csv`
- `M2_ratios_binned.csv`, `M2_linear_fits.csv`, `M2_ratios_pt_inclusive.csv`, `M2_toy_acceptance_ratios.csv`
- `M3_mean_activity_per_state.csv`
- `M4_sphericity_validation.csv`, `M4_ratios_triple_differential.csv`, `M4_linear_fits_by_topology.csv`, `M4_topology_double_ratio_fixed_pt.csv`, `M4_topology_double_ratio_residual_multiplicity.csv`, `M4_true_multiplicity_at_fixed_ndof.csv`, `M4_mean_activity_per_state_by_topology.csv`
- `M5_mean_pt_per_state.csv`, `M5_mean_pt_linear_fits.csv`
- `M6_charmonium_slopes.csv`, `M6_charmonium_points.csv`
- `M7_local_activity_double_ratio.csv`

Plots in `plots/`: `candle_upsilon.png`, `M1_calibration_M4_validation.png`, `M2_ratios_vs_activity.png`, `M3_M5_means.png`, `M4_ratios_by_topology.png`, `M4_triple_differential.png`, `M6_charmonium.png`, `M7_local_activity.png`.
Code: `md.py` (common), `topo.py`, `reduce_ups.py`, `m1_*.py`, `t_candle.py`, `m2.py`, `m2_incl.py`, `acc_toy.py`, `m3.py`, `m4.py`, `m4_resid.py`, `m4_trueN.py`, `m6.py`, `skim_psi2.py`, `reduce_psi.py`, `m7.py`.
