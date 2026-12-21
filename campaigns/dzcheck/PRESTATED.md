# dzcheck: mechanism and definitions, written before any ratio was computed (2026-12-21)

## Mechanism (thought through before coding)

1. CMS orders reconstructed vertices by the sum of pT^2 of the objects clustered from their tracks; the first one is "the PV", and Muon_dz, PV_ndof, the charged isolation and the track-jets are all defined relative to it.
   An Upsilon with pT 8-10 GeV brings two muons of 3-6 GeV each (about 40-60 GeV^2) plus whatever its collision produced. With about 19 other collisions in the crossing, one of them often has a larger sum.
   So P(pass) = P(Upsilon vertex ranked first) rises with (i) the muon pT^2 sum, i.e. Upsilon pT, decay angle and, at fixed pT, the Upsilon mass (a heavier state gives harder muons: expect eff(3S) > eff(2S) > eff(1S) by a small amount at fixed pT);
   (ii) the number and hardness of the other tracks of the Upsilon's own collision (its activity); and falls with (iii) the number of competing collisions (PV_npvs).
2. For a failing event PV_ndof, isolation and track-jets describe a different, harder-than-average pileup collision. These are unrelated to the Upsilon state, so admitting them dilutes any dependence on activity; they sit preferentially at high PV_ndof (a vertex that won the ranking).
3. What can bias a ratio between states measured on passing events at fixed measured activity N and fixed pT: only a state dependence of P(pass | N, pT, pileup) that varies with N.
   A plausible one exists: at low own activity the ranking is decided by the muons (mass matters), at high own activity the vertex wins anyway (mass does not matter). That gives eff(2S)/eff(1S) > 1 at low N tending to 1 at high N, which would FAKE A FALL of R21, R31 with N, in the direction of the published effect. Its size is bounded by eff(nS)/eff(1S) - 1 at low N, and it must scale with the failing fraction, i.e. vanish at low pileup and grow at high pileup and low pT.
4. Mean-activity differences (M3) are distorted in a different way: conditioning on "ranked first" removes low-activity events of every state; the truncation changes the means, and changes the differences if the distributions differ in shape. Again this must scale with the failing fraction.
5. Contamination of the passing sample by wrongly associated events: the beam spot is about 3.5 cm long, so an unrelated vertex lies within 0.1 cm with probability of order 0.1/5 = 2% per wrong event: negligible at 0.1 cm, noticeable only for cuts of 0.5 cm and above.

## Definitions (fixed now)

- Sample: cache/quarkonia_v1 MuOnia G+H, 38/38 files; the skim keeps every opposite-sign loose-muon pair, no dz requirement, and stores Muon dz for both muons, PV_ndof, PV_npvs, PV_z, OtherPV_z. Nominal multidiff selection except the dz cut. No re-skim.
- dzmax = max(|dz1|, |dz2|). Cuts scanned: 0.03, 0.05, 0.1 (nominal), 0.2, 0.5 cm, none. "Failing" = dzmax >= 0.1.
- Fit: multidiff md.fit (three peaks CB+Gauss, PDG mass ratios, common scale, exp-quadratic background, tail shape fixed per pT slice from multidiff/shapes.json), unchanged. Candle requirement: Y(1S) at 9.45 GeV in the passing and in the failing sample.
- Pass fraction of state s: eff_s = N_s(pass)/(N_s(pass)+N_s(fail)) from separate fits of the two samples; N_2S = n1*r21 etc.
- pT slices 8-9, 9-11, 11-15, 15-20, 20-50; activity: the 12 PV_ndof quantile edges of the NOMINAL (dz<0.1) 8-50 GeV sample, used unchanged for every cut and every pileup bin; N_trk from the multidiff quadratic map.
- Headline quantities: (a) pT-inclusive last/first bin of R21, R31 and linear slopes b21, b31 (per 10^-3 track) in 8-9, 11-15, 20-50; since the slope depends on intercept also b/a; (b) M3 differences 1S-2S, 1S-3S (md.unfold_means) for 8-50 and 8-9; (d) lead-02b double ratio with the M7 estimator (population weights) and the lead02 weights, 8 ndof quantiles (recomputed per sample, as in lead02) x 8 pT bins.
- Pileup: quartiles of PV_npvs of the no-cut sample; plus the lowest range with enough events (decided from event counts only: PV_npvs <= 10 if it holds > 4% of the events, else the lowest decile).
- Dilution model for loosened cuts: failing events have PV_ndof independent of the state, i.e. R(fail) is flat in PV_ndof at fixed pT. Prediction for a loose cut in activity bin j: R_pred(j) = [N1_pass(j) R_pass(j) + N1_add(j) Rbar_add] / [N1_pass(j) + N1_add(j)], with Rbar_add the activity-integrated ratio of the added events. Tested directly by fitting R of the failing sample versus PV_ndof (slope must be 0 in the model).
- D4: (i) R21, R31 in the 12 activity bins, low versus high pileup half (and lowest versus highest quartile), same pT slice; chi2 of the bin-by-bin double ratio against 1 and its weighted mean; (ii) pair-consistency association |dz1 - dz2| < 0.1 cm regardless of the PV, split into PV-associated (dzmax < 0.1) and other-vertex (dzmax >= 0.1): R21, R31 integrated over activity at the same pT.
- Closures: every ratio of ratios is repeated with the splitting label (pass/fail, pileup half, iso flag) permuted among events inside each pT slice.
- Systematic assigned for the vertex requirement: the larger of (shift between nominal and the extrapolation to pass fraction 1) and (half the spread between the lowest and highest pileup quartile), per headline number.
