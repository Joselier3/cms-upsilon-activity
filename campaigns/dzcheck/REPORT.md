# Campaign dzcheck: does the vertex requirement on the muons bias the Upsilon results?

CMS Open Data, 13 TeV, 2016 G+H, UL NanoAODv9 (MuOnia), validated runs only. Run on 2026-12-21, about 80 minutes.
Sample: `cache/quarkonia_v1` (38 of 38 files, 100% of the luminosity). The skim keeps events failing the cut and stores Muon dz for both muons, PV_ndof, PV_npvs, PV_z and OtherPV_z, so **nothing was re-skimmed**. Reduced without any dz requirement to `cache/dzcheck_v1/part{0,1,2}.npz`: 18,989,806 dimuons with the nominal multidiff selection otherwise (HLT_Dimuon8_Upsilon_Barrel, soft-ID muons, abs(y) < 1.2, 8 < pT < 50 GeV, 8.7 < m < 11.3 GeV); 14,615,466 pass both abs(dz) < 0.1 cm, identical to the multidiff sample.
Fit code: `multidiff/md.py` unchanged. Mechanism and definitions written before any ratio was computed: `PRESTATED.md`. The mechanism test of D4 (iii) was added after D1-D4 had been seen; its definition and closure were fixed before it was run.
Everything is detector level and uncorrected; no simulation.

## Short answer

**The results survive, but they are not unbiased: the vertex requirement makes the activity dependence too steep at low pT by a measurable amount, and the multidiff report does not list this.**
The falls of the ratios with activity, the mean-activity differences and the jet-like slopes are all still there at the lowest pileup, with a tighter cut, and after correcting for the bias. The local-activity double ratio of lead quarkonia-02b is not affected at all.
Size of the bias (direction: it fakes a fall): about 13% of the slopes b21, b31 at 8-9 GeV, 6% at 11-15 GeV, under 1% at 20-50 GeV; 0.018 and 0.022 on the pT-inclusive last/first ratios (0.743 and 0.586 become 0.76 and 0.61); 8% of the pT-inclusive mean-activity differences and 12% at 8-9 GeV.

## D6. Verdict table

"Corrected" = after dividing out the predicted selection bias of D4 (iii) (two parametrisations; the spread is in brackets). "Pileup extrapolation" = straight-line extrapolation of five pileup bins to pass fraction 1 (D3): model independent but statistically weak. Systematic = what I would assign if the number is quoted uncorrected (one-sided, towards a weaker effect), or the uncertainty of the correction if it is applied (about 30% of the shift).

| Published number | Nominal here | Cut 0.03 / 0.05 / 0.2 cm | Lowest / highest pileup quartile | Pileup extrapolation | Corrected | Verdict | Systematic for the vertex requirement |
|---|---|---|---|---|---|---|---|
| R21 last/first, pT 8-50 (0.743 +- 0.005) | 0.7431 +- 0.0052 | 0.741 / 0.743 / 0.745 | 0.756 +- 0.009 / 0.736 +- 0.011 | 0.771 +- 0.023 | 0.761 (0.758) | shifts by +0.018 (fall 25.7% becomes 24%) | +0.018 one-sided, or +-0.006 after correction |
| R31 last/first, pT 8-50 (0.586 +- 0.006) | 0.5859 +- 0.0060 | 0.584 / 0.586 / 0.587 | 0.603 +- 0.011 / 0.590 +- 0.013 | 0.614 +- 0.027 | 0.608 (0.604) | shifts by +0.020 (fall 41% becomes 39%) | +0.021, or +-0.007 |
| b21, 8-9 GeV (-1.94 +- 0.07) | -1.94 +- 0.07 | -1.98 / -1.97 / -1.91 | -1.83 +- 0.12 / -1.86 +- 0.18 | -1.73 +- 0.35 | -1.69 (-1.69) | shifts by +0.25 (13% less steep) | +0.25, or +-0.08 |
| b31, 8-9 GeV (-1.82 +- 0.06) | -1.81 +- 0.06 | -1.87 / -1.85 / -1.78 | -1.81 +- 0.10 / -1.66 +- 0.15 | -1.98 +- 0.30 | -1.60 (-1.59) | shifts by +0.22 (12%) | +0.22, or +-0.07 |
| b21, 11-15 GeV (-1.70 +- 0.04) | -1.70 +- 0.04 | -1.71 / -1.70 / -1.68 | -1.69 +- 0.07 / -1.80 +- 0.09 | -1.55 +- 0.16 | -1.59 (-1.60) | shifts by +0.10 (6%) | +0.10, or +-0.03 |
| b31, 11-15 GeV (-1.77 +- 0.03) | -1.77 +- 0.03 | -1.77 / -1.77 / -1.75 | -1.71 +- 0.06 / -1.72 +- 0.07 | -1.73 +- 0.14 | -1.67 (-1.67) | shifts by +0.10 (5%) | +0.10, or +-0.03 |
| b21, 20-50 GeV (-0.62 +- 0.06) | -0.62 +- 0.06 | -0.63 / -0.63 / -0.62 | -0.54 +- 0.11 / -0.56 +- 0.12 | -0.73 +- 0.16 | -0.62 | stable | 0.01 |
| b31, 20-50 GeV (-0.92 +- 0.05) | -0.92 +- 0.05 | -0.93 / -0.92 / -0.92 | -0.92 +- 0.09 / -0.90 +- 0.10 | -0.92 +- 0.14 | -0.91 | stable | 0.01 |
| M3 1S-2S, 8-50 (1.61 +- 0.02 +- 0.04) | 1.612 +- 0.025 | 1.616 / 1.612 / 1.607 | 1.53 +- 0.05 / 1.68 +- 0.05 | 1.43 +- 0.11 | 1.48 (1.49) | shifts by -0.13 (8%) | -0.13 one-sided, or +-0.04 |
| M3 1S-3S, 8-50 (2.85 +- 0.03 +- 0.06) | 2.847 +- 0.034 | 2.855 / 2.845 / 2.846 | 2.75 +- 0.06 / 2.85 +- 0.07 | 2.60 +- 0.15 | 2.63 (2.66) | shifts by -0.20 (7%) | -0.20, or +-0.06 |
| M3 1S-2S, 8-9 (2.52 +- 0.09) | 2.52 +- 0.09 | 2.56 / 2.54 / 2.50 | 2.38 +- 0.16 / 2.52 +- 0.22 | 2.24 +- 0.45 | 2.20 (2.24) | shifts by -0.30 (12%) | -0.30, or +-0.10 |
| M3 1S-3S, 8-9 (4.44 +- 0.15) | 4.44 +- 0.15 | 4.53 / 4.46 / 4.39 | 4.23 +- 0.25 / 4.52 +- 0.36 | 4.20 +- 0.72 | 3.93 (3.99) | shifts by -0.48 (11%) | -0.48, or +-0.15 |
| M4 (i) jet-like slopes at fixed pT, e.g. -2.71 / -2.99 at 8-9, -2.02 / -2.35 at 11-15, -0.13 / -0.63 at 20-50 | reproduced exactly | identical within 0.03 for 0.05 and 0.2 cm | low / high pileup halves agree within errors in all five slices | not fitted | not computed separately; the same 5-13% reduction below 15 GeV is expected | conclusion stable ("does not vanish in jet-like events at fixed pT") | as for b21, b31 in the same slice |
| Lead quarkonia-02b, Y(3S)/Y(2S) double ratio (0.957 / 0.958 +- 0.004) | 0.9579 +- 0.0039 (lead02 weights 0.9563) | 0.9585 / 0.9580 / 0.9580 | 0.958 +- 0.006 / 0.956 +- 0.009 | 0.955 +- 0.019 | 0.959 (predicted bias 0.9989 +- 0.0003) | stable | 0.002 |

Does any conclusion of `campaigns/multidiff/REPORT.md` or of lead-02 change?
- **No qualitative conclusion changes.** R21 and R31 fall with activity in every pT slice, more weakly at high pT; the excited states sit at lower mean activity; the dependence is present in jet-like events at fixed pT; the local-activity effect is there.
- **Numbers below 15 GeV should be quoted with the systematic above, or corrected.** The M2 statement "low / high pileup agree" is true at its precision but hid the effect; the M3 statement "no pileup dependence" likewise.
- **The pT dependence of the slopes is slightly overstated**, because the bias is largest where the cut is least efficient: b21(8-9)/b21(20-50) goes from 3.1 to 2.7; the relative slopes b/a for R21 go from -5.1, -4.9, -4.2, -2.8, -1.3 to -4.7, -4.6, -4.0, -2.7, -1.3 (10^-3 per track), for R31 from -7.8, -7.8, -6.6, -4.9, -2.6 to -7.3, -7.5, -6.4, -4.7, -2.6.
- **Intercepts**: a21 at 8-9 GeV 0.380 becomes 0.361, a31 0.234 becomes 0.218 (5-7% lower); 2% at 11-15 GeV; unchanged above 20 GeV.
- The sentence in the polarisation report that the cut "keeps up to 1.5% more Y(2S) and Y(3S)" is an activity-integrated number in which two opposite effects nearly cancel; at the lowest activity the preference is 5% (2S) and 8% (3S) at 8-9 GeV.
- M5 (mean pT per state versus activity) was not rechecked; the same bias acts on it (see "not done").

## Mechanism, as found

- The PV is the vertex with the largest sum of pT^2. PV_score exceeds the muons' pT1^2 + pT2^2 in 99.7% of passing events, so the muons count. In 91% of failing events with consistent muons the dimuon z matches one of the three stored other vertices (second stored entry 70%, third 22%; the first stored entry sits within 13 micrometres of PV_z in this skim, origin not investigated).
- A heavier state has harder muons at the same Upsilon pT: pT1^2 + pT2^2 is larger by 4.0 GeV^2 (2S) and 6.4 GeV^2 (3S) on a mean of 74 GeV^2 at 8-9 GeV. That only helps the vertex win the ranking when the rest of its collision is quiet; with many tracks of its own it wins anyway.
- So the cut favours Y(2S) and Y(3S) at low activity and not at high activity, which fakes a fall of the ratios. Integrated over activity this is hidden, because Y(1S) has more activity and gains from that by a similar amount (eff(2S)/eff(1S) = 1.005 +- 0.003 at 8-9 GeV).

## D1. Pass fraction per state

Separate three-peak fits to passing and failing events. Y(1S) is found at 9.4493-9.4505 GeV in the passing and 9.4484-9.4522 GeV in the failing samples of all slices, widths 61-64 MeV in both. `tables/D1_pass_fraction_per_state.csv`, `plots/D1_pass_fraction.png`.

| pT [GeV] | eff(1S) | eff(2S)/eff(1S) | eff(3S)/eff(1S) | closure (pass label permuted) |
|---|---|---|---|---|
| 8-9 | 0.5354 +- 0.0007 | 1.0050 +- 0.0029 | 0.9938 +- 0.0044 | 0.9993 +- 0.0024, 1.0018 +- 0.0036 |
| 9-11 | 0.5926 +- 0.0005 | 1.0071 +- 0.0019 | 1.0043 +- 0.0027 | 0.9997, 1.0007 |
| 11-15 | 0.7102 +- 0.0004 | 1.0063 +- 0.0011 | 1.0061 +- 0.0015 | 1.0017, 1.0010 |
| 15-20 | 0.8580 +- 0.0004 | 1.0037 +- 0.0009 | 1.0017 +- 0.0011 | 1.0012, 1.0023 |
| 20-50 | 0.9575 +- 0.0003 | 1.0021 +- 0.0005 | 1.0018 +- 0.0006 | 1.0015, 1.0016 |
| 8-50 | 0.7135 +- 0.0002 | 1.0308 +- 0.0006 | 1.0471 +- 0.0008 | 1.0187, 1.0318 |

- The pT-inclusive 3% and 5% are almost entirely the pT mix (the closure, permuted inside ten fine pT slices, already gives 1.019 and 1.032; the wide slices 15-20 and 20-50 have closures of 1.001-1.002 for the same reason). In fine slices the ratios are 1.000-1.008 (2S) and 0.994-1.007 (3S). Free signal shape and cubic background change them by at most 0.002.
- Versus pileup (bins of PV_npvs: up to 10, 11-15, 16-19, 20-23, 24 and more): eff(1S) at 8-9 GeV 0.743, 0.632, 0.550, 0.494, 0.418; at 11-15 GeV 0.854, 0.785, 0.729, 0.683, 0.615; at 20-50 GeV 0.984, 0.974, 0.964, 0.956, 0.933. The log of the pass fraction is close to linear in PV_npvs and extrapolates to zero near PV_npvs = 1. eff(2S)/eff(1S) rises with pileup: 0.999 to 1.006-1.011 at 8-9 GeV, 1.003 to 1.011 at 11-15, 0.999 to 1.004 at 20-50 (errors 0.001-0.008).
- The cut is never close to fully efficient below 15 GeV in this dataset: 74% at 8-9 GeV in the lowest 5.6% of pileup. The pileup lever is real (pass fraction 0.74 to 0.42) but needs an extrapolation.
- Activity-binned pass fraction: for failing events PV_ndof is the activity of the collision that won the ranking, so "pass fraction versus PV_ndof" is not an efficiency versus the Upsilon's activity. It falls with PV_ndof (0.69 to 0.42 at 8-9 GeV) simply because an active chosen vertex is more likely to be an unrelated one. In those bins eff(2S)/eff(1S) runs from 1.08 to 0.87 and eff(3S)/eff(1S) from 1.12 to 0.77 at 8-9 GeV: this is the physics effect itself (passing events at high activity have low ratios, failing events have the average ratio), not a selection efficiency. An estimate of the pass probability versus the Upsilon's own activity from the pileup lever is in `tables/D1_pass_probability_vs_own_activity.csv` (0.36 rising to about 0.7 at 8-9 GeV); it is unreliable above 15 GeV, where it exceeds 1 because the PV_ndof distribution itself changes with pileup.

## D2. Results versus the cut

`tables/D2_headlines_vs_dz_cut.csv`, `D2_ratios_binned_by_cut.csv`, `D2_dilution_model.csv`, `plots/D2_cut_scan_and_dilution.png`. Activity bin edges are those of the nominal sample throughout.

| Cut [cm] | dimuons | R21 last/first | R31 last/first | b21: 8-9, 11-15, 20-50 | b31: 8-9, 11-15, 20-50 | M3 8-50: 1S-2S, 1S-3S | M3 8-9 | lead-02b 3S/2S |
|---|---|---|---|---|---|---|---|---|
| 0.03 | 13.68M | 0.7414 +- 0.0051 | 0.5837 +- 0.0058 | -1.98, -1.71, -0.63 | -1.87, -1.77, -0.93 | 1.616, 2.855 | 2.56, 4.53 | 0.9585 +- 0.0038 |
| 0.05 | 14.29M | 0.7428 | 0.5856 | -1.97, -1.70, -0.63 | -1.85, -1.77, -0.92 | 1.612, 2.845 | 2.54, 4.46 | 0.9580 |
| 0.1 (nominal) | 14.62M | 0.7431 +- 0.0052 | 0.5859 +- 0.0060 | -1.94, -1.70, -0.62 | -1.81, -1.77, -0.92 | 1.612, 2.847 | 2.52, 4.44 | 0.9579 +- 0.0039 |
| 0.2 | 14.75M | 0.7451 | 0.5869 | -1.91, -1.68, -0.62 | -1.78, -1.75, -0.92 | 1.607, 2.846 | 2.50, 4.39 | 0.9580 |
| 0.5 | 14.98M | 0.7483 | 0.5931 | -1.81, -1.63, -0.62 | -1.69, -1.70, -0.92 | 1.600, 2.829 | 2.40, 4.21 | 0.9587 |
| none | 18.99M | 0.7963 +- 0.0041 | 0.6623 +- 0.0047 | -0.91, -1.10, -0.59 | -0.85, -1.12, -0.87 | 1.355, 2.396 | 1.28, 2.26 | 0.9687 +- 0.0034 |
| failing only (dz >= 0.1) | 4.37M | 1.013 +- 0.010 | 1.003 +- 0.014 | +0.21 +- 0.06, +0.04 +- 0.05, +0.12 +- 0.19 | +0.09 +- 0.05, +0.03 +- 0.04, -0.13 +- 0.16 | -0.18 +- 0.04, -0.25 +- 0.06 | -0.21 +- 0.09, -0.12 +- 0.12 | 0.997 +- 0.007 (dz >= 0.5) |

- Stable for cuts inside the resolution: between 0.03 and 0.2 cm nothing moves by more than 0.004 on the last/first ratios. The slopes at 8-9 GeV steepen by 2% from 0.1 to 0.03 cm, as expected from removing the roughly 1% of wrongly associated events that fall inside 0.1 cm by chance (the density of unrelated pairs is about 70 thousand per 0.1 cm).
- **The failing events are a clean null sample.** When the activity belongs to another collision, the ratios are flat in it, the mean-activity differences vanish (and are slightly negative) and the local-activity double ratio is 0.997 +- 0.007. All three published effects exist only when the activity is the Upsilon's own. This rules out any explanation through the fit, the mass resolution, pileup or kinematics alone.
- The small residuals in the failing sample have the sign the mechanism predicts: a pileup vertex must be slightly more active to beat the harder muons of a heavier state (b21 = +0.21 +- 0.06 at 8-9 GeV; 1S-2S = -0.18 +- 0.04 tracks).
- Dilution model (added events carry activity that is independent of the state): for the no-cut sample it predicts last/first 0.7894 (R21) and 0.6564 (R31) for pT 8-50 against the measured 0.7963 +- 0.0041 and 0.6623 +- 0.0047, and per slice 0.7605 / 0.7665 +- 0.012 (8-9, R21), 0.6277 / 0.6262 +- 0.015 (8-9, R31), 0.7795 / 0.7801 (11-15, R21), 0.6434 / 0.6439 (11-15, R31), 0.8362 / 0.8360 and 0.7191 / 0.7239 (15-20), 0.9167 / 0.9199 and 0.8299 / 0.8284 (20-50). Bin by bin it is right to 0.4-1.5% above 11 GeV (chi2 8-15 for 12 bins) and to 1.5-4% below (chi2 16-25), the remainder being the small positive slope of the failing events. For 0.2 and 0.5 cm prediction and measurement agree within 0.003. The dilution on loosening is quantitatively that of a mixture.
- For lead-02b the no-cut value 0.9687 is likewise the nominal effect diluted by failing events that show none.

## D3. Pileup lever

`tables/D3_headlines_vs_pileup.csv`, `D3_extrapolation_to_pass_fraction_1.csv`, `plots/D3_pileup_lever.png`. Five disjoint bins of PV_npvs (the lowest quartile split at 10; npvs up to 10 holds 5.6% of the events), nominal cut, nominal activity edges.

| PV_npvs | eff(1S): 8-50, 8-9, 11-15 | R21 last/first | R31 last/first | b21/a21: 8-9, 11-15 | M3 8-50: 1S-2S, 1S-3S | lead-02b 3S/2S |
|---|---|---|---|---|---|---|
| up to 10 | 0.849, 0.743, 0.854 | 0.758 +- 0.020 | 0.626 +- 0.024 | -4.94 +- 0.54, -4.02 +- 0.32 | 1.60 +- 0.10, 2.58 +- 0.13 | 0.934 +- 0.020 |
| 11-15 | 0.781, 0.632, 0.785 | 0.755 +- 0.011 | 0.596 +- 0.012 | -4.95 +- 0.30, -4.24 +- 0.16 | 1.51 +- 0.05, 2.79 +- 0.07 | 0.962 +- 0.008 |
| 16-19 | 0.729, 0.550, 0.729 | 0.732 +- 0.010 | 0.567 +- 0.012 | -5.31 +- 0.29, -4.19 +- 0.16 | 1.68 +- 0.05, 2.89 +- 0.07 | 0.959 +- 0.008 |
| 20-23 | 0.688, 0.494, 0.683 | 0.744 +- 0.011 | 0.580 +- 0.013 | -5.38 +- 0.34, -4.03 +- 0.18 | 1.58 +- 0.05, 2.94 +- 0.07 | 0.962 +- 0.009 |
| 24 and more | 0.629, 0.418, 0.615 | 0.736 +- 0.011 | 0.590 +- 0.013 | -4.92 +- 0.37, -4.40 +- 0.18 | 1.68 +- 0.05, 2.85 +- 0.07 | 0.956 +- 0.009 |

- Every headline effect is present, at full size within errors, where the cut removes 15% (26% at 8-9 GeV) as where it removes 37% (58%). The cut is not creating them.
- No individual trend is significant: of 29 quantities fitted with a straight line against the failing fraction the largest slope is 1.7 standard deviations (sum of squares 16.9 for 29, correlated quantities); the same with permuted pileup labels gives 27.2.
- The extrapolations to pass fraction 1 (verdict table) nevertheless lean towards a weaker effect, as the mechanism predicts, for 10 of the 12 M2 and M3 numbers of the verdict table (the exceptions are b31 at 8-9 GeV and b21 at 20-50 GeV): last/first 0.771 +- 0.023 and 0.614 +- 0.027, mean-activity differences 1.43 +- 0.11 and 2.60 +- 0.15. On their own they are bounds: the pT-inclusive falls are not smaller than 18% (R21) and 33% (R31) at about 95% confidence.
- The pre-stated rule for the systematic (larger of the extrapolation shift and half the quartile spread) gives 0.029 for both last/first ratios, 0.23 and 0.17 for the 8-9 GeV slopes, 0.18 and 0.25 tracks for M3 (8-50) and 0.004 for lead-02b. These are dominated by the statistical error of the extrapolation; the verdict table uses the sharper estimate of D4 (iii), which agrees with them.

## D4. Selection-bias tests

(i) Same pT slice, same activity bin, low against high pileup (`tables/D4_ratio_vs_activity_low_vs_high_pileup.csv`, `plots/D4_D5_pileup_halves_and_jetlike.png`). High half over low half, R21: mean double ratio 1.016 +- 0.010 (8-9), 1.018 +- 0.007 (9-11), 1.011 +- 0.005 (11-15), 0.999 +- 0.005 (15-20), 1.001 +- 0.005 (20-50); chi2 against 1: 10.2, 15.1, 11.5, 13.7, 13.4 for 12 bins; slope in activity -0.48 +- 0.54, -0.17 +- 0.37, -0.04 +- 0.26, -0.27 +- 0.26, +0.38 +- 0.27 (10^-3 per track, relative). R31 the same within errors. pT-inclusive the offset is 1.022 +- 0.003 (the pT mix moves with pileup), and for the highest quartile against npvs 11-15 the slope is -0.62 +- 0.20 (R21) and -0.18 +- 0.29 (R31). Closure with permuted pileup: means 0.989-1.008, chi2 3-12. So bin by bin the two pileup halves agree, with a 1-2% offset below 15 GeV and no significant tilt in any single slice: this test alone could not see a tilt smaller than about 10% of the physical slope.

(ii) Muons consistent with each other (abs(dz1 - dz2) < 0.1 cm, 99.0% of all pairs and 96% of the failing ones), split by whether their vertex is the PV. Ratio "other vertex" over "PV-associated", integrated over activity, fine pT slices: R21 0.989 +- 0.006 (8-9), 0.983 (9-10), 0.985 (10-11), 0.987 (11-13), 0.982 (13-15), 0.983 (15-17), 0.980 (17-20), 0.980 +- 0.013 (20-25); R31 1.013 +- 0.010, 0.998, 0.986, 0.987, 0.991, 1.002, 1.000, 1.016. So Upsilons that lost the ranking have 1-2% lower R21 and the same R31 as those that won it, at the same pT. Integrated over activity, the state-dependent part of the selection is bounded at 2%; this integral hides the cancellation described above.

(iii) Mechanism test (`mech.py`, `mech2.py`, `tables/D4_mechanism_*.csv`, `plots/D4_mechanism.png`). Added after seeing (i) and (ii).
- On Y(1S) alone, the change of the pass probability between low (npvs up to 15) and high (24 and more) pileup was measured as a function of the muon pT1^2 + pT2^2 in bins of the vertex's own activity; the unknown true activity distribution cancels in this ratio. Its logarithmic derivative kappa falls with activity: 12.2 +- 1.5, 5.8, 7.3, 3.9, 1.7, 0.8 +- 1.7 (10^-3 per GeV^2, six activity bins, 8-9 GeV); 4.9 +- 0.3 to 0.9 +- 0.4 at 11-15 GeV; 0.2 to 0.1 at 20-50 GeV.
- With the measured shift of pT1^2 + pT2^2 between the states and a pass probability that is exponential in the number of pileup vertices, this predicts the bias of the nominal ratios: at 8-9 GeV R21 too high by 4.9% in the first activity bin and 1.3% too low in the last (R31: +7.8%, -2.1%); at 11-15 GeV +1.8% and -0.4% (R31 +2.8%, -0.5%); at 20-50 GeV 0.1-0.2% everywhere.
- **Test on the states themselves.** The prediction says how ln R in each activity bin should change with pileup. Fitting its strength lambda to the five pileup bins x 12 activity bins of each slice (lambda = 1: prediction correct; lambda = 0: no such bias): R21 1.27 +- 0.44 (8-9), 1.40 +- 0.43 (9-11), 1.46 +- 0.55 (11-15), 0.5 +- 1.2 (15-20); R31 0.61 +- 0.41, 0.83 +- 0.37, 0.82 +- 0.48, -1.0 +- 1.0. Combined: **1.32 +- 0.26 (R21), 0.64 +- 0.23 (R31)**. Closure with pileup labels permuted: -0.35 +- 0.26 and 0.06 +- 0.23. The bias is seen in the data at 5 and 2.8 standard deviations and has the predicted size (the two share the Y(1S) yield and are correlated).
- Corrected numbers are in the verdict table and `D4_mechanism_corrected_headlines.csv`. Two parametrisations of kappa against activity (straight line, which is a poor fit at 11-15 and 15-20 GeV with chi2 22 and 11 for 4; and interpolation between the six bins) differ by 0.006 on a last/first ratio and by 0.003 on a slope.
- Mean-activity differences: applying the same weights to the activity distribution of the passing Y(1S) moves the mean down by 0.12-0.14 tracks (2S) and 0.19-0.21 (3S) for 8-50 GeV, 0.28-0.32 and 0.45-0.51 at 8-9 GeV, 0.10-0.11 and 0.15-0.17 at 11-15 GeV, 0.005 at 20-50 GeV. This is the faked part of M3.
- Lead-02b: kappa is slightly smaller with a hadron near a muon than without, at the same activity (difference -0.2 to -1.5 in 10^-3 per GeV^2); with the 2.4 GeV^2 between Y(3S) and Y(2S) the predicted bias of the double ratio is 0.9989 +- 0.0003. Negligible.

## D5. Jet-like slopes at fixed pT

Muon-free sphericity class S1, six activity bins, slopes b21 / b31 in 10^-3 per track (`tables/D5_jetlike_slopes.csv`). The track-jets are also defined relative to the PV, so for failing events the class describes another collision.

| Sample | 8-9 | 9-11 | 11-15 | 15-20 | 20-50 |
|---|---|---|---|---|---|
| dz < 0.05 | -2.71 +- 0.31 / -3.02 +- 0.27 | -2.46 / -2.84 | -2.00 / -2.35 | -1.11 / -1.72 | -0.15 +- 0.11 / -0.62 +- 0.09 |
| dz < 0.1 (multidiff: -2.71 / -2.99, -2.44 / -2.90, -2.02 / -2.35, -1.12 / -1.73, -0.13 / -0.63) | -2.71 / -2.99 | -2.44 / -2.90 | -2.02 / -2.35 | -1.12 / -1.73 | -0.13 / -0.63 |
| dz < 0.2 | -2.65 / -2.89 | -2.43 / -2.88 | -2.01 / -2.35 | -1.12 / -1.73 | -0.13 / -0.63 |
| no cut | -1.76 / -1.67 | -1.64 / -1.90 | -1.59 / -1.86 | -0.98 / -1.52 | -0.07 / -0.60 |
| low pileup half | -2.38 +- 0.39 / -3.24 +- 0.33 | -2.58 / -2.78 | -2.09 / -2.38 | -0.99 / -1.79 | -0.20 / -0.63 |
| high pileup half | -3.30 +- 0.53 / -2.65 +- 0.46 | -2.28 / -3.12 | -1.93 / -2.34 | -1.28 / -1.67 | -0.05 / -0.63 |
| npvs up to 12 | -3.12 +- 0.77 / -3.39 +- 0.65 | -2.15 / -2.12 | -1.90 / -2.29 | -1.64 / -1.74 | -0.36 +- 0.30 / -0.30 +- 0.26 |

Stable against the cut and against pileup. The conclusion of M4 (i) stands. The bias of D4 (iii) was not recomputed inside the class.

## What was not done

- **M4 (ii)**, the isotropic / jet-like double ratio at fixed pT and activity (0.92-0.95 for R21): not tested. A class-dependent kappa could bias it at the level of 1%, as estimated for lead-02b, but this was not measured.
- **M5** (mean pT per state versus activity), **M6** (charmonium, pT > 21 GeV where the cut passes about 96%) and **M7 by class**: not rechecked. For M5 the bias favours excited states at low activity and low pT, so the growth of the mean-pT differences with activity is probably somewhat overstated; size unknown.
- The correction is a model: mean shift of pT1^2 + pT2^2 instead of its full distribution, a dependence linear in that variable, a pass probability exponential in PV_npvs (factor 1.14-1.19 from the measured pileup difference to the nominal sample), and the Y(1S) activity distribution as a stand-in for Y(2S) and Y(3S) in M3. The data confirm its size only to 20-40% (lambda), which is the uncertainty quoted. No simulation was available to check it.
- No direct measurement of the pass probability against the Upsilon's own activity: NanoAOD stores only the z of the other vertices, not their ndof, so a failing Upsilon's own activity cannot be recovered even with a re-skim. Counting tracks around the dimuon's z would need PF candidates for all events.
- The lowest pileup available still loses 15% (26% at 8-9 GeV); no sample exists here in which the cut is fully efficient below 15 GeV.
- No global significance was computed for the lambda test; it is a single pre-defined fit per ratio with a permuted closure.
- The dz cut was scanned as a common cut on both muons only; no vertex-probability or dxy requirement was tried.

## Files

All under `/path/to/project/campaigns/dzcheck/`.
- `PRESTATED.md`, `REPORT.md`
- Code: `reduce.py` (3 workers), `dz.py` (helpers), `explore.py`, `explore2.py`, `d1.py` (D1, D4 ii), `d2.py` (D2), `d3.py` (D3, D4 i, D5), `d6.py` (extrapolations), `mech.py`, `mech2.py` (D4 iii), `plots.py`; logs in `logs/`; results in `d2.pkl`, `d3.pkl`, `d6.pkl`, `mech2.pkl`
- Tables (`tables/`): `D1_pass_fraction_per_state.csv`, `D1_pass_probability_vs_own_activity.csv`, `D2_headlines_vs_dz_cut.csv`, `D2_ratios_binned_by_cut.csv`, `D2_dilution_model.csv`, `D3_headlines_vs_pileup.csv`, `D3_extrapolation_to_pass_fraction_1.csv`, `D4_ratio_vs_activity_low_vs_high_pileup.csv`, `D4_mechanism_s2_dependence.csv`, `D4_mechanism_bias_prediction.csv`, `D4_mechanism_lambda_test.csv`, `D4_mechanism_corrected_headlines.csv`, `D4_mechanism_lead02_iso.csv`, `D5_jetlike_slopes.csv`
- Plots (`plots/`): `D1_pass_fraction.png`, `D2_cut_scan_and_dilution.png`, `D3_pileup_lever.png`, `D4_mechanism.png`, `D4_D5_pileup_halves_and_jetlike.png`
- Reduced sample: `/path/to/project/cache/dzcheck_v1/part0.npz`, `part1.npz`, `part2.npz`
