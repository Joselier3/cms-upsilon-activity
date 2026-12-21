# Verifier verdict — campaign quarkonia (2026-12-20)

Checked the three flagged leads (01, 02, 04) with code written from scratch (`raw_ups.py`, `vfit.py`,
`ana_ups2.py`, `ana_iso.py`, `ana_psi.py`, `extra.py`, `plots.py`). Leads 03, 05, 06 were not checked.
Explorer scripts were not read; only REPORT.md was consulted, after my first numbers, to find the baseline cuts.

![summary](verify_quarkonia.png)

## Skim validation and raw re-derivation
- Own raw skim of 6 MuOnia files not at the start of the lists (Run2016G idx 5, 11; Run2016H idx 7, 13, 17, 21;
  10.7M events read, HLT_Dimuon8_Upsilon_Barrel, golden JSON via cmsod). For the 5 files compared, events read and
  golden-JSON counts are identical to the explorer's skim; 98.0% of my selected raw events are in the cache and
  no cache row lies outside my raw selection; 0 duplicated run/lumi/event keys among 22.8M cache rows.
- Candle: Y(1S) scale 0.9988 (9.449 GeV), core width 61 MeV; J/psi 3.0940 GeV, 20.5 MeV.

## quarkonia-01 — reproduced
| | explorer | verifier, cache 38 files | verifier, raw 6 files |
|---|---|---|---|
| 2S/1S first -> last (16 ndof bins, 20 -> 166) | 0.4092(16) -> 0.3037(22) | 0.4087(16) -> 0.3034(21) | 0.4103(41) -> 0.3063(56) |
| 2S/1S last/first | 0.742 +- 0.006 | 0.742 +- 0.006 | 0.746 +- 0.016 |
| 3S/1S first -> last | 0.2829(13) -> 0.1622(18) | 0.2826(13) -> 0.1619(18) | 0.2842(34) -> 0.1611(47) |
| 3S/1S last/first | 0.573 +- 0.007 | 0.573 +- 0.007 | 0.567 +- 0.018 |
| fitted Y(1S) | 4.80M | 4.81M (CB n>=2) | 2.35M selected dimuons (yield not quoted) |
- Slope z = -65 / -85; monotonic in all 16 bins. Thirteen variations (Chebyshev or cubic background, range 8.8-11.2,
  free shape, muon pT>4.5 and |eta|<1.4, |y|<0.6, G, H, low/high pileup, one pair per event) give 0.734-0.749 and 0.567-0.582.
- Caveat the claim omits: the numbers need |dz|<0.1 cm on both muons. Without it the fall is 0.800 +- 0.005 and
  0.656 +- 0.006, and it then depends on pileup (0.785 vs 0.817), as expected when PV[0] is not the Upsilon vertex.
- pT bins: with 16 bins I get 8-10 GeV 0.619/0.402, 13-18 0.742/0.561, >26 0.988(25)/0.916(27); with 8 bins
  0.659/0.456, 0.772/0.610, 0.964(16)/0.897(18). The explorer quotes 0.685/0.518, 0.795/0.659, 0.953/0.900: same
  fading with pT, but its low-pT values are weaker than mine (binning not stated). Above 26 GeV the 3S/1S drop of
  8-10% is still 4-5 sigma, so only 2S/1S "almost vanishes".
- Inclusive fit chi2/ndf 1134/268 (mine); per-bin fits 285-374/272. Shape mismodelling is sub-percent and common to bins.
- Novelty: CMS published this at 7 TeV (JHEP 2020, sure). I believe LHCb published Upsilon(nS) ratios versus
  multiplicity at 13 TeV at forward rapidity (about 65% sure). Mid-rapidity 13 TeV is, as far as I recall, not published.

## quarkonia-02 — reproduced numerically, cause still open
Double ratio (iso>0)/(iso=0), 8<pT<28, 8 ndof x 8 pT cells, iso = PV charged pT in dR<0.3 of either muon (P(iso>0)=76%):
| | explorer | verifier |
|---|---|---|
| 3S/2S | 0.961 +- 0.004 | 0.956 +- 0.004 (chi2 68/63 across cells) |
| 3S/1S | 0.951 +- 0.003 | 0.944 +- 0.003 |
| 2S/1S | 0.989 +- 0.003 | 0.985 +- 0.003 (chi2 109/63) |
| dose 0-1, 1-2, 2-4, 4-8 GeV (3S/2S) | 0.970, 0.953, 0.943, 0.888 | 0.972(4), 0.956(5), 0.944(6), 0.894(13) |
| pT 8-11.5, 11.5-18, 18-28 | 0.957, 0.964, 0.950 | 0.949(7), 0.967(5), 0.942(7) |
| closure | 0.992-1.003 | 1.000(4) random, 1.004(4) event parity |
- Stable at 0.956-0.959 under 24 ndof bins, Chebyshev, cubic, range 8.8-11.2, fixed width and scale, 10 MeV bins,
  muon pT>4.5; G 0.957(5), H 0.956(5); |y|<0.6 0.956(5), 0.6-1.2 0.956(6). One muon non-isolated 0.964(4), both 0.937(7).
- Residual multiplicity inside cells is too small: mean ndof differs by 1.4 between categories (0.3 with 24 bins),
  worth about 0.2%.
- Free-shape fits per category show nearly identical signal tails (alpha 1.5-1.7 in both), so tail leakage of
  Y(3S) under Y(2S) does not explain 4%.
- Corrections: "2S/1S shows almost no effect" is too strong: it is -1.5 +- 0.25% (5.8 sigma), heterogeneous in pT
  (0.981, 0.977, 1.004), plausibly Y(2S) -> Y(1S) pi+pi- pions near the muons. Not re-derived from raw files and it
  uses the same NanoAOD isolation variable, so an isolation bias is still not excluded without simulation.

## quarkonia-04 — reproduced within uncertainties
pT>21, |y|<1.2, soft ID, |dz|<0.1, J/psi from HLT_Dimuon20_Jpsi (8.28M fitted), psi(2S) from HLT_Dimuon13_PsiPrime (399k), 8 ndof bins 28 -> 149.
| | explorer | verifier |
|---|---|---|
| prompt-enriched slope (% per 100 ndof) | -9.1 +- 0.9 | -10.2 +- 0.9 (chi2 14.8/6) |
| prompt last/first | 0.898 +- 0.012 | 0.879 +- 0.012 |
| nonprompt slope | -2.2 +- 1.1 | -2.9 +- 1.6 (both muons |dxy|/sigma>5; chi2 7.3/6) |
| nonprompt last/first | 0.966 +- 0.016 | 0.948 +- 0.022 |
| difference | -6.9 +- 1.4 (4.9 sigma stat, 2.4 scaled) | -7.3 +- 1.8 (4.0 sigma stat, 3.2 scaled) |
- Prompt slope is -9.4 to -11.7 in every variation (no dz cut, Chebyshev, narrow ranges, tighter prompt cut, G, H,
  two pT bins, |y|<0.6, muon pT>5, pileup halves). The difference ranges from -3.8 +- 2.5 (low pileup) to
  -11.3 +- 2.7 (high pileup); it is a 3-4 sigma effect, not 5.
- The two numbers on the same data differ by about one statistical sigma between the two fit models, so the fit
  systematic is as large as the statistical error. J/psi fit chi2/ndf is 11 inclusive (4.4M events).
- The ratio uses two triggers with different prescales; only the prompt-minus-nonprompt difference is immune.
  The prompt-enriched sample still holds a large b-decay fraction at this pT, so the true prompt slope is steeper.
- Novelty: LHCb published prompt and nonprompt psi(2S)/J/psi versus multiplicity at 13 TeV with the same
  qualitative result (about 85% sure); mid-rapidity pT>21 GeV is new territory.
