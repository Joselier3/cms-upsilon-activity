"""PFNano slice: what Muon_pfRelIso03_chg counts, dR profiles of charged PV candidates around muons / Upsilon axis, rotated-cone control."""
import awkward as ak, numpy as np, glob, json, sys
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fs = sorted(glob.glob('../../cache/lead02_pf/f*/*.parquet'))
a = ak.concatenate([ak.from_parquet(f) for f in fs])
nread = sum(json.load(open(f))['n_read'] for f in glob.glob('../../cache/lead02_pf/f*/*.done'))
a = a[a.HLT_Dimuon8_Upsilon_Barrel & (abs(a.y) < 1.2) & (a.pt > 8) & (a.pt < 28) & (a.m > 8.7) & (a.m < 11.3)]
print('events read', nread, 'selected dimuons', len(a))
dphi = lambda x, y: (x - y + np.pi) % (2 * np.pi) - np.pi
pid = abs(a.pf_pdgId)
dr1 = np.hypot(a.pf_eta - a.mu1_eta, dphi(a.pf_phi, a.mu1_phi)); dr2 = np.hypot(a.pf_eta - a.mu2_eta, dphi(a.pf_phi, a.mu2_phi))
ismu = ((pid == 13) & ((dr1 < 0.01) | (dr2 < 0.01)))
ch = ((pid == 211) | (pid == 11) | (pid == 13)) & ~ismu
iso_nano = ak.to_numpy(a.mu1_pfRelIso03_chg * a.mu1_pt)
print('--- which candidate definition reproduces Muon_pfRelIso03_chg*pt (muon 1)?')
best = None
for nm, sel in (('211, any vertex', (pid == 211)), ('211, puppiW>0', (pid == 211) & (a.pf_puppiWeight > 0)), ('211, |dz|<0.1', (pid == 211) & (abs(a.pf_dz) < 0.1)), ('211, |dz|<0.2', (pid == 211) & (abs(a.pf_dz) < 0.2)),
                ('211, pvAssocQ>=4', (pid == 211) & (a.pf_pvAssocQuality >= 4)), ('211, |dz|<0.2, pt>0.5', (pid == 211) & (abs(a.pf_dz) < 0.2) & (a.pf_pt > 0.5)),
                ('211+11+13 puppiW>0', ch & (a.pf_puppiWeight > 0)), ('211, |dz|<0.5', (pid == 211) & (abs(a.pf_dz) < 0.5))):
    s = ak.to_numpy(ak.sum(a.pf_pt[sel & (dr1 < 0.3) & (dr1 > 1e-4)], axis=1))
    agree0 = ((s > 0) == (iso_nano > 0)).mean(); close = (abs(s - iso_nano) < 0.02 + 0.02 * iso_nano).mean()
    print('   %-24s  same zero/non-zero flag %.4f   same sum within 2%% %.4f   P(>0) %.3f (nano %.3f)' % (nm, agree0, close, (s > 0).mean(), (iso_nano > 0).mean()))
pv = (pid == 211) & (abs(a.pf_dz) < 0.2)
ptmin_counted = ak.to_numpy(ak.min(a.pf_pt[pv & (dr1 < 0.3)], axis=1, mask_identity=False))
z = iso_nano > 0
print('   min pT of PV charged hadrons in muon-1 cone when nano iso>0: quantiles 1%%,10%%,50%%: %s ; fraction of nano iso=0 events that have a |dz|<0.2 hadron in cone: %.3f' % (np.round(np.quantile(ptmin_counted[z & np.isfinite(ptmin_counted)], [.01, .1, .5]), 3), (np.isfinite(ptmin_counted) & ~z).sum() / max((~z).sum(), 1)))
x = a.pf_pt[pv & (dr1 < 0.3)]; print('   pT spectrum of PV charged hadrons in cone: frac <0.3: %.3f  0.3-0.5: %.3f  0.5-1: %.3f  >1: %.3f' % tuple(float(ak.mean(c)) for c in (ak.flatten(x) < 0.3, (ak.flatten(x) >= 0.3) & (ak.flatten(x) < 0.5), (ak.flatten(x) >= 0.5) & (ak.flatten(x) < 1), ak.flatten(x) >= 1)))
# ---- profiles
lead1 = ak.to_numpy(a.mu1_pt >= a.mu2_pt)
le, lp = np.where(lead1, a.mu1_eta, a.mu2_eta), np.where(lead1, a.mu1_phi, a.mu2_phi); te, tp = np.where(lead1, a.mu2_eta, a.mu1_eta), np.where(lead1, a.mu2_phi, a.mu1_phi)
m = ak.to_numpy(a.m); S = 0.9988
reg = {'1S': abs(m - 9.4604 * S) < 0.12, '2S': abs(m - 10.0233 * S) < 0.12, '3S': abs(m - 10.3552 * S) < 0.12, 'SB': (m < 9.0) | (m > 10.7)}
EB = np.linspace(0, 1.0, 11); area = np.pi * (EB[1:]**2 - EB[:-1]**2)
def prof(eta0, phi0, sel, rot=0.0, mirror=False):
    e0 = -eta0 if mirror else eta0
    dr = np.hypot(a.pf_eta - e0, dphi(a.pf_phi, phi0 + rot))
    h = np.histogram(ak.to_numpy(ak.flatten(dr[pv][sel])), EB)[0]
    return h / sel.sum() / area
P = {}
for r, s in reg.items():
    P[r] = dict(n=int(s.sum()), lead=prof(le, lp, s), trail=prof(te, tp, s), ups=prof(a.ueta, a.uphi, s),
                lead_rot=0.5 * (prof(le, lp, s, np.pi / 2) + prof(le, lp, s, -np.pi / 2)), trail_rot=0.5 * (prof(te, tp, s, np.pi / 2) + prof(te, tp, s, -np.pi / 2)),
                ups_rot=0.5 * (prof(a.ueta, a.uphi, s, np.pi / 2) + prof(a.ueta, a.uphi, s, -np.pi / 2)))
    c = lambda k: (P[r][k][:3] * area[:3]).sum()
    print('%s n=%5d  mean PV charged hadrons in dR<0.3: lead cone %.3f (rotated 90deg %.3f)  trail cone %.3f (rot %.3f)  around Ups axis %.3f (rot %.3f)' % (r, s.sum(), c('lead'), c('lead_rot'), c('trail'), c('trail_rot'), c('ups'), c('ups_rot')))
# statistical power for the 3S-2S difference of the mean cone count
cnt = ak.to_numpy(ak.sum(pv & ((dr1 < 0.3) | (dr2 < 0.3)), axis=1))
for r in ('1S', '2S', '3S', 'SB'):
    s = reg[r]; print('   %s: mean count in both cones %.3f +- %.3f  P(count>0) %.3f +- %.3f  (not background-subtracted)' % (r, cnt[s].mean(), cnt[s].std() / np.sqrt(s.sum()), (cnt[s] > 0).mean(), np.sqrt((cnt[s] > 0).mean() * (1 - (cnt[s] > 0).mean()) / s.sum())))
json.dump({r: {k: (v.tolist() if hasattr(v, 'tolist') else v) for k, v in d.items()} for r, d in P.items()}, open('pf_ana.json', 'w'))
fig, ax = plt.subplots(1, 3, figsize=(15, 4.5)); X = 0.5 * (EB[1:] + EB[:-1])
for j, (k, t) in enumerate((('lead', 'leading muon'), ('trail', 'trailing muon'), ('ups', 'Upsilon axis'))):
    for r, col in (('1S', 'C0'), ('2S', 'C1'), ('3S', 'C2'), ('SB', 'gray')):
        err = np.sqrt(P[r][k] * area * P[r]['n']) / P[r]['n'] / area
        ax[j].errorbar(X, P[r][k], err, fmt='o-', color=col, ms=3, lw=1, label='%s window (n=%d)' % (r, P[r]['n'])); ax[j].plot(X, P[r][k + '_rot'], '--', color=col, lw=1)
    ax[j].set_xlabel('dR from ' + t); ax[j].set_ylabel('PV charged hadrons per event per unit area'); ax[j].set_title(t + ' (dashed: axis rotated by +-90 deg in phi)'); ax[j].legend(fontsize=7)
plt.tight_layout(); plt.savefig('pf_profiles.png', dpi=110)
# ---- sideband-subtracted signal means (purity from a 3-peak fit of the slice)
import l2
q = l2.fit(m, free_shape=False); p1, p2, p3, bk = q['parts']
cone = lambda r, k: (P[r][k][:3] * area[:3]).sum()
print('--- background-subtracted (window purity from the mass fit; background taken from the SB windows)')
SUB = {}
for r, M, ps in (('1S', 9.4604, p1), ('2S', 10.0233, p2), ('3S', 10.3552, p3)):
    w = abs(l2.CEN - M * S) < 0.12; pur = ps[w].sum() / (p1 + p2 + p3 + bk)[w].sum()
    SUB[r] = {k: float((cone(r, k) - (1 - pur) * cone('SB', k)) / pur) for k in ('lead', 'trail', 'ups', 'lead_rot', 'trail_rot', 'ups_rot')}; SUB[r]['purity'] = float(pur); SUB[r]['n'] = P[r]['n']
    e = np.sqrt(0.7 / P[r]['n']) / pur
    print('  %s purity %.2f: lead cone %.3f (rot %.3f, excess %.3f)  trail cone %.3f (rot %.3f, excess %.3f)  Ups-axis cone %.3f (rot %.3f)   [stat ~ +-%.3f per entry]' % (
        r, pur, SUB[r]['lead'], SUB[r]['lead_rot'], SUB[r]['lead'] - SUB[r]['lead_rot'], SUB[r]['trail'], SUB[r]['trail_rot'], SUB[r]['trail'] - SUB[r]['trail_rot'], SUB[r]['ups'], SUB[r]['ups_rot'], e))
# ---- hidden multiplicity: underlying-event level (rotated cones) for nano iso=0 vs iso>0 at the same PV_ndof
iso2 = ak.to_numpy(a.mu1_pfRelIso03_chg * a.mu1_pt + a.mu2_pfRelIso03_chg * a.mu2_pt); nd = ak.to_numpy(a.PV_ndof)
def cnt(eta0, phi0, rot):
    return ak.to_numpy(ak.sum(pv & (np.hypot(a.pf_eta - eta0, dphi(a.pf_phi, phi0 + rot)) < 0.3), axis=1))
ue = (cnt(le, lp, np.pi / 2) + cnt(le, lp, -np.pi / 2) + cnt(te, tp, np.pi / 2) + cnt(te, tp, -np.pi / 2)) / 2.0   # UE estimate for the two cones
ntot = ak.to_numpy(ak.sum(pv & (abs(a.pf_eta) < 2.4), axis=1))
print('--- underlying-event level in rotated cones, isolated vs non-isolated events, in PV_ndof bins (all masses)')
HM = []
for lo, hi in zip(np.quantile(nd, [0, .25, .5, .75]), np.quantile(nd, [.25, .5, .75, 1.0])):
    s = (nd >= lo) & (nd <= hi); A0, B0 = s & (iso2 <= 0), s & (iso2 > 0)
    r_ = ue[B0].mean() / ue[A0].mean(); er = r_ * np.hypot(ue[A0].std() / np.sqrt(A0.sum()) / ue[A0].mean(), ue[B0].std() / np.sqrt(B0.sum()) / ue[B0].mean())
    r2 = ntot[B0].mean() / ntot[A0].mean()
    HM.append([float(lo), float(hi), float(r_), float(er), float(r2), float(nd[A0].mean()), float(nd[B0].mean())])
    print('   ndof %5.0f-%5.0f: rotated-cone count iso>0 / iso=0 = %.3f +- %.3f ; all PV charged hadrons |eta|<2.4 (pT>0.5): ratio %.3f ; <ndof> %.1f vs %.1f ; <N_ch>/ndof = %.3f' % (lo, hi, r_, er, r2, nd[A0].mean(), nd[B0].mean(), ntot[s].mean() / nd[s].mean()))
w_ = np.array([1 / h[3]**2 for h in HM]); print('   weighted mean ratio %.3f +- %.3f' % ((w_ * np.array([h[2] for h in HM])).sum() / w_.sum(), 1 / np.sqrt(w_.sum())))
json.dump(dict(sub=SUB, hidden=HM, nread=int(nread), nsel=int(len(a))), open('pf_ana2.json', 'w'), indent=1)
