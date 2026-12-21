import numpy as np, awkward as ak, glob
from scipy.stats import spearmanr
from fitlib import linfit, ntrk
P = '/path/to/project/cache/lead02_pf/f1/*.parquet'
a = ak.concatenate([ak.from_parquet(f) for f in sorted(glob.glob(P))])
print('PF rows', len(a))
pfpt = a.pf_pt; print('pf pT min', ak.min(pfpt), 'dz stats for pt<0.5:', ak.mean(abs(ak.flatten(a.pf_dz[pfpt < 0.5])) == 0), ' unique pvAssocQuality', np.unique(ak.to_numpy(ak.flatten(a.pf_pvAssocQuality)))[:10], 'unique |pdgId|', np.unique(abs(ak.to_numpy(ak.flatten(a.pf_pdgId)))))
sel = (a.pt > 8) & (a.pt < 50) & (abs(a.y) < 1.2) & (abs(a.mu1_dz) < 0.1) & (abs(a.mu2_dz) < 0.1) & (a.m > 8.7) & (a.m < 11.3) & a.mu1_softId & a.mu2_softId & (a.mu1_charge != a.mu2_charge) & a.HLT_Dimuon8_Upsilon_Barrel
a = a[ak.fill_none(sel, False)]; print('selected', len(a))
import sys
ch = (abs(a.pf_pdgId) == 211) | (abs(a.pf_pdgId) == 11) | ((abs(a.pf_pdgId) == 13) & (len(sys.argv) < 2))
base = ch & (abs(a.pf_eta) < 2.4)
dz = abs(a.pf_dz)
cnt = lambda mask: ak.to_numpy(ak.sum(mask, axis=1)).astype(float)
N05_dz = cnt(base & (a.pf_pt > 0.5) & (dz < 0.2)) - cnt(base & (a.pf_pt > 0.5) & (dz > 0.5) & (dz < 1.0))*0.4
N05_q = cnt(base & (a.pf_pt > 0.5) & (a.pf_pvAssocQuality >= 5))
N05_pup = cnt(base & (a.pf_pt > 0.5) & (a.pf_puppiWeight == 1))
N04_pup = cnt(base & (a.pf_pt > 0.4) & (a.pf_puppiWeight == 1))
N04_q = cnt(base & (a.pf_pt > 0.4) & (a.pf_pvAssocQuality >= 5))
band_dz = cnt(base & (a.pf_pt > 0.5) & (a.pf_pt < 0.6) & (dz < 0.2)) - 0.4*cnt(base & (a.pf_pt > 0.5) & (a.pf_pt < 0.6) & (dz > 0.5) & (dz < 1.0))
band_pup = cnt(base & (a.pf_pt > 0.5) & (a.pf_pt < 0.6) & (a.pf_puppiWeight == 1))
k = band_dz.sum()/band_pup.sum(); print('dz/puppi ratio in 0.5-0.6 band:', k)
N04_A = N05_dz + k*cnt(base & (a.pf_pt > 0.4) & (a.pf_pt <= 0.5) & (a.pf_puppiWeight == 1))
nd = ak.to_numpy(a.PV_ndof); npv = ak.to_numpy(a.PV_npvs); print('median npvs', np.median(npv))
def prof(N, lab, sel=None):
    s = np.ones(len(nd), bool) if sel is None else sel
    q = np.quantile(nd[s], np.linspace(0, 1, 13)); q[-1] += 1; b = np.clip(np.searchsorted(q, nd[s], side='right')-1, 0, 11)
    x = np.array([nd[s][b == i].mean() for i in range(12)]); yv = np.array([N[s][b == i].mean() for i in range(12)]); e = np.array([N[s][b == i].std()/np.sqrt((b == i).sum()) for i in range(12)])
    rms = np.array([N[s][b == i].std() for i in range(12)])
    A, eA, B, eB, c2 = linfit(x, yv, e)
    print(f'  {lab:38s} N = {A:.2f}({eA:.2f}) + {B:.4f}({eB:.4f}) ndof  chi2 {c2:.0f}/10  first/last bin mean {yv[0]:.1f}/{yv[-1]:.1f}  rms/mean {np.round(rms[[0,5,11]]/yv[[0,5,11]],2)}  corr {np.corrcoef(nd[s],N[s])[0,1]:.3f}')
    return x, yv
print('M1 linear calibrations:')
x, yA = prof(N04_A, 'pT>0.4 producer-like (dz+puppi band)')
prof(N05_dz, 'pT>0.5 |dz|<0.2 minus sideband'); prof(N05_q, 'pT>0.5 pvAssocQuality>=5'); prof(N05_pup, 'pT>0.5 puppiWeight==1'); prof(N04_pup, 'pT>0.4 puppiWeight==1'); prof(N04_q, 'pT>0.4 pvAssocQuality>=5')
prof(N04_A, 'pT>0.4 low PU (npvs<=13)', npv <= 13); prof(N04_A, 'pT>0.4 high PU (npvs>13)', npv > 13)
print('  quad map at bin means vs measured:', np.round(ntrk(x), 1), np.round(yA, 1))
# residual vs npvs at fixed ndof
res = N04_A - np.interp(nd, x, yA)
for lo, hi in ((0, 50), (50, 90), (90, 400)):
    s = (nd >= lo) & (nd < hi); p = np.polyfit(npv[s], res[s], 1, cov=True); print(f'  d(N)/d(npvs) at ndof {lo}-{hi}: {p[0][0]:.3f}+-{np.sqrt(p[1][0,0]):.3f}')
# ----- link with my reduced cache for topology
r = np.load('red_cache.npz')
key = r['run'].astype(np.int64)*10**11 + r['event'].astype(np.int64)
mykey = ak.to_numpy(a.run).astype(np.int64)*10**11 + ak.to_numpy(a.event).astype(np.int64)
o = np.argsort(key); pos = np.searchsorted(key[o], mykey); pos = np.clip(pos, 0, len(key)-1); ok = key[o][pos] == mykey; idx = o[pos]
print('matched to cache', ok.sum(), 'of', len(mykey), ' ndof identical:', np.mean(r['PV_ndof'][idx][ok] == nd[ok]))
# true sphericity from PV tracks pT>0.5 (quality>=5), muons removed and Upsilon added as one vector
tr = base & (a.pf_pt > 0.5) & (dz < 0.2) & (abs(a.pf_pdgId) != 13)
def sph_tracks(mask, addups=True):
    px = a.pf_pt*np.cos(a.pf_phi); py = a.pf_pt*np.sin(a.pf_phi)
    sxx = ak.to_numpy(ak.sum((px*px/a.pf_pt)[mask], axis=1)); syy = ak.to_numpy(ak.sum((py*py/a.pf_pt)[mask], axis=1)); sxy = ak.to_numpy(ak.sum((px*py/a.pf_pt)[mask], axis=1))
    if addups:
        up = ak.to_numpy(a.pt); uf = ak.to_numpy(a.uphi); sxx = sxx+up*np.cos(uf)**2; syy = syy+up*np.sin(uf)**2; sxy = sxy+up*np.cos(uf)*np.sin(uf)
    t = sxx+syy; dd = np.sqrt((sxx-syy)**2+4*sxy**2); return (t-dd)/t
St_ups = sph_tracks(tr, True)
St_incl = sph_tracks(((abs(a.pf_pdgId) == 211) | (abs(a.pf_pdgId) == 11) | (abs(a.pf_pdgId) == 13)) & (abs(a.pf_eta) < 2.4) & (a.pf_pt > 0.5) & (dz < 0.2), False)
for kq, T in (('S_ups', St_ups), ('S_ups_sub', St_ups), ('S_ups_norem', St_ups), ('S_incl', St_incl), ('S_rec', St_ups)):
    v = r[kq][idx]; g = ok & (v >= 0) & np.isfinite(T)
    ct = np.digitize(T[g], [.55, .7, .85]); cp = np.digitize(v[g], [.55, .7, .85])
    pur = [np.mean(ct[cp == i] == i) for i in range(4)]
    print(f'  proxy {kq:12s} vs track-based: Spearman {spearmanr(v[g], T[g])[0]:.3f}; class purity {np.round(pur,2)}; quantiles of truth at 0.55/0.70/0.85 -> proxy boundary {np.round(np.quantile(v[g], [np.mean(T[g]<b) for b in (.55,.7,.85)]),3)}')
# true multiplicity at fixed ndof (and pT) between proxy classes
cU = np.digitize(r['S_ups'][idx], [.537, .700, .853]); ptU = ak.to_numpy(a.pt)
for Ntrue, lab in ((N04_A, 'N04 dz-subtracted'), (N04_q, 'N04 quality>=5 (less noisy)')):
    resid = Ntrue - np.interp(nd, x, prof(Ntrue, 'tmp')[1])
    # remove pT dependence of residual too
    for cl in (1, 2, 3):
        dl = []
        for plo, phi_ in ((8, 11), (11, 15), (15, 50)):
            for nlo, nhi in zip(np.quantile(nd, [0, .25, .5, .75]), np.quantile(nd, [.25, .5, .75, 1])):
                s = ok & (ptU >= plo) & (ptU < phi_) & (nd >= nlo) & (nd <= nhi)
                A = s & (cU == cl); B = s & (cU == 0)
                if A.sum() > 20 and B.sum() > 20:
                    dl.append([resid[A].mean()-resid[B].mean(), np.sqrt(resid[A].var()/A.sum()+resid[B].var()/B.sum())])
        dl = np.array(dl); w = 1/dl[:, 1]**2
        print(f'  true-N residual at fixed ndof,pT: S{cl+1}-S1 = {(w*dl[:,0]).sum()/w.sum():+.2f}+-{1/np.sqrt(w.sum()):.2f} tracks ({lab}, {len(dl)} cells)')
# rest-HT vs true N at fixed ndof
resid = N04_q - np.interp(nd, x, prof(N04_q, 'tmp')[1]); rr = r['rest'][idx]
print('  corr(true-N residual at fixed ndof, rest-HT):', np.corrcoef(resid[ok], rr[ok])[0, 1], ' with S_ups:', np.corrcoef(resid[ok], r['S_ups'][idx][ok])[0, 1])
