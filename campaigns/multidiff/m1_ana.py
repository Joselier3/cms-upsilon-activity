import numpy as np, json
from scipy.stats import spearmanr, pearsonr
from topo import sphericity
z = dict(np.load('pf_ev.npz')); n = len(z['m']); nd = z['PV_ndof'].astype(float); npv = z['PV_npvs']
print('events', n, 'ndof mean', nd.mean(), 'npvs mean/median', npv.mean(), np.median(npv))
R = {}
for w in (0.1, 0.2, 0.3):
    R[w] = (z[f'n0506_dz{w}'].mean() - 2 * w * z['n0506_sb'].mean()) / z['n0506_pup'].mean()
    print(f'w={w}: <raw05>={z[f"n05_dz{w}"].mean():.2f}  PU in window={2*w*z["n05_sb"].mean():.2f} (sb 0.5-1) / {w*z["n05_sb2"].mean():.2f} (sb 1-2; includes default -1? no)  N05={z[f"n05_dz{w}"].mean()-2*w*z["n05_sb"].mean():.2f}  R(0.5-0.6 dz/puppi)={R[w]:.3f}')
print('<n0405_pup>', z['n0405_pup'].mean(), '<n0506_pup>', z['n0506_pup'].mean(), '<n0506 dz0.2 sub>', z['n0506_dz0.2'].mean() - 0.4 * z['n0506_sb'].mean())
def nev(w=0.2): return z[f'n05_dz{w}'] - 2 * w * z['n05_sb'] + R[w] * z['n0405_pup']
def nev05(w=0.2): return z[f'n05_dz{w}'] - 2 * w * z['n05_sb']
N = nev(); print('N_trk(pT>0.4) mean', N.mean(), ' pT>0.5 mean', nev05().mean(), 'ratio', N.mean() / nev05().mean())
q = np.quantile(nd, np.linspace(0, 1, 11)); ib = np.clip(np.searchsorted(q, nd, side='right') - 1, 0, 9)
rows = []
print('ndof-bin  <ndof>  <N04>  err   rms_raw  rms_intr  <N05>  <N04|w=.1> <N04|w=.3>  <N04|lowPU> <N04|highPU>')
lo = npv <= np.median(npv)
for b in range(10):
    s = ib == b; x = N[s]
    noise2 = 0.4 * z['n05_sb'][s].mean() * 1.4      # in-window pileup Poisson + sideband subtraction noise (0.4^2 * var ~ 0.16*mean_sb -> 0.4*mean*(1+0.4))
    rms = x.std(); intr = np.sqrt(max(rms**2 - noise2, 0))
    r = dict(ndof_lo=q[b], ndof_hi=q[b + 1], ndof_mean=nd[s].mean(), N04=x.mean(), N04_err=rms / np.sqrt(s.sum()), rms=rms, rms_intrinsic=intr, N05=nev05()[s].mean(),
             N04_w01=nev(0.1)[s].mean(), N04_w03=nev(0.3)[s].mean(), N04_lowPU=N[s & lo].mean(), N04_highPU=N[s & ~lo].mean(), n=int(s.sum()))
    rows.append(r); print('%5.0f-%-5.0f %6.1f %6.2f %5.2f %6.2f %6.2f %6.2f %6.2f %6.2f %6.2f %6.2f' % (q[b], q[b+1], r['ndof_mean'], r['N04'], r['N04_err'], rms, intr, r['N05'], r['N04_w01'], r['N04_w03'], r['N04_lowPU'], r['N04_highPU']))
def lin(x, y, e):
    w = 1 / e**2; A = np.vstack([np.ones_like(x), x]).T; C = np.linalg.inv(A.T @ (A * w[:, None])); p = C @ (A.T @ (w * y)); return p, np.sqrt(np.diag(C)), (((y - A @ p) / e)**2).sum()
X = np.array([r['ndof_mean'] for r in rows]); E = np.array([r['N04_err'] for r in rows])
fits = {}
for k in ('N04', 'N05', 'N04_w01', 'N04_w03', 'N04_lowPU', 'N04_highPU'):
    p, e, c = lin(X, np.array([r[k] for r in rows]), E * (1.41 if 'PU' in k else 1)); fits[k] = dict(alpha=p[0], beta=p[1], ealpha=e[0], ebeta=e[1], chi2=c)
    print(k, 'N = %.2f(%.2f) + %.4f(%.4f)*ndof  chi2 %.1f/8' % (p[0], e[0], p[1], e[1], c))
# quadratic check
pq = np.polyfit(X, np.array([r['N04'] for r in rows]), 2, w=1 / E); print('quadratic', pq)
# event-wise unbinned regression and correlation
print('corr(N, ndof)', pearsonr(N, nd)[0], ' corr(N, npvs)', pearsonr(N, npv)[0], 'corr(ndof,npvs)', pearsonr(nd, npv)[0])
# N at fixed ndof vs npvs
for lo_, hi_ in ((40, 70), (70, 100), (100, 140)):
    s = (nd > lo_) & (nd < hi_); p = np.polyfit(npv[s], N[s], 1); print(f'ndof {lo_}-{hi_}: dN/dnpvs = {p[0]:.3f}, raw (no PU sub) {np.polyfit(npv[s], z["n05_dz0.2"][s], 1)[0]:.3f}, <ndof> low/high PU {nd[s&lo].mean():.1f}/{nd[s&~lo].mean():.1f}')
json.dump(dict(rows=rows, fits=fits, R=R, n=n, mean_ndof=float(nd.mean()), npvs_median=float(np.median(npv))), open('m1_map.json', 'w'), indent=1, default=float)
# ---------------- sphericity proxy candidates
print('\n--- sphericity: truth distributions'); 
for k in ('St_incmu', 'St_excmu', 'St_incmu_dz1'):
    v = z[k]; print(k, 'mean', v.mean(), 'frac <.55/.55-.7/.7-.85/>.85', [(round(float(np.mean((v >= a) & (v < b))), 3)) for a, b in ((-2, .55), (.55, .7), (.7, .85), (.85, 2))])
ht, st = z['SoftActivityJetHT'], z['sa_all_sum']; rem = np.maximum(ht - st, 0)
print('HT mean', ht.mean(), 'stored sum', st.mean(), 'remainder', rem.mean(), 'true sumpt incmu', z['sumpt_incmu'].mean(), 'frac events 6 stored', np.mean(z['sa_nstored'] == 6))
unc = np.maximum(z['sumpt_incmu'] - ht, 0); pu = np.polyfit(nd, unc, 1); print('unclustered pT (truth sum - HT) vs ndof: slope %.3f icpt %.2f' % (pu[0], pu[1]))
cands = {'P1 stored track-jets': sphericity(st, z['sa_all_xx'], z['sa_all_xy']),
         'P2 + isotropic (HT - stored)': sphericity(st, z['sa_all_xx'], z['sa_all_xy'], rem),
         'P3 + isotropic unclustered 0.25*ndof': sphericity(st, z['sa_all_xx'], z['sa_all_xy'], rem + 0.25 * nd),
         'P3b + isotropic unclustered 0.5*ndof': sphericity(st, z['sa_all_xx'], z['sa_all_xy'], rem + 0.5 * nd)}
for k, v in cands.items():
    print('%-40s spearman vs St_incmu %.3f  pearson %.3f | at fixed ndof (60-100): %.3f | at fixed pt 8-11: %.3f' % (k, spearmanr(v, z['St_incmu'])[0], pearsonr(v, z['St_incmu'])[0],
          spearmanr(v[(nd > 60) & (nd < 100)], z['St_incmu'][(nd > 60) & (nd < 100)])[0], spearmanr(v[z['pt'] < 11], z['St_incmu'][z['pt'] < 11])[0]))
v = sphericity(z['sa_nomu_sum'], z['sa_nomu_xx'], z['sa_nomu_xy']); s = v >= 0
print('nomu P1 vs St_excmu spearman', spearmanr(v[s], z['St_excmu'][s])[0], 'frac defined', s.mean())
print('truth vs ndof spearman', spearmanr(z['St_incmu'], nd)[0], 'truth vs pt', spearmanr(z['St_incmu'], z['pt'])[0], 'excmu vs pt', spearmanr(z['St_excmu'], z['pt'])[0], 'excmu vs ndof', spearmanr(z['St_excmu'], nd)[0])
print('incmu vs excmu', spearmanr(z['St_incmu'], z['St_excmu'])[0])
