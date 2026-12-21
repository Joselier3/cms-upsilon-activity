"""M7: local-activity double ratio of lead quarkonia-02b, split by topology class and by M1-calibrated activity.
Cell definition copied from campaigns/lead02 (fixed there): 8<pT<28 GeV, iso = sum over both muons of pfRelIso03_chg*pT; A: iso==0, B: iso>0; cells of
8 PV_ndof quantiles x 8 pT bins (8,9,10,11.5,13,15,18,22,28); one three-peak fit per cell and category with the inclusive shape; double ratio B/A per cell;
mean over cells. Two estimators are given: weights from the cell populations n_A n_B/(n_A+n_B) (primary here, because the closure test showed that the
relative-error weights of lead02 are biased low by 2-4% in splits with few events per cell), and the lead02 relative-error weights (for comparison). In each split the PV_ndof quantiles are recomputed inside the split (activity quartiles use 2 sub-quantiles).
Variations: cubic background, free signal shape, Run G/H, pileup halves. Closure: iso flag replaced by a random flag with the same probability."""
import csv, numpy as np, md
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
d = md.load(); s = d['pt'] < 28; d = {k: v[s] for k, v in d.items()}; n = len(d['m']); rng = np.random.default_rng(3)
PTE = np.array([8, 9, 10, 11.5, 13, 15, 18, 22, 28.]); med = np.median(d['PV_npvs'])
ip = np.clip(np.searchsorted(PTE, d['pt'], side='right') - 1, 0, 7); B = d['iso'] > 0
def dratio(mask, flag, nq=8, minn=8000, **kw):
    idx_all = np.full(n, -1, np.int64); w = np.where(mask)[0]
    q = md.qedges(d['PV_ndof'][w], nq); idx_all[w] = np.clip(np.searchsorted(q, d['PV_ndof'][w], side='right') - 1, 0, nq - 1) * 8 + ip[w]
    HA = md.hists(d, idx_all, nq * 8, ~flag); HB = md.hists(d, idx_all, nq * 8, flag); xs, es, ws = [], [], []
    for c in range(nq * 8):
        if HA[c].sum() < minn or HB[c].sum() < minn: continue
        a, b = md.fit(HA[c], **kw), md.fit(HB[c], **kw)
        if not (a['valid'] and b['valid']): continue
        x = [b[r] / a[r] for r in ('r21', 'r31', 'r32')]; e = [x[k] * np.hypot(a[er] / a[r], b[er] / b[r]) for k, (r, er) in enumerate((('r21', 'e21'), ('r31', 'e31'), ('r32', 'e32')))]
        if max(e[k] / x[k] for k in range(3)) > 0.3 or min(x) <= 0: continue          # failed or meaningless cell fit
        xs.append(x); es.append(e); ws.append(HA[c].sum() * HB[c].sum() / (HA[c].sum() + HB[c].sum()))
    if len(xs) < 2: return None
    x, e = np.array(xs), np.array(es); wt = (x / e)**2; mu = (wt * x).sum(0) / wt.sum(0); er = np.sqrt((wt**2 * e**2).sum(0)) / wt.sum(0); c2 = (((x - mu) / e)**2).sum(0)
    # second estimator: weights from the cell populations only (independent of the fitted values, so free of the weight-value correlation at low statistics)
    wc = np.array(ws)[:, None] * np.ones(3); muc = (wc * x).sum(0) / wc.sum(0); erc = np.sqrt((wc**2 * e**2).sum(0)) / wc.sum(0)
    return dict(mu=muc, er=erc, chi2=(((x - muc) / e)**2).sum(0), ncell=len(x), mu_l2=mu, er_l2=er)
AQ = md.qedges(d['PV_ndof'], 4)
SPL = [('all', 'all 8<pT<28', np.ones(n, bool), 8)]
SPL += [('sphericity', md.SNAMES[c], d['scls'] == c, 8) for c in range(4)] + [('jets', md.JNAMES[c], d['jcls'] == c, 8) for c in range(3)]
SPL += [('Upsilon-as-one-object sphericity', md.SNAMES[c], d['ucls'] == c, 8) for c in range(4)]
SPL += [('recoil-only sphericity', md.SNAMES[c], d['rcls'] == c, 8) for c in range(4)]
SPL += [('activity quartile', 'PV_ndof %.0f-%.0f' % (max(AQ[i], 0), min(AQ[i + 1], 300)), (d['PV_ndof'] >= AQ[i]) & (d['PV_ndof'] < AQ[i + 1]), 2) for i in range(4)]
rows = []
for grp, name, mask, nq in SPL:
    nom = dratio(mask, B, nq)
    if nom is None: print(name, 'too few cells'); continue
    pk = mask & (abs(d['m'] - 9.45) < 0.13); fB = float(B[mask].mean())
    row = dict(split=grp, cls=name, n_dimuons=int(mask.sum()), frac_iso_gt0=fB, ndof_mean=float(d['PV_ndof'][pk].mean()), ntrk_approx_mean=float(md.ntrk(d['PV_ndof'][pk]).mean()), pt_mean=float(d['pt'][pk].mean()), n_cells=nom['ncell'])
    var = {'cubic_bkg': dratio(mask, B, nq, cubic=True), 'free_shape': dratio(mask, B, nq, free_shape=True)}
    hv = {'Run2016G': dratio(mask & ~d['isH'], B, nq, minn=4000), 'Run2016H': dratio(mask & d['isH'], B, nq, minn=4000), 'lowPU': dratio(mask & (d['PV_npvs'] <= med), B, nq, minn=4000), 'highPU': dratio(mask & (d['PV_npvs'] > med), B, nq, minn=4000)} if grp in ('all', 'Upsilon-as-one-object sphericity', 'jets', 'activity quartile') else {}
    clo = dratio(mask, rng.random(n) < fB, nq)
    for k, r in enumerate(('R21', 'R31', 'R32')):
        row['DR_' + r] = nom['mu'][k]; row['DR_' + r + '_stat'] = nom['er'][k]; row['DR_' + r + '_chi2'] = nom['chi2'][k]
        row['DR_' + r + '_sys_model'] = max(abs(v['mu'][k] - nom['mu'][k]) for v in var.values() if v)
        for a, v in hv.items(): row['DR_' + r + '_' + a] = v['mu'][k] if v else np.nan
        row['closure_' + r] = clo['mu'][k] if clo else np.nan; row['closure_' + r + '_err'] = clo['er'][k] if clo else np.nan
        row['DR_' + r + '_lead02_weights'] = nom['mu_l2'][k]; row['DR_' + r + '_lead02_weights_stat'] = nom['er_l2'][k]; row['closure_' + r + '_lead02_weights'] = clo['mu_l2'][k] if clo else np.nan
    rows.append(row)
    print('%-24s %-26s f(iso>0) %.3f Ntrk %.1f pT %.1f | 2S/1S %.4f+-%.4f(sys %.4f) 3S/1S %.4f+-%.4f(sys %.4f) 3S/2S %.4f+-%.4f(sys %.4f) | G/H %.3f/%.3f PU %.3f/%.3f | closure 3S/2S %.4f+-%.4f 3S/1S %.4f | cells %d | lead02-weights 3S/2S %.4f+-%.4f closure %.4f' % (
        grp, name, fB, row['ntrk_approx_mean'], row['pt_mean'], row['DR_R21'], row['DR_R21_stat'], row['DR_R21_sys_model'], row['DR_R31'], row['DR_R31_stat'], row['DR_R31_sys_model'], row['DR_R32'], row['DR_R32_stat'], row['DR_R32_sys_model'],
        row.get('DR_R32_Run2016G', np.nan), row.get('DR_R32_Run2016H', np.nan), row.get('DR_R32_lowPU', np.nan), row.get('DR_R32_highPU', np.nan), row['closure_R32'], row['closure_R32_err'], row['closure_R31'], nom['ncell'], row['DR_R32_lead02_weights'], row['DR_R32_lead02_weights_stat'], row['closure_R32_lead02_weights']), flush=True)
keys = list(dict.fromkeys(k for r in rows for k in r))
with open('tables/M7_local_activity_double_ratio.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, keys); w.writeheader(); [w.writerow({k: (round(v, 5) if isinstance(v, (float, np.floating)) else v) for k, v in r.items()}) for r in rows]
fig, ax = plt.subplots(1, 1, figsize=(12, 6)); y = np.arange(len(rows))[::-1]
for k, (r, c) in enumerate((('R21', 'C0'), ('R31', 'C3'), ('R32', 'k'))):
    ax.errorbar([q['DR_' + r] for q in rows], y + 0.2 * (k - 1), xerr=[np.hypot(q['DR_' + r + '_stat'], q['DR_' + r + '_sys_model']) for q in rows], fmt='o', color=c, ms=4, label={'R21': 'Y(2S)/Y(1S)', 'R31': 'Y(3S)/Y(1S)', 'R32': 'Y(3S)/Y(2S)'}[r])
ax.errorbar([q['closure_R32'] for q in rows], y - 0.38, xerr=[q['closure_R32_err'] for q in rows], fmt='s', color='gray', ms=3, label='closure (random flag), Y(3S)/Y(2S)')
ax.axvline(1, color='gray', lw=.8); ax.set_yticks(y); ax.set_yticklabels(['%s: %s' % (q['split'], q['cls']) for q in rows], fontsize=8); ax.set_xlabel('double ratio (charged activity within dR<0.3 of a muon) / (none), at fixed PV_ndof and pT'); ax.legend(fontsize=8)
ax.set_title('M7: local-activity double ratio by topology class and activity'); plt.tight_layout(); plt.savefig('plots/M7_local_activity.png', dpi=110)
