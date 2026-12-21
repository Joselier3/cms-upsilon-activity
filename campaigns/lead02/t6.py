"""Test 6 (independent events) and background-injection closure."""
import json, numpy as np, l2
K = ['mu1_ichg', 'mu2_ichg', 'mu1_dxysig', 'mu2_dxysig', 'mu1_sip3d', 'mu2_sip3d', 'run', 'event']
PT13 = (13, 15, 18, 22, 28, 40)
O = {}
# ---- independent trigger samples
d = l2.load(K, sel=lambda d: d['t13'] & (d['m'] > l2.LO) & (d['m'] < l2.HI) & (d['pt'] > 13) & (d['pt'] < 40))
chg = d['mu1_ichg'] + d['mu2_ichg']; A, B = chg <= 0, chg > 0; ay = abs(d['y'])
print('Dimuon13 sample', len(chg), ' not fired by Dimuon8_Barrel: %.3f ; |y|>1.2: %.3f' % ((~d['t8']).mean(), (ay > 1.2).mean()))
def run(name, A, B, **kw):
    O[name] = l2.dratio(d, A, B, label=name, **kw)
run('Dimuon13, |y|<1.2, pT 13-40 (overlaps nominal)', A, B, pe=PT13, extra=ay < 1.2, minn=3000)
run('Dimuon13 & !Dimuon8Barrel, |y|<1.2, pT 13-40', A, B, pe=PT13, nq=4, extra=(ay < 1.2) & ~d['t8'], minn=2000)
run('Dimuon13, 1.2<|y|<2.4, pT 13-40', A, B, pe=PT13, nq=4, extra=(ay >= 1.2) & (ay < 2.4), minn=2000)
run('Dimuon13, 1.2<|y|<1.6', A, B, pe=PT13, nq=4, extra=(ay >= 1.2) & (ay < 1.6), minn=2000)
run('Dimuon13, 1.6<|y|<2.4', A, B, pe=PT13, nq=4, extra=(ay >= 1.6) & (ay < 2.4), minn=2000)
run('Dimuon13 all y, pT 28-40 only', A, B, pe=(28, 33, 40), nq=4, minn=2000)
# ---- nominal sample: injection closure
d = l2.load(K)
chg = d['mu1_ichg'] + d['mu2_ichg']; A, B = chg <= 0, chg > 0
disp = np.minimum(d['mu1_dxysig'], d['mu2_dxysig'])
for cut in (2.0, 3.0):
    T = B & (disp > cut)  # both muons displaced: b-bbar like background template (iso>0)
    q = l2.fit(d['m'][T], free_shape=False); print('template: both muons |dxy|/sig > %g, iso>0: N %d, fitted Y1S fraction %.3f, r21 %.3f r31 %.3f' % (cut, T.sum(), q['v']['n1'] / T.sum(), q['v']['r21'], q['v']['r31']))
T = B & (disp > 3.0)
ic, nc = l2.cells(d); HA = l2.hists(d, ic, nc, A); HT = l2.hists(d, ic, nc, T); HB = l2.hists(d, ic, nc, B)
# background level under 3S in iso>0 relative to iso=0, per cell, from the nominal fits
res = {}
for scale_name, target in (('B/S of iso>0', 1.0), ('2x B/S of iso>0', 2.0)):
    xs = []
    for c in range(nc):
        if HA[c].sum() < 8000 or HT[c].sum() < 300: continue
        qa = l2.fit(h=HA[c]); qb = l2.fit(h=HB[c])
        w3 = abs(l2.CEN - l2.M3 * 0.9988) < 0.15
        bs_b = qb['parts'][3][w3].sum() / qb['parts'][2][w3].sum(); bs_a = qa['parts'][3][w3].sum() / qa['parts'][2][w3].sum()
        need = (target * bs_b - bs_a) * qa['parts'][2][w3].sum()  # background events to add in the 3S window
        k = need / max(HT[c][w3].sum(), 1)
        qi = l2.fit(h=HA[c] + k * HT[c])
        xs.append([qi['v']['r21'] / qa['v']['r21'], qi['v']['r31'] / qa['v']['r31'], (qi['v']['r31'] / qi['v']['r21']) / (qa['v']['r31'] / qa['v']['r21']), HA[c].sum(), k])
    x = np.array(xs); w = x[:, 3]
    m = (x[:, :3] * w[:, None]).sum(0) / w.sum(); sd = np.sqrt((((x[:, :3] - m) ** 2) * w[:, None]).sum(0) / w.sum()) / np.sqrt(len(x))
    print('injection closure (%s): fitted/original  2S/1S %.4f+-%.4f  3S/1S %.4f+-%.4f  3S/2S %.4f+-%.4f  (cells %d, median template scale %.1f)' % (scale_name, m[0], sd[0], m[1], sd[1], m[2], sd[2], len(x), np.median(x[:, 4])))
    res[scale_name] = dict(m=m.tolist(), sd=sd.tolist())
O['injection'] = res
# prompt-tight: does the effect survive when the background-rich category is cleaned?
run('both muons |dxy|/sig<1.5 (prompt-tight)', A, B, extra=np.maximum(d['mu1_dxysig'], d['mu2_dxysig']) < 1.5)
json.dump(O, open('t6.json', 'w'), indent=1)
