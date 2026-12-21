"""Tests 3 and 7: kinematics and coherence of the physics reading (existing skim)."""
import json, numpy as np, l2
K = ['mu1_ichg', 'mu2_ichg', 'mu1_pt', 'mu2_pt', 'mu1_eta', 'mu2_eta', 'mu1_phi', 'mu2_phi', 'mu1_q', 'ueta', 'phi', 'PV_npvs', 'isH']
d = l2.load(K); k = l2.kin(d)
i1, i2 = d['mu1_ichg'], d['mu2_ichg']; chg = i1 + i2; A, B = chg <= 0, chg > 0
lead1 = d['mu1_pt'] >= d['mu2_pt']; il = np.where(lead1, i1, i2); it = np.where(lead1, i2, i1)
dphi = lambda a, b: (a - b + np.pi) % (2 * np.pi) - np.pi
dru1 = np.hypot(d['mu1_eta'] - d['ueta'], dphi(d['mu1_phi'], d['phi'])); dru2 = np.hypot(d['mu2_eta'] - d['ueta'], dphi(d['mu2_phi'], d['phi']))
drl = np.where(lead1, dru1, dru2); drt = np.where(lead1, dru2, dru1)
print('fraction with dR(mumu)<0.6 (cone-cone overlap): %.4f ; <0.7: %.4f ; median dR(mumu) %.2f' % ((k['drmm'] < 0.6).mean(), (k['drmm'] < 0.7).mean(), np.median(k['drmm'])))
print('median dR(lead mu, Ups axis) %.2f  dR(trail mu, Ups axis) %.2f' % (np.median(drl), np.median(drt)))
# crude window-based state kinematics (signal windows, no bkg subtraction) to show how different the states are
for nm, M in (('1S', l2.M1), ('2S', l2.M2), ('3S', l2.M3)):
    w = (abs(d['m'] - M * 0.9988) < 0.1) & (d['pt'] > 13) & (d['pt'] < 15)
    print('  window %s pT 13-15: <lead pT> %.3f <trail pT> %.3f <dRmm> %.3f <|costh|> %.3f <etamax> %.3f  P(iso>0) raw %.4f' % (nm, k['lead'][w].mean(), k['trail'][w].mean(), k['drmm'][w].mean(), abs(k['costh'][w]).mean(), k['etamax'][w].mean(), B[w].mean()))
O = {}
def run(name, A, B, **kw):
    O[name] = l2.dratio(d, A, B, label=name, **kw)
run('NOMINAL', A, B)
print('--- kinematic sub-bins (4 ndof x 8 pT cells each)')
def sub(var, name, edges):
    for lo, hi in zip(edges[:-1], edges[1:]):
        run('%s in [%.2f,%.2f)' % (name, lo, hi), A, B, nq=4, extra=(var >= lo) & (var < hi), minn=3000)
sub(abs(k['costh']), '|cos th_HX|', [0, 0.15, 0.3, 0.45, 1.01])
sub(k['trail'], 'trailing mu pT', [3, 4.5, 5.5, 7, 100])
sub(k['etamax'], 'max |eta_mu|', [0, 0.6, 1.0, 1.4, 2.5])
sub(k['drmm'], 'dR(mu,mu)', [0, 0.9, 1.2, 1.6, 6])
sub(k['deta'], '|deta(mu,mu)|', [0, 0.3, 0.7, 1.1, 5])
print('--- per-muon and proximity to the Upsilon axis')
run('leading mu only non-iso vs both iso', A, (il > 0) & (it <= 0))
run('trailing mu only non-iso vs both iso', A, (it > 0) & (il <= 0))
run('both non-iso vs both iso', A, (it > 0) & (il > 0))
for lo, hi in ((8, 11.5), (11.5, 18), (18, 28)):
    s = (d['pt'] >= lo) & (d['pt'] < hi)
    print('   pT %g-%g: median dR(cone axis, Ups axis) lead %.2f trail %.2f' % (lo, hi, np.median(drl[s]), np.median(drt[s])))
    run('pT %g-%g: all' % (lo, hi), A, B, extra=s)
    run('pT %g-%g: lead only' % (lo, hi), A, (il > 0) & (it <= 0), extra=s)
    run('pT %g-%g: trail only' % (lo, hi), A, (it > 0) & (il <= 0), extra=s)
print('--- dose (charged pT sum in both cones)')
for lo, hi in ((0, 0.75), (0.75, 1.5), (1.5, 3), (3, 6), (6, 1e9)):
    run('dose %g-%g GeV' % (lo, hi), A, (chg > lo) & (chg <= hi), minn=3000)
print('--- pileup and period')
med = np.median(d['PV_npvs'])
run('PV_npvs < median', A, B, extra=d['PV_npvs'] < med); run('PV_npvs >= median', A, B, extra=d['PV_npvs'] >= med)
run('Run2016G', A, B, extra=~d['isH']); run('Run2016H', A, B, extra=d['isH'])
json.dump(O, open('t3.json', 'w'), indent=1)
