"""Test 1: variable independence."""
import json, numpy as np, l2
K = ['mu1_ichg', 'mu2_ichg', 'mu1_iall', 'mu2_iall', 'mu1_imini', 'mu2_imini', 'mu1_jetIdx', 'mu2_jetIdx', 'mu1_jetpt', 'mu2_jetpt',
     'dr_JetClean_u', 'dr_JetClean_m1', 'dr_JetClean_m2', 'dr_SoftActivityJet_u', 'dr_SoftActivityJet_m1', 'dr_SoftActivityJet_m2',
     'dr_IsoTrackPV_u', 'dr_IsoTrackPV_m1', 'dr_IsoTrackPV_m2', 'dr_IsoTrack_m1', 'dr_IsoTrack_m2', 'pt_SoftActivityJet_m1', 'pt_SoftActivityJet_m2', 'nJet', 'nIsoTrack']
d = l2.load(K)
chg = d['mu1_ichg'] + d['mu2_ichg']
n1 = np.maximum(d['mu1_iall'] - d['mu1_ichg'], 0); n2 = np.maximum(d['mu2_iall'] - d['mu2_ichg'], 0); neu = n1 + n2
neu = np.where(neu < 1e-3, 0, neu)
mini = d['mu1_imini'] + d['mu2_imini']
print('P(chg>0) %.3f P(neu>0) %.3f P(mini>0) %.3f  P(neu>0|chg=0) %.3f P(neu>0|chg>0) %.3f' % ((chg > 0).mean(), (neu > 0).mean(), (mini > 0).mean(), (neu[chg <= 0] > 0).mean(), (neu[chg > 0] > 0).mean()))
print('neu quantiles | >0', np.quantile(neu[neu > 0], [.1, .5, .9]), ' chg | >0', np.quantile(chg[chg > 0], [.1, .5, .9]), 'min chg>0', chg[chg > 0].min())
injet = (d['mu1_jetIdx'] >= 0) | (d['mu2_jetIdx'] >= 0)
saj_mu = np.minimum(d['dr_SoftActivityJet_m1'], d['dr_SoftActivityJet_m2']); saj_u = d['dr_SoftActivityJet_u']
jc_mu = np.minimum(d['dr_JetClean_m1'], d['dr_JetClean_m2']); jc_u = d['dr_JetClean_u']
it_mu = np.minimum(d['dr_IsoTrackPV_m1'], d['dr_IsoTrackPV_m2'])
print('P(injet) %.3f  P(saj<0.4 of mu) %.3f P(saj 0.4-0.8) %.3f  P(isotrkPV<0.3) %.4f P(cleanjet<0.8 of mu) %.3f' % (injet.mean(), (saj_mu < 0.4).mean(), ((saj_mu >= 0.4) & (saj_mu < 0.8)).mean(), (it_mu < 0.3).mean(), (jc_mu < 0.8).mean()))
O = {}
def run(name, A, B, **kw):
    O[name] = l2.dratio(d, A, B, label=name, **kw)
c0 = chg <= 0
run('NOMINAL chg>0 vs chg=0', c0, ~c0)
run('neutral>0 vs =0 | chg=0', c0 & (neu <= 0), c0 & (neu > 0))
run('neutral>0 vs =0 | chg>0', ~c0 & (neu <= 0), ~c0 & (neu > 0))
run('neutral>0 vs =0 (all)', neu <= 0, neu > 0)
run('neutral>1GeV vs =0 | chg=0', c0 & (neu <= 0), c0 & (neu > 1))
run('chg>0 vs =0 | neutral=0', c0 & (neu <= 0), ~c0 & (neu <= 0))
run('chg>0 vs =0 | neutral>0', c0 & (neu > 0), ~c0 & (neu > 0))
run('mini(R=0.2) chg>0 vs mini=0', mini <= 0, mini > 0)
run('annulus only (chg>0,mini=0) vs chg=0', c0, ~c0 & (mini <= 0))
run('inner (mini>0) vs chg=0', c0, mini > 0)
run('muon in a jet(pT>15) vs none', ~injet, injet)
run('muon in jet vs none | chg=0', c0 & ~injet, c0 & injet, minn=3000)
run('trackjet within 0.4 of a muon vs none<0.8', saj_mu >= 0.8, saj_mu < 0.4)
run('trackjet 0.4-0.8 of a muon vs none<0.8', saj_mu >= 0.8, (saj_mu >= 0.4) & (saj_mu < 0.8))
run('trackjet 0.4-0.8 of muon vs none<0.8 | chg=0', c0 & (saj_mu >= 0.8), c0 & (saj_mu >= 0.4) & (saj_mu < 0.8), minn=3000)
run('trackjet within 0.4 of Ups axis vs none<0.8', saj_u >= 0.8, saj_u < 0.4)
run('clean jet within 0.8 of a muon vs none', jc_mu >= 0.8, jc_mu < 0.8)
run('clean jet within 0.8 of Ups axis vs none', jc_u >= 0.8, jc_u < 0.8)
run('PV IsoTrack within 0.3 of a muon vs none', it_mu >= 0.3, it_mu < 0.3, minn=1500)
json.dump(O, open('t1.json', 'w'), indent=1)
