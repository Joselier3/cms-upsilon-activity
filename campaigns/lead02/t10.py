"""Rotated-cone control with track-jets (full statistics)."""
import json, numpy as np, l2
z = np.load('ups3.npz'); d = {k: z[k] for k in z.files}
A0, B0 = d['iso'] <= 0, d['iso'] > 0
print('events', len(d['m']), ' P(iso>0) %.3f' % B0.mean())
for k in ('n_rot_0.4', 'n_rot_0.6', 'n_mir_0.4', 'n_mir_0.6', 'n_near_0.8', 'nsaj_clean'):
    print('  %-12s P(>=1) %.3f   P(>=1 | iso>0) %.3f  P(>=1 | iso=0) %.3f' % (k, (d[k] > 0).mean(), (d[k][B0] > 0).mean(), (d[k][A0] > 0).mean()))
O = {}
def run(name, A, B, **kw): O[name] = l2.dratio(d, A, B, label=name, **kw)
run('NOMINAL (re-read): iso>0 vs iso=0', A0, B0)
run('track-jet in cones rotated +-90deg (R=0.4): >=1 vs 0', d['n_rot_0.4'] == 0, d['n_rot_0.4'] > 0)
run('track-jet in rotated cones (R=0.6): >=1 vs 0', d['n_rot_0.6'] == 0, d['n_rot_0.6'] > 0)
run('rotated cones R=0.6 | iso=0 only', A0 & (d['n_rot_0.6'] == 0), A0 & (d['n_rot_0.6'] > 0), minn=3000)
run('rotated cones R=0.6 | iso>0 only', B0 & (d['n_rot_0.6'] == 0), B0 & (d['n_rot_0.6'] > 0))
far = d['etamin'] > 0.6
run('eta-mirrored+rotated cones R=0.6 (|eta_mu|>0.6)', far & (d['n_mir_0.6'] == 0), far & (d['n_mir_0.6'] > 0), nq=4, minn=3000)
run('rotated cones R=0.6 (|eta_mu|>0.6, same events)', far & (d['n_rot_0.6'] == 0), far & (d['n_rot_0.6'] > 0), nq=4, minn=3000)
run('track-jet 0.4<dR<0.8 of a muon: >=1 vs 0', d['n_near_0.8'] == 0, d['n_near_0.8'] > 0)
run('track-jet 0.4<dR<0.8 of a muon | iso=0', A0 & (d['n_near_0.8'] == 0), A0 & (d['n_near_0.8'] > 0), minn=3000)
run('iso>0 vs iso=0 | no track-jet within 0.8 or in rotated cones', A0 & (d['n_near_0.8'] == 0) & (d['n_rot_0.6'] == 0), B0 & (d['n_near_0.8'] == 0) & (d['n_rot_0.6'] == 0), minn=3000)
run('any clean track-jet in event: >=3 vs <=1', d['nsaj_clean'] <= 1, d['nsaj_clean'] >= 3)
json.dump(O, open('t10.json', 'w'), indent=1)
