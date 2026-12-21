import csv, numpy as np
r = [x for x in csv.DictReader(open('tables/M5_mean_pt_per_state.csv')) if x['range'] == 'pT 8-50']
f = lambda k: np.array([float(x[k]) for x in r])
for a in ('lowPU', 'highPU', 'Run2016G', 'Run2016H'):
    print(a, '3S-1S:', np.round(f(f'meanpt_3S_{a}') - f(f'meanpt_1S_{a}'), 3), ' 2S-1S:', np.round(f(f'meanpt_2S_{a}') - f(f'meanpt_1S_{a}'), 3))
print('nominal 3S-1S', np.round(f('d31'), 3), '2S-1S', np.round(f('d21'), 3))
print('1S lowPU', np.round(f('meanpt_1S_lowPU'), 2), 'highPU', np.round(f('meanpt_1S_highPU'), 2))
