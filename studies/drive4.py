import json, sys, numpy as np
from chemomaze.robust import run
SR = np.logspace(-5, -1, 13)
RS = [0.05, 0.1, 0.18, 0.25, 0.35, 0.5, 0.7, 1.0, 1.5]
out = []
for r in RS:
    for p in [5, 6, 7, 8, 9, 10, 11]:
        o = run(10, 'lin', r, f'sat{p}', t0_mode='n2', sigmas=SR, n_mazes=40); o['tag'] = 'mapeq'; o['pka'] = p; out.append(o)
    for e in [0.006, 0.012, 0.024, 0.048, 0.096]:
        o = run(10, 'lin', r, 'kin', eta=e, t0_mode='n2', sigmas=SR, n_mazes=40); o['tag'] = 'mapkin'; out.append(o)
    print(r, flush=True); json.dump(out, open('res4.json', 'w'))
