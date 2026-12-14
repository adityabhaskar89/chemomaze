import json, sys, numpy as np
from chemomaze.robust import run
SR = np.logspace(-5, -1, 13)                       # relative (ln c_p) noise
SP = np.log(10) * np.logspace(-3, np.log10(0.5), 13)  # pH-unit noise mapped to ln c_p for the unsaturated sensor
jobs = []
for r in [0.05, 0.1, 0.25, 0.5, 0.8, 1.0, 1.5, None]: jobs.append(dict(tag='inv', r=r, kind='kin', t0_mode='n2', sigmas=SR))
for k in ['sat5', 'sat7', 'sat9', 'sat11', 'log']: jobs.append(dict(tag='pka', r=0.25, kind=k, t0_mode='n2', sigmas=SR))
for e in [0.012, 0.048]: jobs.append(dict(tag='eta', r=0.25, kind='kin', eta=e, t0_mode='n2', sigmas=SR))
for g in [0.3, 3.0]: jobs.append(dict(tag='gamma', r=0.25, kind='kin', gamma=g, t0_mode='n2', sigmas=SR))
for nz in ['iid', 't3', 'frozen', 'smooth', 'hetero']: jobs.append(dict(tag='noise', r=None, kind='log', noise=nz, t0_mode='tarr', sigmas=SP))
jobs.append(dict(tag='diff', field='two', r=0.25, kind='kin', dratio=1.75, t0_mode='n2', sigmas=SR))
jobs.append(dict(tag='diff', field='two', r=None, kind='log', dratio=1.75, t0_mode='tarr', sigmas=SP))
jobs.append(dict(tag='diff', field='lin', r=None, kind='log', dratio=1.0, t0_mode='tarr', sigmas=SP))
out = []
for jb in jobs:
    tag = jb.pop('tag'); res = run(10, n_mazes=40, **jb); res['tag'] = tag; out.append(res)
    print(tag, jb.get('r'), jb.get('kind'), jb.get('noise', ''), jb.get('gamma', ''), jb.get('eta', ''), jb.get('dratio', ''),
          'P0', round(res['popt'][0], 2), 'half', res.get('sig_half'), 'maxdev', round(res['maxdev'], 3), flush=True)
    json.dump(out, open('res3.json', 'w'))
