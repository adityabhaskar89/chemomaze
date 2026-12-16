"""Phase diagram: success against acid-to-base inventory ratio and relative noise, 120 mazes x 6 trials per cell."""
import sys, json, numpy as np, time
sys.path.insert(0,'../src')
from chemomaze.robust import run
which=sys.argv[1]
R=[float(x) for x in np.round(np.geomspace(0.05,1.5,14),4)]
S=np.sort(np.append(np.geomspace(1e-5,1e-1,17),4.6e-3))
out=dict(r=R,sig=S.tolist(),P=[],permaze=[])
t=time.time()
for r in R:
    if which=='eq': o=run(10,'lin',r,'sat9','iid',t0_mode='n2',t0_frac=1.0,sigmas=S,n_mazes=120,n_trials=6,seed=600)
    else: o=run(10,'lin',r,'kin','iid',eta=0.024,t0_mode='n2',t0_frac=1.0,sigmas=S,n_mazes=120,n_trials=6,seed=600)
    out['P'].append([float(x) for x in o['popt']]); out['permaze'].append([[int(a),int(b),int(c),int(d)] for a,b,c,d in o['permaze']])
    print(which,r,round(time.time()-t,1),flush=True); json.dump(out,open(f'../data/res6_{which}.json','w'))
