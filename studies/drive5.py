"""Design map with maze-level bootstrap intervals: 120 independent mazes per cell, 6 trials each,
at the noise levels of Fig. 8."""
import sys, json, numpy as np

from chemomaze.robust import run
which=sys.argv[1]; R=[0.05,0.1,0.18,0.25,0.35,0.5,0.7,1.0,1.5]
out=[]
rng=np.random.default_rng(0)
def boot(pm,B=2000):
    k=np.array([x[2] for x in pm]); n=np.array([x[3] for x in pm]); M=len(k)
    idx=rng.integers(0,M,(B,M)); p=k[idx].sum(1)/n[idx].sum(1); return np.percentile(p,[2.5,97.5]).tolist()
ys=[5,6,7,8,9,10,11] if which=='eq' else [0.006,0.012,0.024,0.048,0.096]
for y in ys:
    for r in R:
        if which=='eq': o=run(10,'lin',r,f'sat{y}','iid',t0_mode='n2',t0_frac=1.0,sigmas=np.array([4.6e-3]),n_mazes=120,n_trials=6,seed=500)
        else: o=run(10,'lin',r,'kin','iid',eta=y,t0_mode='n2',t0_frac=1.0,sigmas=np.array([1e-4]),n_mazes=120,n_trials=6,seed=500)
        pm=o['permaze']; ci=boot(pm)
        out.append(dict(y=y,r=r,P=o['popt'][0],ci=ci,theory=o['theory'][0])); print(y,r,round(o['popt'][0],3),np.round(ci,3),flush=True)
        json.dump(out,open(f'res5_{which}.json','w'))
