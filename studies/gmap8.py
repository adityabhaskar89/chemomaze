import sys,json,numpy as np; from chemomaze.robust import run
out={}
for kind in ('sat9','log'):
    for r in (0.05,0.1,0.25,0.5,1.0,None):
        o=run(8,'lin',r,kind,'iid',t0_mode='n2',t0_frac=1.0,sigmas=np.array([0.003*0.154,0.03*0.154]),n_mazes=40,n_trials=6)
        out[f'{kind}|{r}']=o['popt']; print(kind,r,np.round(o['popt'],3),flush=True)
json.dump(out,open('gmap8.json','w'))
