import json, sys
from chemomaze.finite import run
jobs=[]
for r,k in [(None,'kin'),(None,'sat9'),(0.25,'kin'),(0.5,'kin'),(0.8,'kin'),(0.25,'sat9'),(0.25,'sat7'),(0.25,'log')]:
    jobs.append((10,r,k,1.0))
for tf in [0.5,2,4,8]: jobs.append((10,0.25,'kin',tf))
for n in [6,14,18]: jobs.append((n,0.25,'kin',1.0))
out=[]
for (n,r,k,tf) in jobs:
    res=run(n,r,k,tf,n_mazes=40); out.append(res)
    print(n,r,k,tf,'P0',round(res['popt'][0],2),'half',res.get('sig_half'),'acid',round(res['acid_frac'],2),'Δ',res['med_contrast'],'lr0',round(res['lenratio'][0],2),flush=True)
    json.dump(out,open('res2.json','w'))
