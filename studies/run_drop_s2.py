import sys, json; from s2_common import *
from chemomaze.droplet import *
tscale=(35.0/1.1)/tarr
# frames of sensed signal from t=35 s to 160 s every 0.5 s (re-run 2D field)
F=Field2D(m,g,None,dt=20.0); frames=[]; times=[]
dtf=0.5; tf=35.0
while F.t*tscale < 165:
    F.step()
    if F.t*tscale >= tf:
        u=F.u(); s=-pH_of(u)*np.log(10); S=F.grid(s); S=fill_outside(np.nan_to_num(S,nan=-30),m); frames.append(S.astype(np.float32)); times.append(tf); tf+=dtf
fr=Frames(np.array(frames),35.0,dtf)
# route zones
route=nx.dijkstra_path(Gs,start,'GEL',weight='l')[:-1]
dr=nx.multi_source_dijkstra_path_length(G,set(route),weight='l')
skn=np.array(nodes); dval=np.array([dr.get(v,1e9) for v in nodes])
lab=np.zeros(m.shape,int); 
# nearest skeleton node for each pixel
from scipy.spatial import cKDTree
tree=cKDTree(skn); P=np.argwhere(m); _,ii=tree.query(P)
offroute=np.zeros(m.shape,bool); offroute[P[:,0],P[:,1]]=dval[ii]>12   # >~1 mm into a wrong branch
dtg=ndimage.distance_transform_edt(~g); ingoal=(dtg<12)&m
V0=1.0/h   # 1 mm/s in cells/s
sigmas=np.logspace(-3,0,10)
out=[]
for sgm in sigmas:
    r=simulate(fr,m,start,sgm,offroute,ingoal,n=300,V0=V0,tmax=400,seed=int(sgm*1e6)%1000)
    out.append(dict(sigma=float(sgm),P=float(r['success'].mean()),reach=float(r['reached'].mean()),tmed=float(np.nanmedian(r['tarr']))))
    print(out[-1],flush=True)
json.dump(out,open('drop_s2.json','w'))
np.save('frames_s2.npy',fr.F); json.dump(dict(t0=35.0,dt=dtf),open('frames_s2.json','w'))
np.save('offroute.npy',offroute); np.save('ingoal.npy',ingoal)
