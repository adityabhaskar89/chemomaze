"""Shared setup for the analysis of the digitized maze of Lagzi et al. (Fig. S2): mask, skeleton network,
2D and network fields, time calibration."""
import sys, json; from chemomaze.network import *
up=3; m,h=load_mask(up); g=gel_mask(m,up)
G,sk=skeleton_graph(m); G=prune(G)
# extend skeleton from the exit-box endpoint to the gel (straight chain along the box midline)
P=np.array(list(G.nodes())); ends=[v for v in G if G.degree(v)==1]
gy,gx=np.argwhere(g).mean(0)
e=min(ends,key=lambda v:(v[0]-gy)**2+(v[1]-gx)**2)
prev=e
for x in range(e[1]-1,int(np.argwhere(g)[:,1].min())-1,-1):
    nv=(e[0],x); G.add_edge(prev,nv,l=1.0); prev=nv
nodes=list(G.nodes()); arr=np.array(nodes)
def nearest(p):  # native (y,x) -> skeleton node
    q=np.array(p)*up+1; return nodes[int(np.argmin(((arr-q)**2).sum(1)))]
gelnodes=[v for v in G if g[v]]
Gs=G.copy(); Gs.add_node('GEL')
for v in gelnodes: Gs.add_edge('GEL',v,l=0.0)
dist=nx.single_source_dijkstra_path_length(Gs,'GEL',weight='l')
start=nearest((55,78))
print('start',start,'path length to gel (mm)', dist[start]*h)
route=nx.dijkstra_path(Gs,start,'GEL',weight='l')
# fields
F=Field2D(m,g,None,dt=20.0); NF=NetField(G,m,g,None,dt=20.0)
sidx=np.array([F.idx[v] for v in nodes])
thr=-UB/(US-UB)
ws=[];wn=[];T=[]
while True:
    F.step(); NF.step()
    w2=F.w[F.idx[start]]; T.append(F.t); ws.append(F.w[sidx].copy()); wn.append(NF.w.copy())
    if w2>=thr and 'tarr' not in dir(): tarr=F.t
    if 'tarr' in dir() and F.t>3*tarr: break
ws=np.array(ws); wn=np.array(wn); T=np.array(T)
print('t_arr (lattice units, D=1)',tarr)
D_eff=(1.0*h*1e-3)**2*tarr/(35.0/1.1)   # cells^2 -> m^2 ; t_arr phys = 35/1.1 s
print('D_eff m2/s',D_eff)
k2=np.searchsorted(T,2*tarr)
err=np.abs(ws[:k2]-wn[:k2]); print('network vs 2D: max |dw|',err.max(),'mean',err.mean())
# relative error in log-sensed signal at nodes beyond the acid front
uS=UB+(US-UB)*ws[:k2]; uN=UB+(US-UB)*wn[:k2]
sS=-pH_of(uS)*np.log(10); sN=-pH_of(uN)*np.log(10)
print('sensed signal ln-units: max diff',np.abs(sS-sN).max(),'median',np.median(np.abs(sS-sN)))
json.dump(dict(tarr=tarr,D_eff=D_eff,h=h,start=list(map(int,start))),open('s2_cal.json','w'))
np.savez('s2_fields.npz',ws=ws,wn=wn,T=T,arr=arr)

