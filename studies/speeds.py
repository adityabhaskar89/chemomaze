import sys, json; from s2_common import *
T=[0,1.12,1.68,2.10,2.66,3.22,3.43,3.92,4.61,15.94,18.90,19.47,23.45,27.64,28.55,29.46,30.52,31.21,38.11,48.79]
A=[(55.4,78.2) if False else (52.4,88.9),(41.0,78.0),(42.4,78.1),(62.0,78.4),(68.1,83.8),(67.4,101.8),(68.0,106.6),(63.3,107.5),(60.7,107.2),(67.2,106.1),(68.5,85.5),(66.8,79.9),(68.0,95.6),(78.2,107.2),(82.9,94.1),(82.3,86.7),(82.7,64.9),(82.9,45.1),(100.6,50.8),(110.6,31.2)]
B=[(55.4,78.2),(67.9,79.7),(68.3,85.1),(68.2,98.0),(72.8,107.5),(82.0,98.3),(83.4,91.8),(82.6,79.0),(82.6,59.3),(83.0,77.3),(82.8,64.2),(82.5,50.9),(81.9,50.2),(81.7,49.9),(81.3,50.4),(83.1,41.9),(89.8,36.5),(96.8,43.7),(110.9,49.1),(110.6,31.2)]
out={}
for name,Pp in (('A',A),('B',B)):
    segs=[]
    for k in range(len(T)-1):
        a=nearest(Pp[k]); b=nearest(Pp[k+1]); d=nx.dijkstra_path_length(G,a,b,weight='l')*h
        segs.append((T[k],T[k+1],d,d/(T[k+1]-T[k])))
    tot=sum(s[2] for s in segs); mv=[s for s in segs if s[3]>0.3]
    tm=sum(s[1]-s[0] for s in mv)
    print(name,'total path mm',round(tot,1),'moving time',round(tm,1),'mean moving speed',round(sum(s[2] for s in mv)/tm,2),'max seg speed',round(max(s[3] for s in segs),2))
    out[name]=dict(total=tot,moving_time=tm,speed=sum(s[2] for s in mv)/tm,segs=segs)
json.dump(out,open('speeds.json','w'),indent=1)
