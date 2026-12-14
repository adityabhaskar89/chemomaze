from s2_common import *
# ---------------- junction analysis ----------------
J=contract_junctions(G)
tscale=(35.0/1.1)/tarr      # seconds per lattice time unit
ix={v:i for i,v in enumerate(nodes)}
def branch_probe(J0, nb, d=7):
    """walk from junction cluster J0 through neighbor nb for d steps; return node"""
    prev=None; cur=nb; seen=set(J0); k=0
    while k<d:
        seen.add(cur); nxt=[x for x in G[cur] if x not in seen]
        if not nxt: break
        cur=nxt[0]; k+=1
    return cur
def sensed_at(warr,node): 
    u=UB+(US-UB)*warr[ix[node]]; return float(-pH_of(np.array([u]))[0]*np.log(10))
res=[]
for Jc in J:
    c=tuple(np.round(np.mean(Jc,0)/up).astype(int))
    nbs=set(x for v in Jc for x in G[v] if x not in Jc)
    probes=[branch_probe(Jc,nb) for nb in nbs]
    dg=[dist.get(p,np.inf) for p in probes]
    best=int(np.argmin(dg))
    rows=[]
    for tsec in (35,40,45,50,60,70,85):
        kk=int(np.argmin(np.abs(T*tscale-tsec)))
        s2=[sensed_at(ws[kk],p) for p in probes]; sn=[sensed_at(wn[kk],p) for p in probes]
        rows.append(dict(t=tsec,s2=s2,sn=sn))
    res.append(dict(J=list(map(int,c)),probes_native=[list(map(int,np.array(p)//up)) for p in probes],dgel_mm=[float(x*h) for x in dg],best=best,rows=rows))
json.dump(res,open('s2_junctions.json','w'),indent=1)
for r in res:
    print('J',r['J'],'branches',r['probes_native'],'dgel',np.round(r['dgel_mm'],1))
    for row in r['rows'][::2]:
        print('   t',row['t'],'2D',np.round(row['s2'],2),'net',np.round(row['sn'],2))
