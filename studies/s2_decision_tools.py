import sys, json; from s2_common import *
from scipy.stats import norm
from scipy.optimize import minimize_scalar
tscale=(35.0/1.1)/tarr; ix={v:i for i,v in enumerate(nodes)}
def walk(src_node, toward, d=7):
    """probe node at path distance d from src_node in the direction of neighbor 'toward'"""
    prev=src_node; cur=toward; k=1
    while k<d:
        nxt=[x for x in G[cur] if x!=prev]
        if not nxt: break
        nxt=min(nxt,key=lambda x: G[cur][x]['l']); prev,cur=cur,nxt; k+=1
    return cur
def s_of(warr,node):
    u=UB+(US-UB)*warr[ix[node]]; return float(-pH_of(np.array([u]))[0]*np.log(10))
J=contract_junctions(G)
def jcluster(p):
    q=np.array(p)*up; return min(J,key=lambda c: np.sum((np.mean(c,0)-q)**2))
def branches(Jc):
    out=[]
    for v in Jc:
        for x in G[v]:
            if x not in Jc: out.append((v,x))
    return out
def contrasts(Jc, came_from_dir, chosen_dir, tsec, W):
    kk=int(np.argmin(np.abs(T*tscale-tsec)))
    br=branches(Jc); pr=[walk(v,x) for v,x in br]
    native=[np.array(p)/up for p in pr]
    def pick(d): return int(np.argmin([np.sum((n-np.array(d))**2) for n in native]))
    i_from=pick(came_from_dir); i_ch=pick(chosen_dir)
    dg=[dist.get(p,np.inf) for p in pr]
    cand=[i for i in range(len(pr)) if i!=i_from]
    best=min(cand,key=lambda i: dg[i])
    s=[s_of(W[kk],p) for p in pr]
    return dict(best=best,chosen=i_ch,cand=cand,s=s,dg=dg)
