import sys, json; from s2_common import *
from s2_decision_tools import *
from scipy.stats import norm
from scipy.optimize import minimize_scalar
route=nx.dijkstra_path(Gs,start,'GEL',weight='l')[:-1]; rset=set(route)
Jr=[c for c in J if any(v in rset for v in c)]
terms=[]
# start: up vs down
kk=lambda tsec:int(np.argmin(np.abs(T*tscale-tsec)))
nb=list(G[start]); pr=[walk(start,x) for x in nb]; s=[s_of(ws[kk(35.0)],p) for p in pr]
dg=[dist[p] for p in pr]; b=int(np.argmin(dg)); terms+= [s[b]-s[o] for o in range(len(pr)) if o!=b]
for Jc in Jr:
    v0=[v for v in Jc if v in rset][0]
    tpass=35.0+(dist[start]-dist[v0])*h/1.0
    br=branches(Jc); pr=[walk(v,x) for v,x in br]; dg=np.array([dist.get(p,np.inf) for p in pr])
    order=np.argsort(dg); best=order[0]; came=order[-1]  # origin branch is farthest from gel along route? use route membership
    # origin = branch whose probe is on route and farther from gel than junction
    came=[i for i,p in enumerate(pr) if p in rset and dist[p]>dist[v0]]
    s_=[s_of(ws[kk(tpass)],p) for p in pr]
    for o in range(len(pr)):
        if o==best or o in came: continue
        terms.append(s_[best]-s_[o])
    print(np.round(np.mean(Jc,0)/up).astype(int), 'tpass',round(tpass,1),'terms',np.round([s_[best]-s_[o] for o in range(len(pr)) if o!=best and o not in came],3))
terms=np.array(terms)
d=json.load(open('drop_s2.json')); sg=np.array([x['sigma'] for x in d]); P=np.array([x['P'] for x in d])
def Pth(se): return np.prod(norm.cdf(terms/(np.sqrt(2)*se)))
def loss(lc): return np.sum((np.array([Pth(np.exp(lc)*s) for s in sg])-P)**2)
r=minimize_scalar(loss,bounds=(-5,3),method='bounded'); c=np.exp(r.x)
pred=[Pth(c*s) for s in sg]
print('c',c,'rms',np.sqrt(r.fun/len(sg)))
for s,p,q in zip(sg,P,pred): print(round(s,4),p,round(q,3))
json.dump(dict(c=float(c),terms=terms.tolist(),sigma=sg.tolist(),P=P.tolist(),pred=list(map(float,pred))),open('drop_theory.json','w'))
