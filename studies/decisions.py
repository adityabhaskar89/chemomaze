from s2_common import *
from s2_decision_tools import *
T0=35.0
# decisions: (droplet, junction approx, came-from point, chosen point, frame time)
D=[('A',None,(62,78),(41,78),0.5),     # start: corridor, came from 'none'
   ('A',(68,107),(68,100),(62,107),3.6),
   ('A',(68,107),(64,107),(76,107),25.0),
   ('A',(82,108),(76,107),(82,100),27.9),
   ('A',(82,93),(82,100),(82,86),28.6),
   ('A',(83,79),(82,86),(83,72),29.5),
   ('A',(83,51),(83,58),(83,44),30.9),
   ('A',(83,37),(83,44),(92,36),31.6),
   ('B',None,(41,78),(62,78),0.5),
   ('B',(68,107),(68,100),(76,107),2.8),
   ('B',(82,108),(76,107),(82,100),3.1),
   ('B',(82,93),(82,100),(82,86),3.4),
   ('B',(83,79),(82,86),(83,72),4.0),
   ('B',(83,51),(83,58),(83,44),28.8),
   ('B',(83,37),(83,44),(92,36),29.9)]
start=nearest((55,78))
recs=[]
for W,name in ((ws,'2D'),(wn,'network')):
    rows=[]
    for drop,jp,cf,ch,tf in D:
        tsec=T0+tf; kk=int(np.argmin(np.abs(T*tscale-tsec)))
        if jp is None:
            nb=list(G[start]); pr=[walk(start,x) for x in nb]
            native=[np.array(p)/up for p in pr]
            up_i=int(np.argmin([n[0] for n in native])); dn_i=1-up_i
            s=[s_of(W[kk],p) for p in pr]; best=dn_i
            chosen=up_i if ch[0]<55 else dn_i
            others=[up_i]
            delta=[s[best]-s[o] for o in others]; correct=(chosen==best)
        else:
            c=contrasts(jcluster(jp),cf,ch,tsec,W)
            delta=[c['s'][c['best']]-c['s'][o] for o in c['cand'] if o!=c['best']]
            correct=(c['chosen']==c['best'])
        rows.append(dict(drop=drop,J=jp,t=tsec,delta=delta,correct=bool(correct)))
    recs.append((name,rows))
for name,rows in recs:
    print('==',name)
    for r in rows: print(r['drop'],r['J'],r['t'],np.round(r['delta'],3),r['correct'])
# MLE sigma: P(correct)=prod Phi(delta/(sqrt2 sigma)); P(error)=1-that
def nll(ls,rows):
    s=np.exp(ls); L=0
    for r in rows:
        p=np.prod(norm.cdf(np.array(r['delta'])/(np.sqrt(2)*s)))
        p=np.clip(p,1e-12,1-1e-12); L-= np.log(p if r['correct'] else 1-p)
    return L
out={}
for name,rows in recs:
    res=minimize_scalar(nll,bounds=(np.log(1e-4),np.log(10)),args=(rows,),method='bounded')
    sh=np.exp(res.x); grid=np.linspace(np.log(1e-3),np.log(3),400); prof=np.array([nll(g,rows) for g in grid])
    ok=grid[prof<=res.fun+1.92]; ci=(float(np.exp(ok.min())),float(np.exp(ok.max())))
    # predicted error-free probability per droplet route at sigma hat
    pr={}
    for dname in 'AB':
        rr=[r for r in rows if r['drop']==dname]
        # ideal route: product over correct decisions only (first visits)
    route=[r for r in rows if r['drop']=='B']
    pfree=float(np.prod([np.prod(norm.cdf(np.array(r['delta'])/(np.sqrt(2)*sh))) for r in route]))
    print(name,'sigma_hat',sh,'95% CI',ci,'P(error-free run)',pfree)
    out[name]=dict(sigma=float(sh),ci=ci,pfree=pfree,rows=rows)
json.dump(out,open('s2_decisions.json','w'),indent=1,default=float)
