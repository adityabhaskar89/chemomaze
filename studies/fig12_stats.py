"""Statistics for Fig. 12: maze-level bootstrap of the operating window and of the optimal inventory ratio,
and the parity of eqn (16) against the 120-maze replication (Tables S8 and S9)."""
import json, numpy as np
rng=np.random.default_rng(1); D='../data/'
res={}
for w,s0 in [('eq',4.6e-3),('kin',1e-4)]:
    d=json.load(open(D+f'res6_{w}.json')); S=np.array(d['sig']); R=np.array(d['r']); j=int(np.argmin(abs(np.log(S/s0))))
    M=120; K=np.zeros((len(R),M)); N=np.zeros((len(R),M))
    for ri,pm in enumerate(d['permaze']):
        for m,si,k,n in pm:
            if si==j: K[ri,m]+=k; N[ri,m]+=n
    P=K.sum(1)/N.sum(1); idx=rng.integers(0,M,(2000,M)); Pb=K[:,idx].sum(2)/N[:,idx].sum(2)
    lo,hi=np.percentile(Pb,[2.5,97.5],axis=1)
    def ropt(p):
        i=int(np.argmax(p)); i=min(max(i,1),len(R)-2); x=np.log(R[i-1:i+2]); c=np.polyfit(x,p[i-1:i+2],2)
        return float(np.exp(-c[1]/(2*c[0]))) if c[0]<0 else float(R[i])
    q=np.percentile([ropt(Pb[:,b]) for b in range(2000)],[2.5,50,97.5]); pm=np.percentile(Pb.max(0),[2.5,97.5])
    res[w]=dict(sig=float(S[j]),r=R.tolist(),P=P.tolist(),lo=lo.tolist(),hi=hi.tolist(),ropt=[ropt(P)]+q.tolist(),pmax=[float(P.max())]+pm.tolist())
    print(w,'optimal r %.3f (95%% interval %.3f-%.3f), peak %.2f'%(ropt(P),q[0],q[2],P.max()))
allp=[(c['theory'],c['P'],c['ci'][0],c['ci'][1],w) for w in ['eq','kin'] for c in json.load(open(D+f'res5_{w}.json'))]
t=np.array([a[0] for a in allp]); p=np.array([a[1] for a in allp])
print('parity: mean |error| %.3f, largest %.3f, mean signed %.3f'%(abs(t-p).mean(),abs(t-p).max(),(t-p).mean()))
res['parity']=dict(theory=t.tolist(),P=p.tolist(),lo=[a[2] for a in allp],hi=[a[3] for a in allp],kind=[a[4] for a in allp])
json.dump(res,open(D+'fig12_summary.json','w'))
