import sys, json; from s2_common import *
from s2_decision_tools import *
from scipy.stats import norm
X=[];Y=[];agree=0;tot=0
for Jc in J:
    br=branches(Jc); pr=[walk(v,x) for v,x in br]
    for tsec in np.arange(35,90,5):
        kk=int(np.argmin(np.abs(T*tscale-tsec)))
        s2=np.array([s_of(ws[kk],p) for p in pr]); sn=np.array([s_of(wn[kk],p) for p in pr])
        if np.any(s2>-1) : continue
        for a in range(len(pr)):
            for b in range(a+1,len(pr)):
                X.append(s2[a]-s2[b]); Y.append(sn[a]-sn[b])
        tot+=1; agree+= int(np.argmax(s2)==np.argmax(sn))
X=np.array(X);Y=np.array(Y); keep=np.abs(X)>1e-3
print('pairs',len(X),'sign agreement',np.mean(np.sign(X[keep])==np.sign(Y[keep])),'best-branch agreement',agree/tot)
slope=np.sum(X*Y)/np.sum(X*X); r=np.corrcoef(X,Y)[0,1]; print('slope net/2D',slope,'r',r)
# post-transient bound on sigma: all decisions after t0+5 s correct
rows=json.load(open('s2_decisions.json'))['2D']['rows']
post=[r for r in rows if r['t']>=T0+5 if True] if False else [r for r in rows if r['t']>=35+5 or (r['drop']=='B' and r['t']>=35+2)]
post=[r for r in rows if not (r['drop']=='A' and r['t']<40)]
print('post decisions',len(post), all(r['correct'] for r in post), 'min delta',min(min(r['delta']) for r in post))
def pall(s): return np.prod([np.prod(norm.cdf(np.array(r['delta'])/(np.sqrt(2)*s))) for r in post])
from scipy.optimize import brentq
smax=brentq(lambda s: pall(s)-0.05,1e-4,10); print('sigma_r upper 95%',smax)
json.dump(dict(pairs=len(X),sign=float(np.mean(np.sign(X[keep])==np.sign(Y[keep]))),best=agree/tot,slope=float(slope),r=float(r),smax=smax,npost=len(post),X=X.tolist(),Y=Y.tolist()),open('s2_agree.json','w'))
