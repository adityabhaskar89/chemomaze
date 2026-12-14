"""Grid and time-step convergence of the 2D field: t_arr at the release point and route-junction contrasts."""
import sys, json; from chemomaze.network import *
def run(up, dtf):
    m,h=load_mask(up); g=gel_mask(m,up)
    F=Field2D(m,g,None,dt=dtf*up*up)
    st=(55*up+up//2,78*up+up//2)
    P=np.argwhere(m); st=tuple(P[np.argmin(((P-np.array(st))**2).sum(1))])
    thr=-UB/(US-UB); tarr=None
    probes={'J68_107':[(68,104),(71,107),(65,107)],'J83_79':[(82,76),(86,79)],'J83_37':[(86,36),(80,36)]}
    def val(p): q=np.array(p)*up+up//2; i=np.argmin(((P-q)**2).sum(1)); return F.idx[tuple(P[i])]
    out={}
    while True:
        F.step(); w=F.w[F.idx[st]]
        if tarr is None and w>=thr: tarr=F.t/(up*up)
        if tarr is not None and F.t/(up*up)>=1.25*tarr:
            u=F.u(); s=-pH_of(u)*np.log(10)
            for k,pp in probes.items(): v=[s[val(p)] for p in pp]; out[k]=float(v[1]-max([v[0]]+v[2:]) if k=='J68_107' else v[0]-v[1])
            break
    tarr_s=tarr*(h/ (10/38))**2   # in native-pixel^2 units for comparability
    return dict(up=up,dt=dtf,tarr_native=tarr_s,**out)
res=[run(2,20.0),run(3,20.0),run(3,10.0),run(4,20.0)]
for r in res: print(r)
json.dump(res,open('converge.json','w'),indent=1)
