import sys, json; import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from chemomaze.continuum import *
plt.rcParams.update({'font.family':'DejaVu Serif','font.size':8,'mathtext.fontset':'dejavuserif'})
cal=json.load(open('s2_cal.json')); up=3
m,h=load_mask(up); g=gel_mask(m,up)
F=Field2D(m,g,None,dt=20.0); tscale=(35.0/1.1)/cal['tarr']
while F.t*tscale<35.0: F.step()
pH=F.grid(pH_of(F.u()))
fig=plt.figure(figsize=(6.73,5.3),constrained_layout=True); gs=fig.add_gridspec(2,2)
a=fig.add_subplot(gs[0,0])
im=a.imshow(pH,cmap='viridis_r',vmin=1.4,vmax=3.2,extent=[0,m.shape[1]*h,m.shape[0]*h,0])
cb=fig.colorbar(im,ax=a,shrink=0.85,pad=0.01); cb.set_label('predicted pH at release (35 s)')
A=[(41.0,78.0),(42.4,78.1),(62.0,78.4),(68.1,83.8),(67.4,101.8),(68.0,106.6),(63.3,107.5),(60.7,107.2),(67.2,106.1),(68.5,85.5),(66.8,79.9),(68.0,95.6),(78.2,107.2),(82.9,94.1),(82.3,86.7),(82.7,64.9),(82.9,45.1),(100.6,50.8),(110.6,31.2)]
B=[(55.4,78.2),(67.9,79.7),(68.3,85.1),(68.2,98.0),(72.8,107.5),(82.0,98.3),(83.4,91.8),(82.6,79.0),(82.6,59.3),(83.0,77.3),(82.8,64.2),(82.5,50.9),(81.9,50.2),(81.7,49.9),(81.3,50.4),(83.1,41.9),(89.8,36.5),(96.8,43.7),(110.9,49.1),(110.6,31.2)]
sc=10/38
for P,c,lab in ((A,'#e6550d','droplet 1 (tracked)'),(B,'#00e5ff','droplet 2 (tracked)')):
    P=np.array(P)*sc; a.plot(P[:,1],P[:,0],'o-',color=c,ms=2.2,lw=0.9,label=lab)
gy,gx=np.argwhere(g).mean(0)*h; a.plot(gx,gy,'s',color='red',ms=5,label='acid gel')
a.set_xlabel('position across the maze (mm)'); a.set_ylabel('position along the maze (mm)')
a.legend(fontsize=5.8,loc='lower center',bbox_to_anchor=(0.5,1.0),ncol=3,frameon=False,handlelength=1.2,columnspacing=0.8)
a.text(-0.2,1.08,'(a)',transform=a.transAxes,fontsize=8)
# (b) network vs 2D contrasts
ag=json.load(open('s2_agree.json')); X=np.array(ag['X']); Y=np.array(ag['Y'])
a=fig.add_subplot(gs[0,1]); a.plot(X,Y,'.',ms=2.5,color='#08519c',alpha=0.6,label='junction branch pairs, 35-85 s')
lim=max(np.abs(X).max(),np.abs(Y).max())*1.05; xx=np.array([-lim,lim])
a.plot(xx,xx,'k:',lw=0.8,label='equal contrast'); a.plot(xx,ag['slope']*xx,'-',color='#e6550d',lw=0.9,label=f"fit: network = {ag['slope']:.2f} × continuum")
a.set_xlim(-lim,lim); a.set_ylim(-lim,lim)
a.set_xlabel('junction contrast, 2D continuum (ln units)'); a.set_ylabel('junction contrast, network model (ln units)')
a.legend(fontsize=6,frameon=False,loc='upper left'); a.set_title('(b)',loc='left',fontsize=8)
# (c) observed decisions
dd=json.load(open('s2_decisions.json'))['2D']['rows']
a=fig.add_subplot(gs[1,0])
for r in dd:
    t=r['t']-35; d=min(r['delta']); mk='o' if r['drop']=='A' else 's'
    a.plot(t,d,mk,color=('#31a354' if r['correct'] else '#de2d26'),mfc=('none' if r['drop']=='B' else None),ms=5)
a.plot([],[],'o',color='#31a354',label='correct choice'); a.plot([],[],'o',color='#de2d26',label='wrong branch entered')
a.plot([],[],'o',color='0.4',label='droplet 1'); a.plot([],[],'s',color='0.4',mfc='none',label='droplet 2')
a.axvspan(0,4.6,color='0.9',zorder=0); a.text(0.02,0.04,'deposition\ntransient',transform=a.transAxes,fontsize=6,color='0.35')
a.set_yscale('log'); a.set_xlabel('time after droplet release (s)'); a.set_ylabel('predicted junction contrast, $\\Delta$ (ln units)')
a.legend(fontsize=6,frameon=False,loc='upper right'); a.set_title('(c)',loc='left',fontsize=8)
# (d) explicit droplet
dt_=json.load(open('drop_theory.json'))
a=fig.add_subplot(gs[1,1]); s=np.array(dt_['sigma'])
a.semilogx(s,dt_['P'],'o-',color='#08306b',ms=4,lw=1.2,label='explicit Marangoni droplet, 2D field')
ss=np.logspace(-3,0,100)
from scipy.stats import norm
tm=np.array(dt_['terms']); a.semilogx(ss,[np.prod(norm.cdf(tm/(np.sqrt(2)*dt_['c']*x))) for x in ss],'--',color='#6baed6',lw=1.1,label=f"eqn (16), comparator noise\n= {dt_['c']:.2f} × rim-sample noise")
a.set_xlabel('relative noise per rim sample, $\\sigma_\\mathrm{r}$'); a.set_ylabel('probability of shortest route, $P_\\mathrm{opt}$'); a.set_ylim(-0.02,1.02)
a.legend(fontsize=6,frameon=False,loc='lower left',bbox_to_anchor=(0,0.1)); a.set_title('(d)',loc='left',fontsize=8)
fig.savefig('fig9.png',dpi=300)
