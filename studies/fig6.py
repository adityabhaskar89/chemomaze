import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
plt.rcParams.update({'font.family':'DejaVu Serif','font.size':8,'mathtext.fontset':'dejavuserif'})
R=json.load(open('res2.json')); S=np.logspace(-5,-1,13)
def get(n,r,k,tf=1.0): return [x for x in R if x['n']==n and x['r']==r and x['kind']==k and x['t0_frac']==tf][0]
fig,ax=plt.subplots(1,3,figsize=(6.73,2.9),constrained_layout=True)
sty=[((None,'kin'),'kinetic, unlimited acid','0.55','--','x'),((None,'sat9'),'p$K_\\mathrm{a}$ 9, unlimited acid','0.3',':','+'),
     ((0.8,'kin'),'kinetic, $r$ = 0.8','#9ecae1','-','o'),((0.5,'kin'),'kinetic, $r$ = 0.5','#4292c6','-','o'),((0.25,'kin'),'kinetic, $r$ = 0.25','#08306b','-','o'),
     ((0.25,'sat9'),'p$K_\\mathrm{a}$ 9, $r$ = 0.25','#d94801','-','s'),((0.25,'log'),'unsaturated, $r$ = 0.25','#238b45','-','^')]
for (r,k),lab,c,ls,mk in sty:
    x=get(10,r,k); ax[0].semilogx(S,x['popt'],ls=ls,marker=mk,color=c,ms=3,lw=1.1,label=lab)
ax[0].set_xlabel(r'relative concentration noise, $\sigma_\mathrm{r}$'); ax[0].set_ylabel('probability of shortest route, $P_\\mathrm{opt}$')
ax[0].set_ylim(-0.02,1.0); fig.legend(*ax[0].get_legend_handles_labels(),loc='outside upper center',ncol=4,fontsize=6.3,frameon=False,handlelength=2.4)
tfs=[0.5,1.0,2,4,8]; xs=[get(10,0.25,'kin',t) for t in tfs]
ax[1].loglog(tfs,[x['sig_half'] for x in xs],'s-',color='#08306b',ms=4,lw=1.1)
offs={0.5:(-6,-14),1.0:(4,5),2:(5,3),4:(5,3),8:(-30,-13)}
for t,x in zip(tfs,xs): ax[1].annotate(f"$P_{{\\mathrm{{opt}}}}$ = {x['popt'][0]:.2f}",(t,x['sig_half']),textcoords='offset points',xytext=offs[t],fontsize=6)
ax[1].set_ylabel(r'noise that halves success, $\sigma_{\mathrm{r},1/2}$'); ax[1].set_xlabel(r'release time, $t_0/n^2$ (cell-times)')
ax[1].set_xlim(0.4,16); ax[1].set_ylim(2e-5,6e-4)
ax[1].xaxis.set_major_locator(FixedLocator(tfs)); ax[1].xaxis.set_major_formatter(FixedFormatter(['0.5','1','2','4','8'])); ax[1].xaxis.set_minor_locator(NullLocator())
sz=sorted([get(n,0.25,'kin') for n in (6,10,14,18)],key=lambda x:x['d'])
d=np.array([x['d'] for x in sz]); s=np.array([x['sig_half'] for x in sz]); p=np.polyfit(np.log(d),np.log(s),1)
ax[2].loglog(d,s,'o-',color='#08306b',ms=4,lw=1.1,label='kinetic, $r$ = 0.25 (simulation)')
dd=np.linspace(12,65,50); ax[2].loglog(dd,np.exp(np.polyval(p,np.log(dd))),':',color='0.3',lw=1,label='power-law fit, slope −'+f'{-p[0]:.2f}')
ax[2].loglog(dd,s[0]*(dd/d[0])**-1,'--',color='0.6',lw=0.9,label='reference slope −1')
ax[2].set_xlabel(r'shortest-route length, $d$ (cells)'); ax[2].set_ylabel(r'noise that halves success, $\sigma_{\mathrm{r},1/2}$')
t=[15,20,30,40,60]; ax[2].xaxis.set_major_locator(FixedLocator(t)); ax[2].xaxis.set_major_formatter(FixedFormatter([str(v) for v in t])); ax[2].xaxis.set_minor_locator(NullLocator())
ax[2].set_ylim(5e-5,4e-3); ax[2].legend(fontsize=6,frameon=False,loc='upper right')
for a,l in zip(ax,'abc'): a.text(0,1.04,f'({l})',transform=a.transAxes,fontsize=9,fontweight='bold')
fig.savefig('figs/fig6.png',dpi=600,bbox_inches='tight',pad_inches=0.04); print('slope',p[0])
