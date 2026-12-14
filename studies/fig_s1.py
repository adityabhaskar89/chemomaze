import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Serif','font.size':8,'mathtext.fontset':'dejavuserif'})
R=json.load(open('res4.json')); SR=np.logspace(-5,-1,13)
rs=[0.05,0.1,0.18,0.25,0.35,0.5,0.7,1.0,1.5]; cols=plt.cm.viridis(np.linspace(0,0.9,len(rs)))
fig,ax=plt.subplots(1,2,figsize=(6.73,2.6),constrained_layout=True)
for a,sel,tt in [(ax[0],lambda x,r: x['tag']=='mapeq' and x['pka']==9 and x['r']==r,'equilibrium sensor, p$K_\\mathrm{a}^\\mathrm{app}$ = 9'),
                 (ax[1],lambda x,r: x['tag']=='mapkin' and x['eta']==0.024 and x['r']==r,'kinetic sensor, $\\eta$ = 0.024')]:
    for r,c in zip(rs,cols):
        x=[y for y in R if sel(y,r)][0]; a.semilogx(SR,x['popt'],'o-',color=c,ms=2.5,lw=1,label=f'$r$ = {r}')
    a.set_xlabel(r'relative concentration noise, $\sigma_\mathrm{r}$'); a.set_ylabel(r'probability of shortest route, $P_\mathrm{opt}$'); a.set_ylim(0,1); a.set_title(tt,fontsize=7.5)
ax[1].legend(fontsize=6,frameon=False,loc='upper right',ncol=1,title='inventory ratio',title_fontsize=6)
for a,l in zip(ax,'ab'): a.text(0,1.1,f'({l})',transform=a.transAxes,fontsize=9,fontweight='bold')
fig.savefig('figs/figS1.png',dpi=600,bbox_inches='tight',pad_inches=0.04)
