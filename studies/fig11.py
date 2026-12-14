import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Serif','font.size':8,'mathtext.fontset':'dejavuserif'})
D=json.load(open('dmap2d.json')); Gm=json.load(open('gmap8.json'))
R=[0.05,0.1,0.25,0.5,1.0]; xs=R+[2.2]
fig,ax=plt.subplots(1,2,figsize=(6.73,3.0),constrained_layout=True,gridspec_kw={'width_ratios':[1.05,1]})
a=ax[0]
sty={'sat9':('#c1121f','equilibrium sensor, p$K_\\mathrm{a}^\\mathrm{app}$ = 9'),'log':('#0b4f8a','unsaturated sensor')}
for k,(c,lab) in sty.items():
    yd=[D['res'][f'{k}|{r}'][0] for r in R]+[D['res'][f'{k}|None'][0]]
    yg=[Gm[f'{k}|{r}'][0] for r in R]+[Gm[f'{k}|None'][0]]
    a.plot(xs,yg,'s--',color=c,mfc='none',ms=4,lw=1,label=lab+', network walker')
    a.plot(xs,yd,'o-',color=c,ms=4,lw=1.3,label=lab+', explicit droplet in 2D field')
a.set_xscale('log'); a.set_xticks(xs); a.set_xticklabels(['0.05','0.1','0.25','0.5','1','unlimited']); a.minorticks_off()
a.set_xlabel('acid-to-base inventory ratio, $r$'); a.set_ylabel('probability of shortest route, $P_\\mathrm{opt}$'); a.set_ylim(0,1)
from matplotlib.lines import Line2D
h=[Line2D([],[],color='#c1121f',lw=2,label='equilibrium sensor, p$K_\\mathrm{a}^\\mathrm{app}$ = 9'),Line2D([],[],color='#0b4f8a',lw=2,label='unsaturated sensor'),
   Line2D([],[],color='0.3',marker='s',mfc='none',ls='--',label='network walker'),Line2D([],[],color='0.3',marker='o',ls='-',label='explicit droplet, 2D field')]
a.legend(handles=h,fontsize=6,frameon=False,loc='lower center',bbox_to_anchor=(0.5,1.02),ncol=2); a.set_title('(a)',loc='left',fontsize=8,pad=26)
a=ax[1]
E=json.load(open('sobol_eq.json')); K=json.load(open('sobol_kin.json'))
names=['acid inventory, $r$','p$K_\\mathrm{a}^\\mathrm{app}$ or $\\eta$','sensing noise, $\\sigma_\\mathrm{r}$','release time, $t_0/n^2$','maze size, $n$']
y=np.arange(5)
for off,d,c,lab in ((-0.18,E,'#c1121f','equilibrium sensor'),(0.18,K,'#0b4f8a','kinetic sensor')):
    st=np.array(d['ST']); ci=np.array(d['ST_ci']); s1=np.array(d['S1'])
    a.barh(y+off,st,height=0.34,color=c,alpha=0.35,xerr=[st-ci[:,0],ci[:,1]-st],error_kw=dict(lw=0.7,capsize=1.5),label=lab+', total index')
    a.barh(y+off,s1,height=0.34,color=c,label=lab+', first-order index')
a.set_yticks(y); a.set_yticklabels(names); a.invert_yaxis(); a.set_xlim(0,0.85)
a.set_xlabel('share of the variance of $P_\\mathrm{opt}$ (Sobol index)'); a.legend(fontsize=5.8,frameon=False,loc='lower center',bbox_to_anchor=(0.45,1.02),ncol=2); a.set_title('(b)',loc='left',fontsize=8,pad=26)
fig.savefig('fig11.png',dpi=300)
