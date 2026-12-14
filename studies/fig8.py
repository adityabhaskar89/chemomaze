import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
plt.rcParams.update({'font.family':'DejaVu Serif','font.size':8,'mathtext.fontset':'dejavuserif'})
R=json.load(open('res3.json'))
def g(**kw): return [x for x in R if all(x.get(k)==v for k,v in kw.items())]
inv=[x for x in g(tag='inv') if x['r'] is not None]; unl=g(tag='inv',r=None)[0]
rs=[x['r'] for x in inv]
fig,ax=plt.subplots(2,2,figsize=(6.73,5.0),constrained_layout=True)
a=ax[0,0]
a.semilogx(rs,[x['popt'][0] for x in inv],'o-',color='#08306b',ms=4,lw=1.2,label='simulation, kinetic transducer')
a.semilogx(rs,[x['theory'][0] for x in inv],'s--',mfc='none',color='#6baed6',ms=4,lw=1,label='independent-pair law, eqn (16)')
a.axhline(unl['popt'][0],color='0.5',ls=':',lw=1,label='unlimited acid source')
a.set_xlabel(r'acid-to-base inventory ratio, $r$'); a.set_ylabel(r'shortest-route probability at lowest noise')
a.set_ylim(0,1); a.legend(fontsize=6,frameon=False,loc='lower left',bbox_to_anchor=(0.0,-0.015),labelspacing=0.25,borderaxespad=0.2)
t=[0.05,0.1,0.25,0.5,1,1.5]; a.xaxis.set_major_locator(FixedLocator(t)); a.xaxis.set_major_formatter(FixedFormatter([str(v) for v in t])); a.xaxis.set_minor_locator(NullLocator())
a=ax[0,1]
a.loglog(rs,[x['sig_half'] for x in inv],'o-',color='#08306b',ms=4,lw=1.2,label=r'$\eta$ = 0.024 (baseline)')
for e,mk,c in [(0.012,'v','#9ecae1'),(0.048,'^','#2171b5')]:
    x=g(tag='eta',eta=e)[0]; a.loglog([0.25],[x['sig_half']],mk,color=c,ms=6,label=rf'$\eta$ = {e} ($r$ = 0.25)')
a.set_xlabel(r'acid-to-base inventory ratio, $r$'); a.set_ylabel(r'noise that halves success, $\sigma_{\mathrm{r},1/2}$')
a.xaxis.set_major_locator(FixedLocator(t)); a.xaxis.set_major_formatter(FixedFormatter([str(v) for v in t])); a.xaxis.set_minor_locator(NullLocator())
a.legend(fontsize=6.3,frameon=False,loc='upper left')
a=ax[1,0]; LN=np.log(10)
names={'iid':'independent Gaussian','t3':'Student $t$, 3 d.o.f.','frozen':'frozen per cell','smooth':'frozen, correlated','hetero':'junction-dependent'}
cols={'iid':'k','t3':'#d94801','frozen':'#238b45','smooth':'#6a51a3','hetero':'#2171b5'}
for nz in ['iid','t3','frozen','smooth','hetero']:
    x=g(tag='noise',noise=nz)[0]; s=np.array(x['sigmas'])/LN
    a.semilogx(s,x['popt'],'o-',color=cols[nz],ms=2.8,lw=1.1,label=names[nz])
x=g(tag='noise',noise='iid')[0]; a.semilogx(np.array(x['sigmas'])/LN,x['theory'],'--',color='0.4',lw=1,label='eqn (16)')
a.set_xlabel(r'sensing noise, $\sigma$ (pH units)'); a.set_ylabel(r'probability of shortest route, $P_\mathrm{opt}$'); a.set_ylim(0,1)
a.legend(fontsize=5.8,frameon=False,loc='lower left')
a=ax[1,1]
base_inf=g(tag='noise',noise='iid')[0]['sig_half']; base_kin=[x for x in inv if x['r']==0.25][0]['sig_half']
items=[('p$K_\\mathrm{a}^\\mathrm{app}$ = 5 (equilibrium)',g(tag='pka',kind='sat5')[0]['sig_half']/g(tag='pka',kind='log')[0]['sig_half']),
 ('p$K_\\mathrm{a}^\\mathrm{app}$ = 7 (equilibrium)',g(tag='pka',kind='sat7')[0]['sig_half']/g(tag='pka',kind='log')[0]['sig_half']),
 ('p$K_\\mathrm{a}^\\mathrm{app}$ = 9 (equilibrium)',g(tag='pka',kind='sat9')[0]['sig_half']/g(tag='pka',kind='log')[0]['sig_half']),
 ('p$K_\\mathrm{a}^\\mathrm{app}$ = 11 (equilibrium)',g(tag='pka',kind='sat11')[0]['sig_half']/g(tag='pka',kind='log')[0]['sig_half']),
 ('transport number $\\Gamma$ = 0.3 (kinetic)',g(tag='gamma',gamma=0.3)[0]['sig_half']/base_kin),
 ('transport number $\\Gamma$ = 3 (kinetic)',g(tag='gamma',gamma=3.0)[0]['sig_half']/base_kin),
 ('$D_{\\mathrm{H}^+}/D_{\\mathrm{OH}^-}$ = 1.75 (kinetic, $r$ = 0.25)',g(tag='diff',r=0.25)[0]['sig_half']/base_kin),
 ('$D_{\\mathrm{H}^+}/D_{\\mathrm{OH}^-}$ = 1.75 (unlimited acid)',g(tag='diff',r=None,dratio=1.75)[0]['sig_half']/base_inf),
 ('heavy-tailed noise',g(tag='noise',noise='t3')[0]['sig_half']/base_inf),
 ('frozen per-cell noise',g(tag='noise',noise='frozen')[0]['sig_half']/base_inf),
 ('spatially correlated noise',g(tag='noise',noise='smooth')[0]['sig_half']/base_inf),
 ('junction-dependent noise',g(tag='noise',noise='hetero')[0]['sig_half']/base_inf)]
y=np.arange(len(items))[::-1]
a.barh(y,[v for _,v in items],color=['#fdae6b']*4+['#9ecae1']*3+['#c6dbef']+['#bcbddc']*4,edgecolor='0.3',lw=0.5)
a.axvline(1,color='k',lw=0.8)
a.set_yticks(y); a.set_yticklabels([k for k,_ in items],fontsize=6.2)
a.set_xlabel('noise tolerance relative to baseline'); a.set_xlim(0,1.9)
for k,(l,v) in zip(y,items): a.text(0.04,k,f'{v:.2f}',va='center',fontsize=6)
for a,l in zip(ax.flat,'abcd'): a.text(0,1.03,f'({l})',transform=a.transAxes,fontsize=9,fontweight='bold')
fig.savefig('fig8.png',dpi=600,bbox_inches='tight',pad_inches=0.04)
for l,v in items: print(round(v,2),l)
