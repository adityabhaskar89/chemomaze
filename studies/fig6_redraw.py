"""Fig. 6 redrawn at 600 dpi from marker positions digitized from the original figure."""
import json, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Serif','font.size':8,'mathtext.fontset':'dejavuserif'})
J=json.load(open('../data/fig6_digitized.json')); d=J['delay']
fig,a=plt.subplots(figsize=(4.17,2.9))
a.plot(d,J['unsaturated'],'-o',color='k',ms=4,lw=1.4,label='unsaturated (log-linear)')
a.plot(d,J['sat_pKa9'],'-s',color='#1f77b4',ms=3.8,lw=1.4,label=r'saturating, p$K_a^{app}$ = 9')
a.plot(d,J['sat_pKa5'],'-^',color='#d62728',ms=4,lw=1.4,label=r'saturating, p$K_a^{app}$ = 5')
a.set_xlim(-0.25,0.55); a.set_ylim(0,1)
a.set_xlabel(r'Release delay, $(t_0-t_{arr})/t_{arr}$'); a.set_ylabel('Probability of shortest route')
a.legend(fontsize=7,frameon=False,loc='center right',bbox_to_anchor=(1.0,0.38))
fig.tight_layout(); fig.savefig('fig6.png',dpi=600)
