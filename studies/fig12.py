"""Fig. 12: operating window in acid inventory and noise, statistical uncertainty of the optimum, and accuracy of eqn (16)."""
import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
plt.rcParams.update({'font.family':'DejaVu Serif','font.size':8,'mathtext.fontset':'dejavuserif'})
W='../data/'
Sm=json.load(open(W+'fig12_summary.json')); DD=json.load(open(W+'designer_data.json'))
fig,ax=plt.subplots(2,2,figsize=(6.73,5.3)); ax=ax.ravel()
lv=[0.25,0.5,0.75]
for k,(w,lab,s0) in enumerate([('eq','equilibrium sensor, p$K_a^{app}$ = 9',4.6e-3),('kin',r'kinetic sensor, $\eta$ = 0.024',1e-4)]):
    d=json.load(open(W+f'res6_{w}.json')); R=np.array(d['r']); S=np.array(d['sig']); P=np.array(d['P'])
    a=ax[k]; m=a.pcolormesh(R,S,P.T,shading='gouraud',cmap='viridis',vmin=0,vmax=0.85)
    cs=a.contour(R,S,P.T,levels=lv,colors='white',linewidths=1.0)
    a.clabel(cs,fmt=lambda v:f'{v:.2f}',fontsize=6.5,inline_spacing=2,manual=False,rightside_up=True)
    a.axhline(s0,color='#ff8c42',ls='--',lw=1.1)
    a.set_xscale('log'); a.set_yscale('log'); a.set_xlim(R[0],R[-1]); a.set_ylim(S[0],S[-1])
    a.set_xticks([0.05,0.1,0.2,0.5,1.0,1.5]); a.set_xticklabels(['0.05','0.1','0.2','0.5','1','1.5'])
    a.set_xlabel('acid-to-base inventory ratio, $r$'); a.set_ylabel(r'relative sensing noise, $\sigma_r$')
    a.set_title(f'({"ab"[k]}) {lab}',fontsize=8,loc='left')
    cb=fig.colorbar(m,ax=a,pad=0.02,fraction=0.05); cb.set_label('probability of shortest route',fontsize=7); cb.ax.tick_params(labelsize=6.5)
# (c) inventory curves with CI
a=ax[2]; cols={'eq':'#1d4e89','kin':'#d1495b'}
for w,lab,y,s0 in [('eq','equilibrium (p$K_a^{app}$ = 9)','9',4.6e-3),('kin',r'kinetic ($\eta$ = 0.024)','0.024',1e-4)]:
    s=Sm[w]; R=np.array(s['r'])
    a.fill_between(R,s['lo'],s['hi'],color=cols[w],alpha=0.18,lw=0)
    a.plot(R,s['P'],'-',color=cols[w],lw=1.6,label=f'{lab}, new 120 mazes')
    r5=[c for c in json.load(open(W+f'res5_{w}.json')) if abs(c['y']-float(y))<1e-9]
    a.errorbar([c['r'] for c in r5],[c['P'] for c in r5],yerr=[[c['P']-c['ci'][0] for c in r5],[c['ci'][1]-c['P'] for c in r5]],fmt='o',ms=3,color=cols[w],capsize=1.5,lw=0.8,label='replication, 120 mazes (ESI)')
    S40=np.array(DD['sig']); j=int(np.argmin(abs(np.log(S40/s0))))
    a.plot(DD['r'],[row[j] for row in DD[w][y]],'^',ms=3.5,mfc='none',color=cols[w],mew=0.8,label='design map, 40 mazes')
    lo,hi=s['ropt'][1],s['ropt'][3]; yb=0.105 if w=='eq' else 0.035
    a.fill_between([lo,hi],[yb,yb],[yb+0.045,yb+0.045],color=cols[w],alpha=0.85,lw=0)
a.text(0.43,0.1,'95% interval of\nthe optimal $r$',fontsize=6.3,va='center')
a.set_xscale('log'); a.set_xlim(0.045,1.6); a.set_ylim(0,1.12)
a.set_xticks([0.05,0.1,0.2,0.5,1.0,1.5]); a.set_xticklabels(['0.05','0.1','0.2','0.5','1','1.5'])
a.set_yticks([0,0.2,0.4,0.6,0.8,1.0])
a.set_xlabel('acid-to-base inventory ratio, $r$'); a.set_ylabel('probability of shortest route')
from matplotlib.lines import Line2D; from matplotlib.patches import Patch
hd=[Patch(color=cols['eq'],label='equilibrium, p$K_a^{app}$ = 9'),Patch(color=cols['kin'],label=r'kinetic, $\eta$ = 0.024'),
    Line2D([],[],color='0.3',lw=1.6,label='new 120 mazes (band: 95%)'),Line2D([],[],color='0.3',marker='o',ls='',ms=3,label='replication, 120 mazes'),
    Line2D([],[],color='0.3',marker='^',mfc='none',ls='',ms=3.5,label='design map, 40 mazes')]
a.legend(handles=hd,fontsize=5.8,frameon=False,loc='upper right',handlelength=1.4,labelspacing=0.3)
a.set_title('(c) operating window, 95% maze-level intervals',fontsize=8,loc='left')
# (d) parity
a=ax[3]; p=Sm['parity']; t=np.array(p['theory']); P=np.array(p['P']); lo=np.array(p['lo']); hi=np.array(p['hi']); kd=np.array(p['kind'])
for w,lab in [('eq','equilibrium cells'),('kin','kinetic cells')]:
    mk=kd==w; a.errorbar(t[mk],P[mk],yerr=[P[mk]-lo[mk],hi[mk]-P[mk]],fmt='o' if w=='eq' else 's',ms=2.8,color=cols[w],capsize=0,lw=0.6,alpha=0.85,label=lab)
a.plot([0,1],[0,1],'k--',lw=0.8,label='perfect agreement')
dev=t-P; a.text(0.98,0.05,f'{len(t)} cells, mean |error| {abs(dev).mean():.3f}\nlargest |error| {abs(dev).max():.3f}\nall within the 95% intervals',transform=a.transAxes,ha='right',va='bottom',fontsize=6.5)
a.set_xlim(0,0.85); a.set_ylim(0,0.85); a.set_aspect('equal')
a.set_xlabel('predicted by eqn (16)'); a.set_ylabel('simulated probability of shortest route')
a.set_title('(d) accuracy of the success law',fontsize=8,loc='left'); a.legend(fontsize=6.3,frameon=False,loc='upper left')
fig.tight_layout(h_pad=1.2,w_pad=1.0); fig.savefig('fig12.png',dpi=600)
