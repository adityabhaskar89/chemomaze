"""Fig. 4 redrawn from the data of the original figure (digitized marker positions; eqn (16) curves digitized)."""
import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.ndimage import median_filter
plt.rcParams.update({'font.family':'DejaVu Serif','font.size':8,'mathtext.fontset':'dejavuserif'})
A,Bp,C=np.load('../data/fig4_digitized_curves.npy'); sig=np.array(json.load(open('../data/res_n10.json'))['sigmas'])
th=json.load(open('../data/fig4_digitized_eqn16.json'))
ns=[6,10,14,18,24,30]; mk=['o','s','^','D','v','P']
cm=plt.get_cmap('viridis'); cols=[cm(i/5*0.9) for i in range(6)]
fig,ax=plt.subplots(1,3,figsize=(6.73,2.55),constrained_layout=True)
for i,n in enumerate(ns):
    ax[0].semilogx(sig,np.clip(A[i],0,1),marker=mk[i],ms=3,lw=1.1,color=cols[i],label=f'$n$ = {n}')
    p=np.array(th[str(i)])
    if len(p)>8:
        x=10**((p[:,0]-207)/175)*1e-3; y=(584-median_filter(p[:,1],9))/530
        ax[0].semilogx(x,y,'--',lw=0.7,color=cols[i])
    ax[1].loglog(sig,np.maximum(Bp[i],1.0),marker=mk[i],ms=3,lw=1.1,color=cols[i])
    ax[2].semilogx(sig,C[i],marker=mk[i],ms=3,lw=1.1,color=cols[i])
ax[0].plot([],[],'k-',lw=1.1,label='simulation'); ax[0].plot([],[],'k--',lw=0.7,label='eqn (16)')
ax[0].set_ylabel('probability of shortest route, $P_\\mathrm{opt}$'); ax[0].set_ylim(-0.02,1.02)
ax[1].set_ylabel('mean path length / shortest length')
ax[2].set_ylabel('information per decision (bits)'); ax[2].axhline(0,color='0.5',lw=0.6); ax[2].set_ylim(-0.02,0.95)
for a,l in zip(ax,'abc'):
    a.set_xlabel('sensing noise, $\\sigma$ (pH units)'); a.text(0,1.03,f'({l})',transform=a.transAxes,fontsize=9,fontweight='bold')
h,lab=ax[0].get_legend_handles_labels()
fig.legend(h,lab,loc='outside upper center',ncol=8,fontsize=6.5,frameon=False,handlelength=1.6,columnspacing=1.0)
fig.savefig('fig4.png',dpi=600)
