import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Serif','font.size':8,'mathtext.fontset':'dejavuserif'})
R=json.load(open('res4.json')); SR=np.logspace(-5,-1,13)
eq=[x for x in R if x['tag']=='mapeq']; kn=[x for x in R if x['tag']=='mapkin']
rs=sorted(set(x['r'] for x in eq)); pk=list(range(5,12)); et=[0.006,0.012,0.024,0.048,0.096]
IE, IK = 8, 3
ME=np.array([[ [x for x in eq if x['r']==r and x['pka']==p][0]['popt'][IE] for r in rs] for p in pk])
MK=np.array([[ [x for x in kn if x['r']==r and x['eta']==e][0]['popt'][IK] for r in rs] for e in et])
np.set_printoptions(precision=2,suppress=True); print('eq σ',SR[IE]); print(ME); print('kin σ',SR[IK]); print(MK)
fig,ax=plt.subplots(1,2,figsize=(6.73,2.75),constrained_layout=True); fig.get_layout_engine().set(wspace=0.08)
for a,M,ys,yl,title in [(ax[0],ME,[str(p) for p in pk],r'surfactant p$K_\mathrm{a}^\mathrm{app}$','equilibrium sensor, $\\sigma_\\mathrm{r}$ = 4.6 × 10$^{-3}$'),
                         (ax[1],MK,[str(e) for e in et],r'HDA fraction consumed per transit, $\eta$','kinetic sensor, $\\sigma_\\mathrm{r}$ = 10$^{-4}$')]:
    im=a.imshow(M,origin='lower',aspect='auto',cmap='viridis',vmin=0,vmax=1)
    a.set_xticks(range(len(rs))); a.set_xticklabels([str(r) for r in rs],fontsize=7)
    a.set_yticks(range(len(ys))); a.set_yticklabels(ys,fontsize=7)
    a.set_xlabel(r'acid-to-base inventory ratio, $r$'); a.set_ylabel(yl)
    G=M>=0.5; ny,nx=M.shape
    for i in range(ny):
        for j in range(nx):
            if not G[i,j]: continue
            if i==0 or not G[i-1,j]: a.plot([j-.5,j+.5],[i-.5,i-.5],'w',lw=1.6)
            if i==ny-1 or not G[i+1,j]: a.plot([j-.5,j+.5],[i+.5,i+.5],'w',lw=1.6)
            if j==0 or not G[i,j-1]: a.plot([j-.5,j-.5],[i-.5,i+.5],'w',lw=1.6)
            if j==nx-1 or not G[i,j+1]: a.plot([j+.5,j+.5],[i-.5,i+.5],'w',lw=1.6)
    a.set_xlim(-.5,nx-.5); a.set_ylim(-.5,ny-.5)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            a.text(j,i,f'{M[i,j]:.2f}',ha='center',va='center',fontsize=5.6,color='w' if M[i,j]<0.55 else 'k')
    a.set_title(title,fontsize=7.5)
cb=fig.colorbar(im,ax=ax,shrink=0.95,pad=0.01); cb.set_label('probability of the shortest route, $P_\\mathrm{opt}$')
for a,l in zip(ax,'ab'): a.text(-0.02,1.1,f'({l})',transform=a.transAxes,fontsize=9,fontweight='bold')
fig.savefig('figs/fig8.png',dpi=600,bbox_inches='tight',pad_inches=0.04)
