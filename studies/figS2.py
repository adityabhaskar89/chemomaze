import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Serif','font.size':8,'mathtext.fontset':'dejavuserif'})
c=np.array([0.005,0.087,0.14,0.31,0.69,1.18]); P=np.array([1.1,14.9,20.0,25.2,32.9,36.3])
fig,ax=plt.subplots(1,2,figsize=(6.73,2.5),constrained_layout=True)
x=np.r_[0,np.logspace(-3.5,np.log10(1.25),400)]
for a,lg in ((ax[0],False),(ax[1],True)):
    a.plot(c,P,'o',color='#0b4f8a',ms=5,label='measured by Lagzi et al. (digitized from their SI, Fig. S3)')
    a.plot(x,8.84*np.log1p(54.2*x),'-',color='#c1121f',lw=1.3,label='Szyszkowski fit, $\\Pi=A\\ln(1+Kc)$')
    b=np.sum(c*P)/np.sum(c*c); a.plot(x,b*x,'--',color='0.4',lw=1,label='linear law through the origin')
    a.set_ylabel('surface-tension drop, $\\Pi$ (mN m$^{-1}$)'); a.set_ylim(0,45)
    if lg: a.set_xscale('log'); a.set_xlim(3e-3,1.5); a.set_xlabel('HDA concentration, $c$ (mM), logarithmic axis')
    else: a.set_xlabel('HDA concentration, $c$ (mM)'); a.legend(fontsize=6,frameon=False,loc='lower right')
ax[0].set_title('(a)',loc='left',fontsize=8); ax[1].set_title('(b)',loc='left',fontsize=8)
fig.savefig('figS2.png',dpi=600)
