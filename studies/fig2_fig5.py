import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.special import erfc
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
plt.rcParams.update({'font.family':'DejaVu Serif','font.size':8,'mathtext.fontset':'dejavuserif','axes.linewidth':0.8})
us,ub,Kw=0.063,-0.010,1e-14
def pH(u):
    h=np.where(u>=0,0.5*(u+np.sqrt(u*u+4*Kw)),2*Kw/(-u+np.sqrt(u*u+4*Kw))); return -np.log10(h)
s=np.linspace(0,1,4001); taus=[0.002,0.01,0.03,0.1,0.3]
cols=plt.cm.plasma(np.linspace(0.05,0.85,len(taus)))
fig,ax=plt.subplots(1,3,figsize=(6.73,2.35))
for tau,c in zip(taus,cols):
    u=ub+(us-ub)*erfc(s/(2*np.sqrt(tau))); p=pH(u)
    ax[0].plot(s,p,color=c,lw=1.3,label=f'{tau:g}')
    g=np.abs(np.gradient(p,s)); ax[1].semilogy(s,g,color=c,lw=1.3)
    ax[2].plot(s,-np.log10(1+10**(p-9)),color=c,lw=1.3)
ax[0].set_ylabel('pH'); ax[1].set_ylabel(r'pH gradient, $|\partial\,\mathrm{pH}/\partial s|\,L$')
ax[2].set_ylabel(r'protonated fraction, $\varphi=\log_{10}f_\mathrm{p}$')
ax[1].set_ylim(1e-3,1e3)
for a,l in zip(ax,'abc'):
    a.set_xlabel(r'distance from gel, $s/L$'); a.set_xlim(-0.02,1.02)
    a.text(0.0,1.04,f'({l})',transform=a.transAxes,fontsize=9,fontweight='bold')
ax[0].legend(title=r'time, $Dt/L^2$',fontsize=6,title_fontsize=6,frameon=False,loc='center right',bbox_to_anchor=(1.02,0.45),borderaxespad=0.1,handlelength=1.0,handletextpad=0.4)
ax[2].text(0.97,0.83,r'p$K_\mathrm{a}^\mathrm{app}=9$',transform=ax[2].transAxes,ha='right',fontsize=7)
fig.tight_layout(w_pad=1.2); fig.savefig('fig2.png',dpi=600); plt.close()

# Fig 4 from Table II
d=np.array([14.3,27.8,41.2,53.5,73.5,92.2]); D=np.array([0.164,0.082,0.047,0.035,0.026,0.025]); ss=np.array([0.083,0.040,0.020,0.016,0.0092,0.0066])
print('contrast exponent',np.polyfit(np.log(d),np.log(D),1)[0],'sigma* exponent',np.polyfit(np.log(d),np.log(ss),1)[0])
th=2.1/(2*d*np.sqrt(np.log(0.3*d))); print('eq18',th.round(4), (th/ss).round(2))
dd=np.linspace(13,100,200)
fig,ax=plt.subplots(1,2,figsize=(6.73,2.45))
ax[0].loglog(d,D,'ko-',ms=4,lw=1.2,label='simulation (Table 2)')
ax[0].loglog(dd,D[0]*(dd/d[0])**-1,'--',color='0.5',lw=0.9,label=r'reference slope $-1$')
ax[1].loglog(d,ss,'ks-',ms=4,lw=1.2,label='simulation (Table 2)')
ax[1].loglog(dd,ss[0]*(dd/d[0])**-1,'--',color='0.5',lw=0.9,label=r'reference slope $-1$')
sh=1/(dd*np.sqrt(np.log(0.3*dd))); sh0=1/(d[0]*np.sqrt(np.log(0.3*d[0])))
ax[1].loglog(dd,ss[0]*sh/sh0,':',color='0.3',lw=1.1,label=r'shape of eqn (18), $\propto d^{-1}(\ln\rho d)^{-1/2}$')
ax[1].loglog(d,th,'^',mfc='none',mec='0.3',ms=4.5,label='eqn (18), absolute value')
ticks=[15,20,30,50,70,100]
for a in ax:
    a.xaxis.set_major_locator(FixedLocator(ticks)); a.xaxis.set_major_formatter(FixedFormatter([str(t) for t in ticks])); a.xaxis.set_minor_locator(NullLocator())
    a.set_xlabel(r'shortest-route length, $d$ (cells)'); a.legend(frameon=False,fontsize=6.5,loc='upper right')
yt0=[0.03,0.05,0.1,0.2]; ax[0].yaxis.set_major_locator(FixedLocator(yt0)); ax[0].yaxis.set_major_formatter(FixedFormatter([str(t) for t in yt0])); ax[0].yaxis.set_minor_locator(NullLocator()); ax[0].set_ylim(0.02,0.3)
yt1=[0.005,0.01,0.02,0.05,0.1]; ax[1].yaxis.set_major_locator(FixedLocator(yt1)); ax[1].yaxis.set_major_formatter(FixedFormatter([str(t) for t in yt1])); ax[1].yaxis.set_minor_locator(NullLocator()); ax[1].set_ylim(0.004,0.6)
ax[0].set_ylabel(r'median branch contrast, $\Delta$ (pH units)'); ax[1].set_ylabel(r'critical noise, $\sigma^*$ (pH units)')
for a,l in zip(ax,'ab'): a.text(0.0,1.03,f'({l})',transform=a.transAxes,fontsize=9,fontweight='bold')
fig.tight_layout(w_pad=2); fig.savefig('fig5.png',dpi=600); plt.close()
