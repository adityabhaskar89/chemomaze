import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle, FancyArrowPatch, FancyBboxPatch
from matplotlib.colors import LinearSegmentedColormap
plt.rcParams.update({'font.family':'DejaVu Serif','font.size':7,'mathtext.fontset':'dejavuserif'})
fig=plt.figure(figsize=(6.73,2.75))
# ---------- (a) experiment ----------
ax=fig.add_axes([0.005,0.03,0.30,0.86]); ax.set_xlim(-0.3,6.3); ax.set_ylim(-1.0,6.6); ax.axis('off'); ax.set_aspect('equal')
n=6; rng=np.random.default_rng(3)
# maze via DFS
adj={i:set() for i in range(n*n)}; seen={0}; st=[0]
def nb(i):
    r,c=divmod(i,n); o=[]
    if r>0:o.append(i-n)
    if r<n-1:o.append(i+n)
    if c>0:o.append(i-1)
    if c<n-1:o.append(i+1)
    return o
while st:
    i=st[-1]; f=[j for j in nb(i) if j not in seen]
    if not f: st.pop(); continue
    j=f[rng.integers(len(f))]; adj[i].add(j); adj[j].add(i); seen.add(j); st.append(j)
# BFS distance from gel cell (top-right = n-1)
from collections import deque
g=n-1; dist={g:0}; q=deque([g])
while q:
    i=q.popleft()
    for j in adj[i]:
        if j not in dist: dist[j]=dist[i]+1; q.append(j)
cm=LinearSegmentedColormap.from_list('ph',['#d7301f','#fdae61','#fff7d6','#a6cee3','#2c7fb8'])
D=max(dist.values())
for i in range(n*n):
    r,c=divmod(i,n); y=n-1-r
    ax.add_patch(Rectangle((c,y),1,1,color=cm(float(min(1.0,(dist[i]/D)**0.6))),lw=0))
for i in range(n*n):
    r,c=divmod(i,n); y=n-1-r
    if c<n-1 and i+1 not in adj[i]: ax.plot([c+1,c+1],[y,y+1],color='k',lw=1.6,solid_capstyle='round')
    if r<n-1 and i+n not in adj[i]: ax.plot([c,c+1],[y,y],color='k',lw=1.6,solid_capstyle='round')
ax.add_patch(Rectangle((0,0),n,n,fill=False,lw=1.6,color='k'))
# route from start (bottom-left = n*(n-1)) to gel
s=n*(n-1); path=[s]
while path[-1]!=g:
    i=path[-1]; path.append(min(adj[i],key=lambda j:dist[j]))
P=np.array([[divmod(i,n)[1]+0.5, n-1-divmod(i,n)[0]+0.5] for i in path])
ax.plot(P[:,0],P[:,1],color='#ff8c00',lw=1.6,ls=(0,(3,1.5)))
ax.add_patch(Rectangle((n-0.85,n-0.85),0.7,0.7,color='#a50f15'))
ax.add_patch(Circle((0.5,0.5),0.3,color='#ff8c00',ec='#7a3b00',lw=0.8))
ax.text(n,n+0.25,'acid gel',ha='right',va='bottom',fontsize=6.3,color='#a50f15')
ax.text(0.0,-0.2,'droplet (oil + HDA) at the entrance',ha='left',va='top',fontsize=6.3)
ax.text(0.0,-0.75,'maze filled with KOH; colors: pH field',ha='left',va='top',fontsize=6.3)
ax.text(0,n+0.25,'dashed: shortest route',ha='left',va='bottom',fontsize=6.3,color='#c25e00')
fig.text(0.01,0.95,'(a)',fontsize=9,fontweight='bold')
# ---------- (b) interface chemistry ----------
bx=fig.add_axes([0.32,0.03,0.33,0.86]); bx.set_xlim(0,10); bx.set_ylim(0,8.3); bx.axis('off'); bx.set_aspect('equal')
xx=np.linspace(0,10,200); 
for k in range(len(xx)-1):
    bx.add_patch(Rectangle((xx[k],0.0),xx[k+1]-xx[k],7.3,color=cm(0.15+0.75*xx[k]/10),lw=0))
bx.add_patch(Circle((5,3.8),1.8,color='#ffd08a',ec='#7a3b00',lw=1.0))
bx.text(5,4.25,'mineral oil\n+ HDA',ha='center',va='center',fontsize=6.5)
bx.text(0.25,7.05,'acid side (lower pH)',ha='left',va='top',fontsize=6.5)
bx.text(9.75,7.05,'base side (pH 12)',ha='right',va='top',fontsize=6.5)
bx.text(0.25,6.35,'HDA$^{-}$ + H$^{+}$\n→ HDA',ha='left',va='top',fontsize=6.3)
bx.text(9.75,6.35,'HDA + OH$^{-}$\n→ HDA$^{-}$ + H$_2$O',ha='right',va='top',fontsize=6.3)
th1=np.linspace(np.pi*0.92,np.pi*0.12,40)
for sgn in (1,-1):
    xs=5+2.25*np.cos(th1); ys=3.8+sgn*2.25*np.sin(th1)
    bx.plot(xs[:-3],ys[:-3],color='#08519c',lw=1.0)
    bx.add_patch(FancyArrowPatch((xs[-4],ys[-4]),(xs[-1],ys[-1]),arrowstyle='-|>',mutation_scale=8,color='#08519c',lw=1.0))
bx.add_patch(FancyArrowPatch((2.9,3.8),(0.9,3.8),arrowstyle='-|>',mutation_scale=11,color='#a50f15',lw=1.8))
bx.text(1.8,3.45,'droplet\nmotion',ha='center',va='top',fontsize=6,color='#a50f15')
bx.text(9.8,2.2,'surface flow\ntoward higher\ntension',ha='right',va='center',fontsize=5.8,color='#08519c')
bx.text(5,1.45,'protonated HDA lowers the interfacial tension\non the acid side, and the Marangoni flow\npushes the droplet toward the acid',ha='center',va='top',fontsize=5.6)
fig.text(0.325,0.95,'(b)',fontsize=9,fontweight='bold')
# ---------- (c) information chain ----------
cx=fig.add_axes([0.67,0.03,0.33,0.90]); cx.set_xlim(0,10); cx.set_ylim(0,10.4); cx.axis('off')
boxes=[('acid and base inventories, neutralization','set the pH field (Sections 3 and 6.6)','#fde0dd'),
       ('pH field: a code for the distance to the acid','first passage, Varadhan limit (Section 3)','#fff7d6'),
       ('HDA transducer: p$K_\\mathrm{a}$, kinetics, isotherm','logarithmic, fold-change-like (Section 4)','#e5f5e0'),
       ('noisy decision at each junction, noise $\\sigma$','success law, critical noise (Section 5)','#deebf7'),
       ('route: shortest-path probability, bits per cell','design map and rules (Sections 6, 7)','#efedf5')]
H=1.62; gap=0.42; y=10.2
for k,(t1,t2,c) in enumerate(boxes):
    y0=y-H
    cx.add_patch(FancyBboxPatch((0.15,y0),9.7,H,boxstyle='round,pad=0.02,rounding_size=0.25',fc=c,ec='0.35',lw=0.7))
    cx.text(5,y0+H*0.64,t1,ha='center',va='center',fontsize=6.4)
    cx.text(5,y0+H*0.26,t2,ha='center',va='center',fontsize=5.9,color='0.25',style='italic')
    if k<len(boxes)-1: cx.add_patch(FancyArrowPatch((5,y0),(5,y0-gap),arrowstyle='-|>',mutation_scale=7,color='0.25',lw=0.9))
    y=y0-gap
fig.text(0.67,0.95,'(c)',fontsize=9,fontweight='bold')
fig.savefig('fig1_schematic.png',dpi=300)
