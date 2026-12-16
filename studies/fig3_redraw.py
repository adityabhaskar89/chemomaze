"""Fig. 3 redrawn at 600 dpi from the maze, pH field, route and trajectory digitized from the original figure."""
import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
plt.rcParams.update({'font.family':'DejaVu Serif','font.size':8,'mathtext.fontset':'dejavuserif'})
J=json.load(open('../data/fig3_digitized_maze.json')); n=J['n']; E=J['edges']
xy=lambda u:(u%n, n-1-u//n)
cm=matplotlib.colormaps['RdYlBu_r']; norm=matplotlib.colors.Normalize(1.2,2.6)
fig=plt.figure(figsize=(6.73,2.3))
axs=[fig.add_axes([0.005+0.3*k,0.03,0.285,0.86]) for k in range(3)]
titles=['(a) pH field at release','(b) Shortest route, $d$ = 34','(c) Noisy run, $\\sigma$ = 0.02 (40 moves)']
for k,ax in enumerate(axs):
    segs=[[xy(e[0]),xy(e[1])] for e in E]; cols=[cm(norm(e[2])) for e in E]
    ax.add_collection(LineCollection(segs,colors=cols,linewidths=1.6,capstyle='round'))
    if k:
        hl=[[xy(e[0]),xy(e[1])] for e in E if e[2+k]]
        ax.add_collection(LineCollection(hl,colors='#1b1b2f',linewidths=2.6,capstyle='round'))
    ax.plot(*xy(0),marker='*',color='#d00000',ms=10,zorder=5); ax.plot(*xy(n*n-1),'o',color='k',ms=5,zorder=5)
    ax.set_xlim(-0.6,n-0.4); ax.set_ylim(-0.6,n-0.4); ax.set_aspect('equal'); ax.axis('off'); ax.set_title(titles[k],fontsize=8,pad=3)
cax=fig.add_axes([0.915,0.07,0.014,0.78]); cb=fig.colorbar(matplotlib.cm.ScalarMappable(norm,cm),cax=cax); cb.set_label('pH at release',fontsize=8)
fig.savefig('fig3_maze.png',dpi=600)
