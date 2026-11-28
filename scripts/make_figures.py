import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch
BLUE, ORANGE, INK, INK2 = '#257de0', '#f47230', '#191919', '#666666'
plt.rcParams.update({'font.size':10,'font.family':'serif','axes.edgecolor':INK2,'axes.labelcolor':INK,'xtick.color':INK2,'ytick.color':INK2})
def fw(n):
    a,b='A','AB'
    while len(b)<n: a,b=b,b+a
    return b[:n]
def lap(n):
    w=[1.0 if c=='A' else 2.0 for c in fw(n)]; L=np.zeros((n,n))
    for i in range(n):
        j=(i+1)%n; L[i,i]+=w[i]; L[j,j]+=w[i]; L[i,j]-=w[i]; L[j,i]-=w[i]
    return np.linalg.eigvalsh(L)

# Fig 1: ring of 12 nodes
n=12; W=fw(n); th=np.pi/2-2*np.pi*np.arange(n)/n; R=1.0
fig,ax=plt.subplots(figsize=(4.2,4.2))
for i in range(n):
    j=(i+1)%n; xs=[R*np.cos(th[i]),R*np.cos(th[j])]; ys=[R*np.sin(th[i]),R*np.sin(th[j])]
    A=W[i]=='A'
    ax.plot(xs,ys,color=BLUE if A else ORANGE,lw=2 if A else 4.5,solid_capstyle='round',zorder=1)
    m=(th[i]+th[j])/2 if j else (th[i]+th[i]-2*np.pi/n)/2
    ax.text(1.2*R*np.cos(m),1.2*R*np.sin(m),f"{W[i]}\n{'1' if A else '2'}",ha='center',va='center',fontsize=8,color=INK)
for i in range(n):
    ax.scatter(R*np.cos(th[i]),R*np.sin(th[i]),s=110,color='white',edgecolor=INK,zorder=3,lw=1.2)
    ax.text(0.8*R*np.cos(th[i]),0.8*R*np.sin(th[i]),str(i),ha='center',va='center',fontsize=8,color=INK2)
ax.plot([],[],color=BLUE,lw=2,label='A: conductance 1'); ax.plot([],[],color=ORANGE,lw=4.5,label='B: conductance 2')
ax.legend(loc='center',frameon=False,fontsize=8)
ax.set_aspect('equal'); ax.axis('off'); ax.set_xlim(-1.45,1.45); ax.set_ylim(-1.45,1.45)
fig.savefig('fig1_ring12.pdf',bbox_inches='tight'); fig.savefig('fig1_ring12.png',dpi=200,bbox_inches='tight'); plt.close(fig)

# Fig 2: one transfer step (two-port)
fig,ax=plt.subplots(figsize=(6,2.4)); ax.axis('off'); ax.set_xlim(0,10); ax.set_ylim(-1.2,2.2)
for x,lab in [(2,'node $j$\nvoltage $x_j$'),(7,'node $j{+}1$\nvoltage $x_{j+1}$')]:
    ax.scatter(x,1,s=90,color='white',edgecolor=INK,zorder=3); ax.text(x,1.55,lab,ha='center',va='bottom',fontsize=9)
ax.add_patch(Rectangle((3.7,0.8),1.6,0.4,fc='white',ec=ORANGE,lw=2)); ax.text(4.5,1.0,'$w_j$',ha='center',va='center')
ax.plot([0.3,2],[1,1],color=INK,lw=1.2); ax.plot([2,3.7],[1,1],color=INK,lw=1.2); ax.plot([5.3,7],[1,1],color=INK,lw=1.2); ax.plot([7,9.6],[1,1],color=INK,lw=1.2)
ax.add_patch(FancyArrowPatch((0.5,1.25),(1.6,1.25),arrowstyle='-|>',mutation_scale=10,color=INK2)); ax.text(1.05,1.33,'$y_{j-1}$',ha='center',va='bottom',fontsize=9)
ax.add_patch(FancyArrowPatch((5.5,1.25),(6.6,1.25),arrowstyle='-|>',mutation_scale=10,color=INK2)); ax.text(6.05,1.33,'$y_j$',ha='center',va='bottom',fontsize=9)
ax.plot([2,2],[1,0.2],color=INK,lw=1.2); ax.add_patch(FancyArrowPatch((2.25,0.85),(2.25,0.25),arrowstyle='-|>',mutation_scale=10,color=INK2))
ax.text(2.4,0.55,'leak $\\lambda x_j$',ha='left',va='center',fontsize=9)
ax.plot([1.6,2.4],[0.2,0.2],color=INK,lw=1.2); ax.plot([1.75,2.25],[0.07,0.07],color=INK,lw=1.2); ax.plot([1.9,2.1],[-0.06,-0.06],color=INK,lw=1.2)
ax.text(5,-0.75,r'$(x_{j+1},\,y_j)^{\top}=T_{w_j}(\lambda)\,(x_j,\,y_{j-1})^{\top}$,   $T_w(\lambda)=[[1-\lambda/w,\ -1/w],\ [\lambda,\ 1]]$',ha='center',va='center',fontsize=10)
fig.savefig('fig2_twoport.pdf',bbox_inches='tight'); fig.savefig('fig2_twoport.png',dpi=200,bbox_inches='tight'); plt.close(fig)

# Fig 3: spectrum of the 32-node ring, doubles marked
e=lap(32); gaps=np.diff(e); dbl=e[1:][gaps<1e-8]
fig,ax=plt.subplots(figsize=(6.4,1.8))
ax.scatter(e,np.zeros_like(e),s=26,color=BLUE,zorder=2,label='eigenvalue')
ax.scatter(dbl,np.zeros_like(dbl),s=150,facecolor='none',edgecolor=ORANGE,lw=2,zorder=3,label='double eigenvalue (8 of them)')
ax.set_yticks([]); ax.set_xlabel(r'$\lambda$'); ax.spines[['left','top','right']].set_visible(False)
ax.legend(loc='upper center',bbox_to_anchor=(0.5,-0.55),ncol=2,frameon=False,fontsize=8)
ax.set_title('32-node ring: 32 eigenvalues, 24 distinct',fontsize=10,color=INK,pad=6)
fig.savefig('fig3_spectrum32.pdf',bbox_inches='tight'); fig.savefig('fig3_spectrum32.png',dpi=200,bbox_inches='tight'); plt.close(fig)

# Fig 4: number of double eigenvalues n - a(n), exact data n <= 6000
d={12:3,20:5,32:8,33:1,52:13,53:1,84:21,106:1,136:34,220:55,356:89,576:144,932:233,1508:377,2440:610,3948:987}
fig,ax=plt.subplots(figsize=(6.4,3))
ks=[k for k in d if k not in (33,53,106)]
ax.vlines(ks,0.6,[d[k] for k in ks],color=BLUE,lw=2); ax.scatter(ks,[d[k] for k in ks],s=36,color=BLUE,zorder=3,label='$n=4F_k$: exactly $F_k$ doubles (proved)')
ex=[33,53,106]; ax.scatter(ex,[1]*3,s=64,marker='s',color=ORANGE,zorder=3,label='$n=33,53,106$: one double, $\\lambda=1$')
for k in [12,52,220,932,3948]: ax.annotate(str(d[k]),(k,d[k]),textcoords='offset points',xytext=(0,6),ha='center',fontsize=8,color=INK)
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_ylim(0.6,2000); ax.set_xlim(8,7000)
ax.set_xlabel('ring length $n$'); ax.set_ylabel('$n-a(n)$ (double eigenvalues)')
ax.spines[['top','right']].set_visible(False); ax.grid(axis='y',color='#e6e6e6',lw=0.6)
ax.legend(frameon=False,fontsize=8,loc='upper left')
ax.text(0.99,0.02,'all other $n\\leq 6000$: none',transform=ax.transAxes,ha='right',va='bottom',fontsize=8,color=INK2)
fig.savefig('fig4_degeneracies.pdf',bbox_inches='tight'); fig.savefig('fig4_degeneracies.png',dpi=200,bbox_inches='tight'); plt.close(fig)
print(len(dbl))
