from pathlib import Path
import matplotlib as mpl, matplotlib.pyplot as plt,numpy as np,pandas as pd
from scipy.special import beta
out=Path('figures');out.mkdir(exist_ok=True)
mpl.rcParams.update({'font.size':11,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.labelsize':12,'legend.frameon':False,'legend.fontsize':10,'lines.linewidth':1.8})
colors=['#174b77','#bf521c','#018579','#75468e','#414141']
styles=['-','--','-.',':',(0,(6,1,1,1))]
def pair(l,r):
 fig,(a,b)=plt.subplots(1,2,figsize=(8.3,3.25),layout='constrained')
 for ax,t in zip([a,b],[l,r]):ax.set_title(t,loc='left',fontsize=12)
 return fig,a,b
def save(f,n):f.savefig(out/(n+'.pdf'));plt.close(f)
fig,a,b=pair('(a)  Critical profiles','(b)  Radial norm density')
for d in range(1,6):
 y,f,u=np.loadtxt('profile%d.csv'%d,delimiter=',').T
 for ax,v in [(a,f),(b,y**(d-1)*u**2)]:ax.plot(y,v,ls=styles[d-1],color=colors[d-1],label=f'$d={d}$')
a.set(xlim=(0,6),ylabel='$f_0(y)$',yscale='log',ylim=(.0001,12),xlabel='$y$');a.legend(ncol=2)
b.set(xlim=(0,8),xlabel='$y$',ylabel=r'$y^{d-1}\,|\psi_+(y)|^2$',ylim=(0,None))
save(fig,'fig1_modes')
fig,a,b=pair('(a)  Quartic response','(b)  Sign changes')
t=pd.read_csv('spinodal_response.csv');t=t[(t.L==38)&(t.p==4)&(t.d<=4)].sort_values('d')
for i,(v,l) in enumerate([(t.direct,'Direct'),(-t.induced,'Profile (magnitude)')]):a.plot(t.d,v,ls=styles[i],color=colors[i],label=l)
a.scatter(3.163521,1.910882,color='black',s=16,zorder=5)
a.legend();a.set(xlabel='$d$',ylabel='Magnitude',xlim=(1,4))
r=pd.read_csv('radial.csv');r=r[(r.dx==.01)&(r.kind=='scan')&(r.d<=3.6)]
for i,p in enumerate(range(4,9)):
 z=r[r.p==p];b.plot(z.d,z.C,ls=styles[i],color=colors[i],label=f'$p={p}$')
b.axhline(0,color='.5',lw=.8);b.set(xlim=(.99,3.6),ylim=(-.19,.22),ylabel='$C_p(d)$',xlabel='$d$');b.legend(loc='upper center',bbox_to_anchor=(0.5,-.23),ncol=5,fontsize=8,columnspacing=.8,handlelength=1.7)
save(fig,'fig2_response')
fig,a,b=pair('(a)  Exact response at $d=1$','(b)  Zeros and endpoint tangent')
p=np.linspace(3,12,451)
v=3*2**(-p)*(p-8)*(p-3)*(p-1)/(2*p-1)*beta(p-1,.5)/2
a.axhline(0,color='.5',lw=.8);a.plot(p,v,c=colors[0]);a.scatter(p[::50],v[::50],c=colors[0],s=20)
a.set(xlabel='$p$',ylabel='$C_p(1)$')
rows=open('collocation.txt').readlines()
x,y=zip(*[(float(z.split(',')[3]),float(z.split(',')[2])) for z in rows[:5]]);p,d=zip(*[map(float,z.split()[1:]) for z in rows[5:8]])
b.plot([6.6,8],[1+.172474092*1.4,1],ls='--',c=colors[1],label='Tangent')
b.scatter(x+p,y+d,color=colors[0],s=28,label='Roots',zorder=3)
b.set(xlabel='$p$',ylabel='$d_*(p)$',xticks=range(4,9));b.legend()
save(fig,'fig3_endpoint')
df=pd.read_csv('grid3.csv')
colors=['#006670','#b24424','#564398','#436c23']
fig,axs=plt.subplots(2,2,figsize=(8.6,5.7),layout='constrained')
for (M,g),ax,col,title in zip(df.groupby('model'),axs.flat,colors,['Quartic','Positive quintic + sextic','Negative quintic + sextic','Sextic only']):
 x=g.q
 ax.axhline(0,color='.5',lw=.7)
 ax.plot(x,1e3*g['shift'],lw=2.4,c=col,label='Direct')
 ax.plot(x,1e3*g['first'],ls=':',lw=1.65,c='#253343',label='Leading')
 ax.plot(x,1e3*g['second'],ls='--',lw=1.45,c='#a26c00',label='Two terms')
 ax.set_title(M+'   '+title,loc='left',color=col,fontsize=12)
 ax.set(xticks=[0,.05,.1,.15,.2],xlim=(0,.2),xlabel='$q$',ylabel=r'$10^3\,\Delta\mu_+$')
 ax.spines[['right','top']].set_visible(False)
 if M=='A':ax.legend(frameon=False,fontsize=8,loc='lower left')
 if M in 'BC':
  z={'B':.0693546157,'C':.150008507}[M]
  ax.scatter([z],[0],s=25,c=col,zorder=5)
  ax.annotate(f'{z:.4f}',(z,0),xytext=(-14,12),textcoords='offset points',color=col,fontsize=9)
save(fig,'fig4_finite')
