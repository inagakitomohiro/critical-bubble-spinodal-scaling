import pandas as pd,numpy as np
import matplotlib as mpl, matplotlib.pyplot as plt
mpl.rcParams.update({'font.size':10.5,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False,'lines.linewidth':2})
df=pd.read_csv('observables.csv')
fig=plt.figure(figsize=(9,6.6),layout='constrained')
gs=fig.add_gridspec(2,2,height_ratios=[1,1])
a=fig.add_subplot(gs[0,0]);b=fig.add_subplot(gs[0,1]);c=fig.add_subplot(gs[1,0]);d=fig.add_subplot(gs[1,1])
colors=['#136553','#b43f19','#204b91','#883b89','#ac7302']
names=[r'$\mathcal{S}_3$',r'$|\mu_-|$',r'$\mu_+$',r'$\xi_{\rm loc}/\xi_{\rm f}$',r'$\langle y^2\rangle_+$']
for ax in (a,b):
 ax.axhline(0,lw=.7,color='.45')
 ax.set(xticks=np.arange(5)*.05,xlabel='$q$',ylabel='Relative change (%)',xlim=(0,.2))
 ax.grid(axis='y',alpha=.15)
for i,k in enumerate(['action','neg_abs','mu','loc_over_xif','y2']):
 for ax in ([a,b] if i in [2,3] else [a]):
  ax.plot(df.q,df[k+'_pct'],ls=['-','--','-',(0,(3,2)),'-.'][i],color=colors[i],label=names[i])
a.set_ylim(-26,24)
a.legend(loc="upper left",fontsize=8.5,ncol=2,columnspacing=.7)
b.legend(loc='lower left',fontsize=9)
b.set_ylim(-.36,.02)
for i,ax in enumerate([c,d]):
 row=pd.read_csv('matches.csv').iloc[i+2]
 x,p,r=np.loadtxt('match%d.csv'%i,delimiter=',').T
 ax.plot(x,p,color='#204b91',label=f'$q={row.q1:g}$')
 ax.plot(x,r,'--',color='#b43f19',label=rf'$q\simeq {row.q2:.5f}$')
 ax.set(xlim=(0,6.4),ylim=(0,.74),xlabel='$y$',ylabel=r'$P_+(y)$')
 ax.legend(fontsize=9,loc='upper right')
 ax.text(.97,.71,rf'$\mu_+/2={row.ratio:.6f}$'+'\n'+rf'$\xi_{{\rm loc}}/\xi_{{\rm f}}={row.length:.5f}$'+'\n'+rf'$M_2:\ +{row.increase:.2f}\%$',transform=ax.transAxes,ha='right',va='top',linespacing=1.55,fontsize=10)
for ax,title in zip([a,b,c,d],['(a)  Responses in three dimensions','(b)  Eigenvalue and decay length','(c)  Equal eigenvalue ratios at finite q','(d)  Return to the spinodal eigenvalue ratio']):
 ax.set_title(title,loc='left',fontsize=11)
fig.savefig('fig5_spatial.pdf')
fig.savefig('view.png',dpi=160)
