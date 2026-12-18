"""Run from the supplement root after reproduce.sh."""
import numpy as np
import pandas as pd
from scipy.integrate import simpson
from pathlib import Path
root=Path('spatial')
df=pd.read_csv(root/'observables.csv')
assert len(df)==201
for k,value in [('action',21.13),('y2',8.74),('neg_abs',-23.86)]:
 change=100*(df[k].iloc[-1]/df[k].iloc[0]-1)
 print(k,'percentage change',change)
 assert round(change,2)==value
assert df.mu_pct.abs().max()<.17
pairs=pd.read_csv(root/'matches.csv')
for i,q in enumerate([.05,0]):
 a,b=pairs[pairs.q1==q].sort_values('L').to_dict('records')
 assert abs(a['q2']-b['q2'])<1e-10
 for key in ['M1','M2']: assert abs(a[key]-b[key])<7e-10
 y,p,r=np.loadtxt(root/f'match{i}.csv',delimiter=',').T
 moments=[]
 for density in (p,r):
  norm=simpson(density,x=y)
  assert abs(norm-1)<1e-9
  moments.append(simpson(y*y*density,x=y)/norm)
 print('pair',i,'q2',b['q2'],'second moments',moments)
 np.testing.assert_allclose(moments,[b['M1'],b['M2']],rtol=0,atol=1e-8)
 pct=100*(moments[1]/moments[0]-1)
 print('increase (%)',pct)
 assert round(pct,2)==[5.86,9.92][i]
print('Figure 5 checks passed.')
