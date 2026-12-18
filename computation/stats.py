import pandas as pd
df=pd.read_csv('grid3.csv')
b=pd.read_csv('check3.csv')
c=df.merge(b,on=['q','model'])
print(len(c),max(abs(c.mu_x-c.mu_y)))
for M,g in df.groupby('model'):
 print(M)
 for e in [g.err1.abs(),g.err2.abs()]:
  for lim in [abs(g['shift'])*.1,g.mu*.001]:
   print(g.loc[e>lim,'q'].min(),end=' ')
  print(e.max())
 print(g.iloc[[50,100,150,200]][['q','shift','second','err2','negative','center']])
