from finite3 import *
for L,t in [(32,1e-8),(42,2e-9)]:
 m=direct(0,'A',L,t)[0]
 for M,low,high in [('A',.1,.24),('B',.025,.09),('C',.075,.16)]:
  F=lambda q:direct(q,M,L,t)
  a=brentq(lambda q:F(q)[1],low,high,xtol=2e-10)
  b=brentq(lambda q:F(q)[0]-m,a,high,xtol=2e-10)
  print(L,M,a,F(a)[0],b,F(b)[1],flush=True)
