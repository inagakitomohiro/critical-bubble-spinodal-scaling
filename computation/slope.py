"""Exact mixed derivative by the radial drift identity. Run next to exact.py."""
exec(open('exact.py').read().split('for p in range')[0])
h=inv(-8*f**7,6); W=56*f**6-12*h; w=inv(-W*u,8,True)
P=86*y**2-75*y**4
T=s.expand(-24*u*w+336*f**5*u*u-W*P+192*((2-12*f)*h+8*f**7))
Q=inv(T-18*(2*f-6*f*f),8)
def grad(a,b):return s.diff(a,y)*s.diff(b,y)*y*y*(1-y*y)/2
k=s.Symbol('k')
def J(a):
 total=0
 for (i,),coef in s.Poly(a,y).terms():
  n=i//2
  assert i==2*n and n>0
  poly=s.prod((k*k+4*l*l)/(2*l*(2*l+1)) for l in range(1,n))
  for (j,),v in s.Poly(poly,k).terms():
   m=j+3
   total-=coef*v*s.pi*s.factorial(m-1)*(2**m-1)*s.zeta(m)/s.pi**m
 return total
def integ(a):return s.integrate(a,y).expand()
M=(J(-u*u/2+integ(P*s.diff(f,y)))/2+96*I(grad(f,f)))/I(u*u)
B=(J(-u*w+integ(Q*s.diff(f,y)+P*s.diff(h,y)))/2+192*I(grad(f,h))-9*I(grad(f,f))-M*2*I(u*w))/I(u*u)
print(Q,M,s.N(M,15),B,s.N(B,15),s.N(3*5*7*I(y**14)/(256*15*B),15),sep='\n')
# Rational enclosure using integral-test tails and Machin's formula
def atan_bounds(k):
 a=sum(s.Rational((-1)**j,(2*j+1)*k**(2*j+1)) for j in range(16))
 return a,a+s.Rational(1,33*k**33)
a,b=atan_bounds(5);c,e=atan_bounds(239)
lo,hi=16*a-4*e,16*b-4*c
L=U=s.Rational(48,5005)
for n in range(3,18,2):
 coeff=B.coeff(s.zeta(n))*s.pi**(n-1)
 z=sum(s.Rational(1,i**n) for i in range(1,101))
 bounds=[coeff*(z+s.Rational(1,(n-1)*k**(n-1)))/pi**(n-1) for k,pi in [(101,hi),(100,lo)]]
 L+=min(bounds);U+=max(bounds)
print(float(L),float(U))
assert L>s.Rational(54060,10**6) and U<s.Rational(54061,10**6)
