"""SymPy checks. z=sech^2(x), x=r/sqrt(2), y=sqrt(z)."""
import sympy as s
p=s.symbols('p',positive=True)
r=(2*p-2)/(2*p-1); t=2*p/(2*p+1)
print('factor',s.factor((p-1)*(16-40*r+25*r*t)+6*((4/p-s.Rational(43,6))*r+s.Rational(25,4)*r*t)))
y=s.Symbol('y');f=y**2/2;u=y*(5*y*y-4);m=s.Rational(3,2)
def H(a):
 return s.expand(-(y**2*(1-y**2)*s.diff(a,y,2)+y*(1-2*y**2)*s.diff(a,y))/2+(2-6*y*y)*a)
def inv(rhs,n,odd=False):
 c=s.symbols('c0:'+str(n))
 a=sum(c[i]*y**(2*i+(1 if odd else 2)) for i in range(n))
 eq=s.Poly(H(a)-(m*a if odd else 0)-rhs,y).all_coeffs()
 if odd:eq.append(a.subs(y,1))
 return a.subs(s.solve(eq,c,dict=True)[0])
def I(a):
 return sum(v*s.factorial2(k-2)/s.factorial2(k-1) for (k,),v in s.Poly(a,y).terms())
assert H(u)==m*u or s.expand(H(u)-m*u)==0
for p in range(4,21):
 h=inv(-p*f**(p-1),p-2)
 W=p*(p-1)*f**(p-2)-12*h
 C=I(u**2*W)/I(u**2)
 assert C==s.Rational(3,2**p)*(p-8)*(p-3)*(p-1)/(2*p-1)*s.factorial2(2*p-4)/s.factorial2(2*p-3)
 print(p,C)
 if p==8:
  j=inv(6*h*h-56*f**6*h,11)
  w=inv(-W*u,8,True)
  D=(I(u*u*(336*f**5*h-12*j))+I(u*W*w))/I(u**2)
  print(h,w,j,D,float(D),sep='\n')
