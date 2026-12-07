"""Exact rational helpers for TW1--TW5; no sampled Wilson-law claim."""
from fractions import Fraction as F
from itertools import product
from math import factorial
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
I=(F(1),F(0),F(0),F(0))
BASIS=[tuple(F(i==j) for i in range(4)) for j in range(4)]
QS=[tuple(s*x for x in q) for q in BASIS for s in (-1,1)]+[tuple(F(x,2) for x in signs) for signs in product((-1,1),repeat=4)]
def qmul(a,b):
 s,x,y,z=a;t,u,v,w=b
 return (s*t-x*u-y*v-z*w,s*u+x*t+y*w-z*v,s*v+y*t+z*u-x*w,s*w+z*t+x*v-y*u)
def qinv(a):return (a[0],-a[1],-a[2],-a[3])
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def shift(x,mu,n=1,L=7):
 y=list(x);y[mu]=(y[mu]+n)%L;return tuple(y)
def face(x,mu,nu,L=7):
 return (((x,mu),1),((shift(x,mu,L=L),nu),1),((shift(x,nu,L=L),mu),-1),((x,nu),-1))
def incident(coords,L=7):
 private={(tuple(x),2) for x in coords}; fs=set()
 for x,mu in private:
  for nu in (0,1,3):
   a,b=sorted((mu,nu))
   fs.add(face(x,a,b,L));fs.add(face(shift(x,nu,-1,L),a,b,L))
 return private,sorted(fs)
def value(p,U):
 q=I
 for key,s in p:q=qmul(q,U[key] if s==1 else qinv(U[key]))
 return q[0]
def expiv(x,n=100):
 x=F(x);term=F(1);s=term
 for k in range(1,n+1):term*=x/k;s+=term
 first=term*x/(n+1);rho=x/(n+2)
 assert 0<=rho<1
 return s,s+first/(1-rho)
def biv(d,x,n=100):
 x=F(x);term=(x/2)**d/factorial(d);s=term
 for k in range(1,n+1):term*=x*x/(4*k*(d+k));s+=term
 first=term*x*x/(4*(n+1)*(d+n+1));rho=x*x/(4*(n+2)*(d+n+2))
 assert 0<=rho<1
 return s,s+first/(1-rho)
def ivmul(a,b):
 vs=[x*y for x in a for y in b];return min(vs),max(vs)
def ivadd(a,b):return a[0]+b[0],a[1]+b[1]
def ivscale(a,x):return (a[0]*x,a[1]*x) if x>=0 else (a[1]*x,a[0]*x)
def ivdiv(a,b):
 assert b[0]>0
 return ivmul(a,(1/b[1],1/b[0]))
def cd(d,x):
 if x==0:return (F(d==1),F(d==1))
 return ivdiv(biv(d,x),biv(1,x))
def ivpow(a,n):
 assert a[0]>=0
 return a[0]**n,a[1]**n
def tail(beta,D):
 beta=F(beta);d=D+1;rho=beta*(d+1)/(2*d*d)
 assert rho<1
 return expiv(beta*beta/(4*(d+1)))[1]*d*d*(beta/2)**(d-1)/factorial(d)/(1-rho)
def fmt(a):
 out=[]
 for x,rounding in zip(a,(ROUND_FLOOR,ROUND_CEILING)):
  with localcontext() as c:
   c.prec=50;c.rounding=rounding;out.append(str(Decimal(x.numerator)/Decimal(x.denominator)))
 return out

def spectral_bias(beta,power,h=None,D=28):
 E=(F(0),F(0));O=E
 for d in range(1,D+1):
  a=ivpow(cd(d,beta),power)
  if h is not None:a=ivmul(a,ivpow(cd(d,h),2))
  a=ivscale(a,d*d)
  if d%2:E=ivadd(E,a)
  else:O=ivadd(O,a)
 eps=tail(beta,D)
 # All summands nonnegative; each parity receives at most the all-spin tail.
 E=(E[0],E[1]+eps);O=(O[0],O[1]+eps)
 return ivdiv(O,E),eps
