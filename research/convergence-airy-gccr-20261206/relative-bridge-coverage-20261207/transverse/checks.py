from fractions import Fraction as F
from math import factorial
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
import json
COUNT=0
def ck(test):
 global COUNT
 assert test
 COUNT+=1

def exp_interval(x,n=180):
 x=F(x);term=F(1);s=term
 for k in range(1,n+1):
  term*=x/k;s+=term
 first=term*x/(n+1);ratio=x/(n+2)
 assert ratio<1
 return s,s+first/(1-ratio)

def bessel_interval(n,x,kmax=180):
 x=F(x);term=(x/2)**n/factorial(n);s=term
 for k in range(1,kmax+1):
  term*=x*x/(4*k*(n+k));s+=term
 first=term*x*x/(4*(kmax+1)*(n+kmax+1))
 ratio=x*x/(4*(kmax+2)*(n+kmax+2))
 assert ratio<1
 return s,s+first/(1-ratio)

def z4(x):
 if x==0:return F(1),F(1)
 a,b=bessel_interval(1,x);return 2*a/x,2*b/x

def ratio(a,b):return a[0]/b[1],a[1]/b[0]
def center(r):return (r[0]-1)/(r[0]+1),(r[1]-1)/(r[1]+1)
def decimal_bound(x, rounding):
 with localcontext() as ctx:
  ctx.prec=60;ctx.rounding=rounding
  return str(Decimal(x.numerator)/Decimal(x.denominator))
def fmt(a):return [decimal_bound(a[0],ROUND_FLOOR),decimal_bound(a[1],ROUND_CEILING)]

def ts1():
 out={}
 for k in [F(1,2),F(1),F(2),F(4)]:
  a,b=z4(6*k),z4(4*k)
  rr=ratio(a,b);ee=exp_interval(10*k)
  odds=(rr[0]*ee[0],rr[1]*ee[1]);eta=center(odds)
  ck(0<eta[0]<eta[1]<1)
  out[str(k)]=fmt(eta)
 ck(center((ratio(z4(6),z4(4))[0]*exp_interval(10)[0],ratio(z4(6),z4(4))[1]*exp_interval(10)[1]))[0]>F(99997,100000))
 return out


def add(a,b):return a[0]+b[0],a[1]+b[1]
def scale(a,x):
 x=F(x)
 return (x*a[0],x*a[1]) if x>=0 else (x*a[1],x*a[0])
def mul(a,b):
 vals=[a[i]*b[j] for i in (0,1) for j in (0,1)]
 return min(vals),max(vals)
def cheb(n,x):
 x=F(x)
 if n==0:return F(1)
 a,b=F(1),2*x
 for k in range(2,n+1):a,b=b,2*x*b-a
 return b

def cd(d,x):
 if x==0:return (F(1),F(1)) if d==1 else (F(0),F(0))
 return ratio(bessel_interval(d,x),bessel_interval(1,x))
def tail(kappa,D):
 kappa=F(kappa);d=D+1
 rho=kappa*(d+1)/(2*d*d)
 assert rho<1
 return exp_interval(kappa*kappa/(4*(d+1)))[1] * d*d*(kappa/2)**(d-1)/factorial(d)/(1-rho)
def pair(kappa,h1,h2,c,D=24):
 E=(F(0),F(0));O=E
 for d in range(1,D+1):
  v=scale(mul(mul(cd(d,kappa),cd(d,h1)),cd(d,h2)),d*cheb(d-1,c))
  if d%2:E=add(E,v)
  else:O=add(O,v)
 delta=tail(kappa,D)
 E=(E[0]-delta,E[1]+delta);O=(O[0]-delta,O[1]+delta)
 assert E[0]>0
 vals=[O[i]/E[j] for i in (0,1) for j in (0,1)]
 return {'E':E,'O':O,'b':(min(vals),max(vals)),'tail':delta}

def ts2():
 out={}
 for beta in [F(1,2),F(1),F(2),F(4)]:
  p=pair(beta,5*beta,5*beta,F(1),D=40)
  ck(0<p['b'][0]<p['b'][1]<1)
  out[str(beta)]={'bias':fmt(p['b']),'tail_upper':decimal_bound(p['tail'],ROUND_CEILING)}
 for c in [F(0),F(1,2),F(-1,2),F(1,3),F(-1,3)]:
  p=pair(1,5,5,c)
  out['angle_'+str(c)]={'bias':fmt(p['b']),'tail_upper':decimal_bound(p['tail'],ROUND_CEILING)}
  if c==0:ck(p['O'][0]<=0<=p['O'][1])
 for n in range(1,50,2):ck(cheb(n,0)==0)
 ck(F(35,15)**3==F(7,3)**3)
 return out


def ts3():
 out={}
 p1=pair(1,5,5,1);p2=pair(1,5,5,F(-1,2))
 E=add(scale(p1['E'],F(1,3)),scale(p2['E'],F(2,3)))
 O=add(scale(p1['O'],F(1,3)),scale(p2['O'],F(2,3)))
 b=ratio(O,E)
 ck(b[0]>F(16,10000))
 ck(F(1,3)+F(2,3)*F(-1,2)==0)
 for d in range(4,80,2):
  mm=(d+2*cheb(d-1,F(-1,2)))/3
  ck(mm>=F(d-2,3)>0)
 out['zero_dipole_pre_even_bias']=fmt(b)
 p1=pair(1,5,5,1);p2=pair(1,5,5,F(1,2))
 bq=add(scale(p1['b'],F(1,3)),scale(p2['b'],F(-2,3)))
 ck(bq[1]<-F(8,1000))
 out['zero_dipole_even_carrier_bias']=fmt(bq)
 # Exact finite carrier tests of the outside/local odds join.
 for z in range(1,31):
  weights=[F(z,7),F(z+2,11),F(2*z+1,13)]
  C0=[F(z+1),F(2*z+1),F(3*z+2)]
  C1=[F(z+3),F(z+4),F(2*z+3)]
  Es=[F(z+4),F(z+5),F(z+6)]
  Os=[F(z,2),-F(z,3),F(z,5)]
  Z0=sum(w*c*(e+o) for w,c,e,o in zip(weights,C0,Es,Os))
  Z1=sum(w*c*(e-o) for w,c,e,o in zip(weights,C1,Es,Os))
  qe=[w*(a+b)*e/2 for w,a,b,e in zip(weights,C0,C1,Es)]
  norm=sum(qe);qs=[v/norm for v in qe]
  ds=[(a-b)/(a+b) for a,b in zip(C0,C1)]
  ps=[o/e for o,e in zip(Os,Es)]
  joined=sum(q*(d+p) for q,d,p in zip(qs,ds,ps))/(1+sum(q*d*p for q,d,p in zip(qs,ds,ps)))
  ck(joined==(Z0-Z1)/(Z0+Z1))
 out['exact_outside_odds_cases']=30
 return out

if __name__=='__main__':
 out={'TS1_center_odd_defect_exact_intervals':ts1(),'TS2_pair_fulltail':ts2(),'TS3_actual_exterior_controls':ts3(),'exact_assertions':COUNT}
 print(json.dumps(out,indent=2))
