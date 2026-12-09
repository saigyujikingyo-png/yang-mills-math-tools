#!/usr/bin/env python3
"""Integer/dyadic interval certificate on the actual continuous theta graph.

No floating-point arithmetic participates in acceptance. Trial coefficients are
read as explicit rational data. Every continuous magnetic integral and Bessel
ratio is enclosed by an exact rational series plus a proved remainder.
"""
from fractions import Fraction as F
from functools import lru_cache
import argparse, json, math, pathlib
import sympy as sy
from sympy.physics.wigner import wigner_6j

BITS=130; SCALE=1<<BITS
def ceildiv(a,b):return -((-a)//b)
class I:
  __slots__=('lo','hi')
  def __init__(self,lo,hi=None):self.lo=int(lo);self.hi=int(lo if hi is None else hi)
  @staticmethod
  def fraction(q):
    q=F(q);return I((q.numerator*SCALE)//q.denominator,ceildiv(q.numerator*SCALE,q.denominator))
  def __add__(a,b):
    if not isinstance(b,I):b=I.fraction(b)
    return I(a.lo+b.lo,a.hi+b.hi)
  __radd__=__add__
  def __neg__(a):return I(-a.hi,-a.lo)
  def __sub__(a,b):return a+(-b if isinstance(b,I) else -I.fraction(b))
  def __rsub__(a,b):return I.fraction(b)-a
  def __mul__(a,b):
    if not isinstance(b,I):b=I.fraction(b)
    vals=(a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi)
    return I(min(vals)//SCALE,ceildiv(max(vals),SCALE))
  __rmul__=__mul__
  def inv(a):
    assert not a.lo<=0<=a.hi
    return I((SCALE*SCALE)//a.hi,ceildiv(SCALE*SCALE,a.lo))
  def __truediv__(a,b):return a*(b if isinstance(b,I) else I.fraction(b)).inv()
  def __pow__(a,n):
    assert n>=0
    out=I.fraction(1)
    while n:
      if n&1:out=out*a
      a=a*a;n//=2
    return out
  def sqrt(a):
    assert a.lo>=0
    low=math.isqrt(a.lo*SCALE); high=math.isqrt(a.hi*SCALE)
    if high*high<a.hi*SCALE:high+=1
    return I(low,high)
  def json(a):return {'lo':str(F(a.lo,SCALE)),'hi':str(F(a.hi,SCALE))}
ZERO=I.fraction(0);ONE=I.fraction(1)

def sf(q):return F(int(sy.numer(q)),int(sy.denom(q)))
def sqroot(q):return I.fraction(q).sqrt()

@lru_cache(None)
def norm2(n,j):return F(math.factorial(n+j+1),2**(2*j)*math.factorial(n-j)*(n+1)*math.factorial(j)**2)

@lru_cache(None)
def moment(k,j):
  if k%2:return F(0)
  r=k//2
  return F(2*math.factorial(2*r)*math.factorial(2*j+2),4**(r+j+1)*math.factorial(r)*math.factorial(j+1)*math.factorial(r+j+1))

def exponential_minus(beta,N):
  terms=[F(beta)**k/math.factorial(k) for k in range(N+2)]
  ss=sum(terms[:-1]); rr=F(beta,N+2)
  assert rr<1
  tail=terms[-1]/(1-rr)
  a=I.fraction(1/(ss+tail));b=I.fraction(1/ss)
  return I(a.lo,b.hi)

def bessel_integer(nu,beta,N):
  z=F(beta,2)
  terms=[z**(2*k+nu)/(math.factorial(k)*math.factorial(k+nu)) for k in range(N+2)]
  ss=sum(terms[:-1]);rr=z*z/((N+2)*(N+nu+2))
  assert rr<1
  tail=terms[-1]/(1-rr)
  return I(I.fraction(ss).lo,I.fraction(ss+tail).hi)

def radial_matrices(beta,R,D):
  xx=sy.Symbol('x'); em=exponential_minus(beta,D)
  remainder=F(beta)**(D+1)/math.factorial(D+1)
  err=I.fraction(remainder)
  out=[]
  for j in range(R+1):
    ns=list(range(j,R+1));polys=[sy.Poly(sy.gegenbauer(n-j,j+1,xx),xx) for n in ns]
    mat=[[None]*len(ns) for _ in ns]
    for a,n in enumerate(ns):
      for b in range(a,len(ns)):
        p=polys[a]*polys[b]; integ=F(0)
        for (degree,),coef in p.terms():
          z=sum((F(beta)**k/math.factorial(k))*moment(degree+k,j) for k in range(D+1))
          integ+=sf(coef)*z
        val=(I.fraction(integ)*em)/sqroot(norm2(n,j)*norm2(ns[b],j))
        val=I(val.lo-err.hi,val.hi+err.hi)
        mat[a][b]=val;mat[b][a]=val
    out.append(mat)
  return out,remainder

def kinetic_blocks(beta,R,N):
  bes=[bessel_integer(n+1,beta,N) for n in range(2*R+2)]
  cs=[z/bes[0] for z in bes]
  mats={};rcases=0
  for n in range(R+1):
    for m in range(n,R+1):
      js=list(range(min(n,m)+1));ls=list(range(abs(n-m),n+m+1,2))
      U=[]
      for l in ls:
        row=[]
        for j in js:
          six=wigner_6j(sy.Rational(n,2),sy.Rational(m,2),sy.Rational(l,2),sy.Rational(m,2),sy.Rational(n,2),j)
          val=sqroot(sf(six*six)*(l+1)*(2*j+1))
          if ((-1)**((n+m+l)//2+j))*(1 if six>0 else (-1 if six<0 else 0))<0:val=-val
          row.append(val);rcases+=1
        U.append(row)
      weights=[(cs[n]**3*cs[m]**3*cs[l]).sqrt() for l in ls]
      K=[[sum((U[k][i]*weights[k]*U[k][j] for k in range(len(ls))),ZERO) for j in js] for i in js]
      mats[n,m]=K;mats[m,n]=K
  return mats,cs[R+1]**3,rcases

def matvec(A,v):return [sum((a*b for a,b in zip(row,v)),ZERO) for row in A]
def dot(a,b):return sum((x*y for x,y in zip(a,b)),ZERO)

def certify(beta,R,seed_file):
  D=90;Nseries=90
  B,magerr=radial_matrices(beta,R,D);K,tail,n6j=kinetic_blocks(beta,R,Nseries)
  labels=[(n,m,j) for j in range(R+1) for n in range(j,R+1) for m in range(j,R+1)]
  NN=len(labels);GG=[[ZERO]*NN for _ in range(NN)]
  for ia,(n,m,j) in enumerate(labels):
    for ib in range(ia,NN):
      nn,mm,jj=labels[ib]
      val=sum((K[n,m][j][k]*B[k][n-k][nn-k]*B[k][m-k][mm-k]*K[nn,mm][k][jj]
               for k in range(min(n,m,nn,mm)+1)),ZERO)
      GG[ia][ib]=val;GG[ib][ia]=val
  data=json.loads(pathlib.Path(seed_file).read_text())
  assert data['beta']==beta and data['R']==R and data['labels']==[list(t) for t in labels]
  w=[I.fraction(F(x)) for x in data['coefficients']]
  assert len(w)==NN
  Gw=matvec(GG,w);G2w=matvec(GG,Gw)
  m1=dot(w,Gw);m2=dot(Gw,Gw);m3=dot(Gw,G2w)
  mu=m2/m1
  tr=sum((GG[i][j]**2*(1 if i==j else 2) for i in range(NN) for j in range(i,NN)),ZERO)
  hs2=tr-2*m3/m1+mu**2
  assert m1.lo>0 and mu.lo>0 and hs2.lo>=0
  q=(hs2.sqrt()+tail)/mu
  # Fixed published rational acceptance target, independent of numerical solver.
  target=F(1,10)
  assert q.hi*target.denominator<target.numerator*SCALE, 'certificate failed'
  res={'status':'EXACT_FINITE_CERTIFICATE','beta':beta,'R':R,'dimension':NN,
       'normalization':'probability one-link temporal kernel; shifted M=exp[-beta((1-Re U)+(1-Re V))/2]',
       'target':'lambda1(actual full physical theta A)/lambda0(actual A) < 1/10',
       'certified_q_upper_rational':str(F(q.hi,SCALE)),'certified_target_rational':str(target),
       'actual_trial_Rayleigh_lower_rational':str(F(mu.lo,SCALE)),
       'full_spin_tail':tail.json(),'finite_rank_deflation_HS_squared':hs2.json(),
       'q_interval':q.json(),'m1':m1.json(),'m2':m2.json(),'m3':m3.json(),'tr_G_squared':tr.json(),
       'magnetic_entry_remainder_rational':str(magerr),'Bessel_series_terms':Nseries+1,
       'magnetic_series_terms':D+1,'integer_interval_bits':BITS,'exact_6j_scalar_entries':n6j,
       'seed':pathlib.Path(seed_file).name,
       'scope':'all physical states on the continuous seven-edge two-face theta graph; no winding sectors exist; no 4D or continuum claim'}
  return res

if __name__=='__main__':
  pa=argparse.ArgumentParser();pa.add_argument('--beta',type=int,default=4);pa.add_argument('--R',type=int,default=6);ar=pa.parse_args()
  folder=pathlib.Path(__file__).parent
  res=certify(ar.beta,ar.R,folder/f'trial_beta{ar.beta}_R{ar.R}.json')
  (folder/f'certificate_beta{ar.beta}_R{ar.R}.json').write_text(json.dumps(res,indent=2)+'\n')
  print(json.dumps(res,indent=2))
