#!/usr/bin/env python3
"""Exact polynomial checks of the full physical theta kinetic reduction."""
import json, math, pathlib
import sympy as s
from sympy.physics.wigner import wigner_6j
x,y,t=s.symbols('x y t', real=True)

def norm2(n,j):
    return s.Rational(s.factorial(n+j+1),2**(2*j)*s.factorial(n-j)*(n+1)*s.factorial(j)**2)

def basis(n,m,j):
    pp=0
    z=s.Symbol('z')
    for (p,),c in s.Poly(s.legendre(j,z),z).terms():
        pp += c*t**p*((1-x*x)*(1-y*y))**((j-p)//2)
    return s.expand(s.sqrt((2*j+1)/(norm2(n,j)*norm2(m,j))) * s.gegenbauer(n-j,j+1,x)*s.gegenbauer(m-j,j+1,y)*pp)

def lap(f):
    return s.expand((1-x*x)*s.diff(f,x,2)+(1-y*y)*s.diff(f,y,2)
      +(x*x*(1-y*y)+y*y*(1-x*x)+2*x*y*t)*s.diff(f,t,2)
      +2*t*s.diff(f,x,y)-2*(x*t+y*(1-x*x))*s.diff(f,x,t)
      -2*(y*t+x*(1-y*y))*s.diff(f,y,t)
      -3*x*s.diff(f,x)-3*y*s.diff(f,y)+(6*x*y-2*t)*s.diff(f,t))

def off(n,m,j):
    k=j+1
    return 2*k*s.sqrt(s.Rational(((n+1)**2-k*k)*((m+1)**2-k*k),(2*j+1)*(2*j+3)))

cases=0; blocks=0; recoupling=0; radial_checks=0; maxdegree=6
# Independent exact Euler-beta integration of the radial polynomials. This
# does not reuse the interval certificate's factorial-moment implementation.
for j in range(maxdegree+1):
  for n in range(j,maxdegree+1):
    for nn in range(j,maxdegree+1):
      pp=s.Poly(s.gegenbauer(n-j,j+1,x)*s.gegenbauer(nn-j,j+1,x),x)
      integral=s.Integer(0)
      for (degree,),cc in pp.terms():
        if degree%2:continue
        r=degree//2
        integral += cc*(2/s.pi)*s.gamma(s.Rational(2*r+1,2))*s.gamma(s.Rational(2*j+3,2))/s.gamma(r+j+2)
      assert s.simplify(integral-(norm2(n,j) if n==nn else 0))==0,(n,nn,j)
      radial_checks+=1
for n in range(maxdegree+1):
  for m in range(maxdegree+1):
    js=list(range(min(n,m)+1)); v=[basis(n,m,j) for j in js]
    DD=s.zeros(len(js))
    for j in js:
      d=n*(n+2)+m*(m+2)-2*j*(j+1)
      rhs=d*v[j]
      DD[j,j]=d
      if j: rhs-=off(n,m,j-1)*v[j-1]; DD[j,j-1]=-off(n,m,j-1)
      if j<min(n,m): rhs-=off(n,m,j)*v[j+1]; DD[j,j+1]=-off(n,m,j)
      assert s.Poly(s.expand(-lap(v[j])-rhs),x,y,t).is_zero, (n,m,j)
      cases+=1
    ls=list(range(abs(n-m),n+m+1,2))
    lam=s.Symbol('lam')
    assert s.expand(DD.charpoly(lam).as_expr()-s.prod(lam-l*(l+2) for l in ls))==0
    blocks+=1
    # Independent recoupling construction, including the angular-basis phase.
    U=s.Matrix([[(s.Integer(-1)**((n+m+l)//2+j))*s.sqrt((l+1)*(2*j+1))
                  *wigner_6j(s.Rational(n,2),s.Rational(m,2),s.Rational(l,2),s.Rational(m,2),s.Rational(n,2),j)
                 for j in js] for l in ls])
    assert s.simplify(U*U.T-s.eye(len(js)))==s.zeros(len(js))
    assert s.simplify(U*DD*U.T-s.diag(*[l*(l+2) for l in ls]))==s.zeros(len(js))
    recoupling+=1

result={'status':'ALL_CHECKS_PASSED','independent_exact_radial_integrals':radial_checks,'exact_D_polynomial_cases':cases,'exact_D_spectrum_blocks':blocks,'independent_exact_6j_blocks':recoupling,'max_n_m':maxdegree,'scope':'finite exact identities; not a floating spectral certificate'}
pathlib.Path(__file__).with_name('exact.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
