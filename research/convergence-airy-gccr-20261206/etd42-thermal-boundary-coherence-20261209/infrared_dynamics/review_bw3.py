#!/usr/bin/env python3
"""Same-model cold review of BW3: symbolic constants and independent polar integrals.

This is a cross-review of the root's result, with zero extra ETD credit.
The exact equalities are finite symbolic checks; mpmath values are diagnostics.
"""
from pathlib import Path
import hashlib
import json
import sympy as sp
import mpmath as mp

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent/'root'
s=sp.symbols('s',positive=True)
moment=lambda n: sp.gamma(sp.Rational(n+1,2))/(2*s**sp.Rational(n+1,2))
N0sq=4*s**sp.Rational(3,2)/sp.sqrt(sp.pi)
N1sq=8*s**sp.Rational(7,2)/(3*sp.sqrt(sp.pi))
exact=[]
def eq(name,value,target):
    assert sp.simplify(value-target)==0, name
    exact.append(name)

eq('f0 norm',N0sq*moment(2),1)
eq('f1 norm',N1sq*(moment(6)-3*moment(4)/s+9*moment(2)/(4*s*s)),1)
eq('orthogonality',moment(4)-3*moment(2)/(2*s),0)
eq('f0 X2',N0sq*moment(4),3/(2*s))
eq('f1 X2',N1sq*(moment(8)-3*moment(6)/s+9*moment(4)/(4*s*s)),7/(2*s))
eq('cross X squared',N0sq*N1sq*(moment(5)-3*moment(3)/(2*s))**2,2/(3*sp.pi*s))

t=sp.symbols('t',positive=True)
f=sp.asin(t)/sp.sqrt(1-t*t)
fpp=3*t/(1-t*t)**2+(1+2*t*t)*sp.asin(t)/(1-t*t)**sp.Rational(5,2)
eq('quadrant F second derivative',sp.diff(f,t,2),fpp)
bridge_formula=2/sp.pi*(3*t/sp.sqrt(1-t*t)+(1+2*t*t)*sp.asin(t)/(1-t*t))
eq('bridge XY ratio',2/sp.pi*(1-t*t)**sp.Rational(3,2)*fpp,bridge_formula)

n,beta=sp.symbols('n beta',positive=True)
eq('integrated Bessel majorant derivative',sp.diff(n*sp.log(1+(n+2)/(2*beta)),beta),-n*(n+2)/(beta*(2*beta+n+2)))

u,z=sp.symbols('u z',real=True)
jleft=sp.Rational(3,2)*(sp.integrate((1+u)*(1-z+u),(u,z-1,0))+sp.integrate((1-u)*(1-z+u),(u,0,z))+sp.integrate((1-u)*(1+z-u),(u,z,1)))
jright=sp.Rational(3,2)*sp.integrate((1-u)*(1-z+u),(u,z-1,1))
eq('Jackson cubic 0 to 1',jleft,1-sp.Rational(3,2)*z*z+sp.Rational(3,4)*z**3)
eq('Jackson cubic 1 to 2',jright,(2-z)**3/4)
w=sp.symbols('w',positive=True,integer=True)
k=sp.symbols('k',positive=True,integer=True)
eq('Jackson normalization',w*w+2*sp.summation((w-k)**2,(k,1,w-1)),(2*w**3+w)/3)

mp.mp.dps=70
sm=mp.sqrt(8);rm=3-sm;alpha=1/(2*rm)
xy=lambda a: mp.sin(a)*mp.cos(a)
den=mp.quad(lambda a: xy(a)*((alpha-xy(a))**(-2)-(alpha+xy(a))**(-2))/4,[0,mp.pi/4,mp.pi/2])
num=mp.quad(lambda a: xy(a)**2*((alpha-xy(a))**(-3)-(alpha+xy(a))**(-3))/2,[0,mp.pi/4,mp.pi/2])
bridge_xy=num/den
closed=2/mp.pi*(3*rm/mp.sqrt(1-rm*rm)+(1+2*rm*rm)*mp.asin(rm)/(1-rm*rm))
assert abs(bridge_xy-closed)<mp.mpf('1e-60')
C0=3*(3/(2*sm)-bridge_xy)
gamma_lower=2/(mp.pi*sm)-21*rm*rm/(2*sm)+rm*rm*C0
assert C0>0 and gamma_lower>0

out={
 'status':'PASS',
 'scope':__doc__,
 'symbolic_equalities':exact,
 'symbolic_count':len(exact),
 'polar_integrals_count':2,
 'precision_decimal_digits':mp.mp.dps,
 'C0':str(C0),
 'Gamma_lower':str(gamma_lower),
 'bridge_XY_absolute_difference':str(abs(bridge_xy-closed)),
 'reviewed_proof_sha256':hashlib.sha256((ROOT/'BW3-ACTUAL-BAND-LOSS-SHARPNESS.md').read_bytes()).hexdigest(),
 'reviewed_BW2_sha256':hashlib.sha256((ROOT/'BW2-POSITIVE-COHERENCE-BAND.md').read_bytes()).hexdigest(),
 'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
 'versions':{'sympy':sp.__version__,'mpmath':mp.__version__}
}
(HERE/'review_bw3.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
