"""Exact finite-time check for a source-weighted filter-bias certificate.

Massless 4D scalar with a transverse unit difference, fixed positive buffer 1.
D(T)=1/(T+1)^2-1/((T+1)^2+1).  Filter w(E)=(exp(-E)-1/2)^2.
This checks a general spectral/geometry diagnostic, not Wilson dynamics.
"""
from fractions import Fraction as F
from math import isqrt
import json

def c(t, x2=F(0)):
    z=(t+1)**2+x2
    return 1/z-1/(z+1)

coef=[F(1,4),F(-1),F(1)]
def dw(t):
    return sum(a*c(t+j) for j,a in enumerate(coef))

rows=[]
for ti in (16,64,256,1024,4096):
    t=F(ti); root=isqrt(ti); assert root*root==ti
    den=dw(t); assert den>0
    gamma=sum(abs(a)*c(t+j) for j,a in enumerate(coef))/den
    eps=F(1,2)
    num=sum(abs(a)*j*(c(t+j-eps)-c(t+j)) for j,a in enumerate(coef))
    xi=num/(eps*root*den)
    spatial=sum(a*c(t+j,t) for j,a in enumerate(coef))/den
    temporal=dw(t+1)/den
    assert xi>0 and 0<spatial<1 and 0<temporal<1
    rows.append(dict(T=ti,Gamma=float(gamma),Xi_upper=float(xi),
        Xi_times_T_three_halves=float(xi*t*root),
        spatial_s1=float(spatial),temporal_h1=float(temporal),
        Xi_exact=str(xi)))
assert all(rows[i+1]['Xi_upper']<rows[i]['Xi_upper'] for i in range(len(rows)-1))
print(json.dumps({'status':'passed','model':'buffered massless transverse scalar; not Wilson','rows':rows},indent=2))
