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
# Frozen exact regression values, separate from the floating diagnostics. In
# particular these detect dropping the eps factor in the denominator below.
expected_xi = {
    16: F(18609804253602001267, 14861623079730737471),
    64: F(2249864141278215086256814715, 21169236146126924855728259342),
    256: F(4552256767123167347300545374634907251, 376586469595366728156288261417944093564),
    1024: F(1732915904467765389044376681886598975608074875, 1173884608109380949555859770281509431965065424952),
    4096: F(23700079761148032668391419841973674889157129363964760127, 129184050114478155281837902693251307870046289920419368691120),
}
for ti in (16,64,256,1024,4096):
    t=F(ti); root=isqrt(ti); assert root*root==ti
    den=dw(t); assert den>0
    gamma=sum(abs(a)*c(t+j) for j,a in enumerate(coef))/den
    eps=F(1,2)
    num=sum(abs(a)*j*(c(t+j-eps)-c(t+j)) for j,a in enumerate(coef))
    xi=num/(eps*root*den)
    if xi != expected_xi[ti]:
        raise ArithmeticError(f"Exact filter budget changed at T={ti}")
    spatial=sum(a*c(t+j,t) for j,a in enumerate(coef))/den
    temporal=dw(t+1)/den
    assert xi>0 and 0<spatial<1 and 0<temporal<1
    rows.append(dict(T=ti,Gamma=float(gamma),Xi_upper=float(xi),
        Xi_times_T_three_halves=float(xi*t*root),
        spatial_s1=float(spatial),temporal_h1=float(temporal),
        Xi_exact=str(xi)))
assert all(rows[i+1]['Xi_upper']<rows[i]['Xi_upper'] for i in range(len(rows)-1))
print(json.dumps({'status':'passed','model':'buffered massless transverse scalar; not Wilson','rows':rows},indent=2))
