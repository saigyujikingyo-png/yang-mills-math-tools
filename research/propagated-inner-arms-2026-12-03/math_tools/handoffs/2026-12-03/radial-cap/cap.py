"""Exact endpoint audit for the two allowed radial estimators."""
from fractions import Fraction as F
from pathlib import Path
import json
def inv(n,r):return 1/(F(n)+r)
def base(b):return 48+128/b+128/b**2
def energy(b,mu,l):
    return 8*b*(1-2*l*mu+l*l)+16*l*l+16*b*(1-mu**2)+base(b)
def tested(b):
    old=1-F(3,2)/b
    mu=max(w,old)
    l0=b*old/(b+2)
    l=b*mu/(b+2)
    a=energy(b,mu,l0)
    z=energy(b,mu,l)
    assert a-z==8*(b+2)*(l0-l)**2
    assert z<=a<F(370,2) and z<F(369,2)
    assert energy(b,old,l0)==136-98/(b+2)+92/b+128/b**2
    if b<=F(5,2):
        assert mu==w and F(1,4)<=old<=F(2,5)
        assert z<=c1*b+base(b) and a<=c0*b+base(b)
    else:
        assert a<=energy(b,old,l0)
    return dict(beta=str(b),lambda_previous=str(l0),lambda_updated=str(l),scaled_previous=str(a),scaled_updated=str(z))
w=F(0)
for n in [5,4,3,2]:w=inv(n,w)
assert w==F(68,157) and 16*w*w>3
c1=24-20*w*w
c0=24-16*w*w-2*w+F(1,4)
points=[F(2),F(5,2)]
caps=[[c*b+base(b) for b in points] for c in [c0,c1]]
assert max(caps[0])<185 and max(caps[1])<F(369,2)
late=[136+92/b+128/b**2-x for b,x in [(F(5,2),F(98,5)),(F(3),F(0))]]
assert max(late)<F(369,2)
assert F(19,486)/F(369,2)==F(19,89667)
assert 61*6<=369<62*6 and 30*12<=369<31*12
grid=[tested(F(2)+F(i,40)) for i in range(801)]
print(json.dumps(dict(w=str(w),endpoint_bounds=[[str(a) for a in z] for z in caps],
    high_beta=list(map(str,late)),grid_count=len(grid),q='19/89667',half_step='19/89686',
    examples=[tested(F(b)) for b in ['2','2.299188','2.510363','32']]),indent=2))
