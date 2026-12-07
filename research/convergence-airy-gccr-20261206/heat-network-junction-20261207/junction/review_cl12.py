#!/usr/bin/env python3
"""Independent scoped CL1/CL2 review checks. Zero new ETD cycles."""
from fractions import Fraction as F
from pathlib import Path
import json
import mpmath as mp

mp.mp.dps=110
root=Path(__file__).resolve().parent
pi_upper=F(355,113)
b_lower=F(11,3)/(pi_upper*pi_upper)
exponents={
    'CL1_component_k50':50*F(2,9)*b_lower-4,
    'CL2_component_k64':64*F(5,24)*b_lower-4,
    'ETD17_small_clock_union':20*b_lower-4,
}
assert all(x>0 for x in exponents.values())
out={'review_scope':'CL1 and CL2 only; zero new ETD cycles',
     'exact_exponent_lower_bounds':{k:str(v) for k,v in exponents.items()},
     'endpoint_image_diagnostics':[]}
for p,q,N in [(1,2,10),(3,4,20),(7,8,28),(15,16,42)]:
    r=F(p,q); t=-2*mp.log(mp.mpf(p)/q)
    h0=sum(F(d*d)*r**(d*d-1) for d in range(1,N+1))
    hp=sum(F((-1)**(d-1)*d*d)*r**(d*d-1) for d in range(1,N+1))
    eps=F((N+1)**2)*r**((N+1)**2-1)/(1-4*r**(2*N+3))
    assert hp > eps
    conv=lambda x: mp.mpf(x.numerator)/x.denominator
    c=mp.sqrt(mp.pi/2)*mp.exp(t/2)*t**(-mp.mpf(3)/2)
    im0=c*(1+2*sum((1-4*mp.pi**2*k*k/t)*mp.exp(-2*mp.pi**2*k*k/t)
                  for k in range(1,30)))
    imp=2*c*sum((((2*k+1)**2*mp.pi**2/t)-1)*mp.exp(-(2*k+1)**2*mp.pi**2/(2*t))
                 for k in range(30))
    # Diagnostics compare independently implemented image series against a
    # certified whole-character interval. The image evaluation itself is not interval arithmetic.
    assert abs(im0-conv(h0)) <= conv(eps)
    assert abs(imp-conv(hp)) <= conv(eps)
    one_minus_R=2*imp/(im0+imp)
    lower=2*mp.exp(-mp.pi**2/(2*t))
    if t<=1:
        assert im0<=c and imp>=2*c*(mp.pi**2/t-1)*mp.exp(-mp.pi**2/(2*t))
        assert one_minus_R>=lower
    out['endpoint_image_diagnostics'].append({
        'q':str(r),'t':mp.nstr(t,20),'N':N,
        'image_inside_whole_character_interval':True,
        '1_minus_R_over_CL2_lower':mp.nstr(one_minus_R/lower,20),
        'CL2_t_le_1_scope':bool(t<=1),
        'status':'NUMERICAL-DIAGNOSTIC with exact spectral tail as independent reference'})
(root/'CL12-INDEPENDENT-CHECKS.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
print('CL1/CL2 independent scoped checks PASS')
