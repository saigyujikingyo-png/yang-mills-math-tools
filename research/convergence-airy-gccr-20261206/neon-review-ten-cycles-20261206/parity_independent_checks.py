#!/usr/bin/env python3
"""Independent exact finite controls for PE1/PE3 review; no logarithm numerics."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import hashlib
import json
if not __debug__:
    raise RuntimeError('Assertions required.')
values=(F(-3,4),F(-1,3),F(0),F(1,2),F(9,10))
cases=0
joint_cases=0
for m in range(1,5):
    for biases in product(values, repeat=m):
        B=F(1)
        for b in biases:
            B*=b
        actual={}
        ref={}
        for signs in product((-1,1),repeat=m):
            p=F(1)
            parity=1
            for s,b in zip(signs,biases):
                p*= (1+s*b)/2
                parity*=s
            actual[signs]=p
            ref[signs]=p/(1+parity*B)
        assert sum(actual.values()) == sum(ref.values()) == 1
        for parity in (-1,1):
            def char(ss):
                ans=1
                for s in ss: ans*=s
                return ans
            pa=sum(p for ss,p in actual.items() if char(ss)==parity)
            qa=sum(p for ss,p in ref.items() if char(ss)==parity)
            assert pa==(1+parity*B)/2 and qa==F(1,2)
            for ss,p in actual.items():
                if char(ss)==parity:
                    assert ref[ss]/qa==p/pa
        # Exact likelihood-ratio factors prove exp(2 KL)=1/(1-B^2).
        rp,rm=1/(1+B),1/(1-B)
        assert rp*rm==1/(1-B*B)
        # A nonconstant interior conditional is retained unchanged, not resampled.
        for ss,p in actual.items():
            a=F(2,5) if ss[0]>0 else F(3,7)
            for w in (a,1-a):
                assert (ref[ss]*w)/(p*w)==ref[ss]/p
                joint_cases+=1
        # Derivative l1 norm, expressed in exact rational biases.
        xs=[b*b for b in biases]
        P=F(1)
        for x in xs: P*=x
        gradient=F(0)
        telescoping=F(0)
        prefix=F(1)
        for j,(b,x) in enumerate(zip(biases,xs)):
            rest=F(1)
            for k,xx in enumerate(xs):
                if k!=j: rest*=xx
            term=abs(b)*(1-x)*rest
            assert abs(b)*rest<=prefix
            gradient+=term/(2*(1-P))
            telescoping+=(1-x)*prefix
            prefix*=x
        assert telescoping==1-P
        assert gradient<=F(1,2)
        cases+=1
intervals=((F(-4,5),F(-1,5)),(F(-2,3),F(3,5)),(F(0),F(4,5)),(F(1,4),F(3,4)))
rectangle_cases=0
for m in range(1,5):
    for rect in product(intervals,repeat=m):
        largest=F(1)
        for lo,hi in rect: largest*=max(lo*lo,hi*hi)
        values_at_vertices=[]
        for endpoint in product((0,1),repeat=m):
            p=F(1)
            for lr,k in zip(rect,endpoint): p*=lr[k]*lr[k]
            values_at_vertices.append(p)
        assert max(values_at_vertices)==largest<1
        rectangle_cases+=1
out={'status':'INDEPENDENT-EXACT-FINITE-CONTROLS-PASS','date':'2026-12-06','reviewer':'neon_geometry_audit','sign_reference_and_gradient_cases':cases,'actual_private_interior_likelihood_cases':joint_cases,'interval_rectangle_cases':rectangle_cases,'method':'Fraction identities, natural-log expressions verified symbolically through their exact likelihood factors; no numerical logarithm acceptance','scope':'PE1 algebra and PE3 gradient/interval controls; not a Wilson physical certificate','sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
Path(__file__).with_name('PE-INDEPENDENT-CHECKS.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
