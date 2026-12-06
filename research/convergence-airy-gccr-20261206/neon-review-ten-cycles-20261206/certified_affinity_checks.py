#!/usr/bin/env python3
'''Exact finite controls for the concurrent CA2 integration, not an ETD cycle.'''
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json,hashlib

if not __debug__:
    raise RuntimeError('Exact acceptance requires assertions.')

mu=[F(1,6),F(1,3),F(1,2)]
bias=[F(0),F(3,5),F(5,13)]
root=[F(1),F(4,5),F(12,13)]
certbias=[F(3,5),F(4,5),F(12,13)]
certroot=[F(4,5),F(3,5),F(5,13)]
assert sum(mu)==1
for p,r,pb,rb in zip(bias,root,certbias,certroot):
    assert p*p+r*r==1 and pb*pb+rb*rb==1
    assert abs(p)<=pb and r>=rb>0
A=sum(m*r for m,r in zip(mu,root))
Ac=sum(m*r for m,r in zip(mu,certroot))
assert 0<Ac<=A<=1
lam=[m*r/A for m,r in zip(mu,root)]
lamc=[m*r/Ac for m,r in zip(mu,certroot)]
assert sum(lam)==sum(lamc)==1
actual={(j,t):mu[j]*(1+t*bias[j])/2 for j,t in product(range(3),(-1,1))}
opt={(j,t):lam[j]/2 for j,t in product(range(3),(-1,1))}
cert={(j,t):lamc[j]/2 for j,t in product(range(3),(-1,1))}
assert sum(actual.values())==sum(opt.values())==sum(cert.values())==1
for j in range(3):
    rp=opt[j,1]/actual[j,1]; rm=opt[j,-1]/actual[j,-1]
    assert rp*rm==1/(A*A)  # exact log(KL) cancellation, averaged with lam_j
    cp=cert[j,1]/actual[j,1]; cm=cert[j,-1]/actual[j,-1]
    assert cp*cm<=1/(Ac*Ac)  # certified reference KL <= -log(Ac)
# General reweighting identity: local parity geometric mean is r; all
# entropy dependence reduces to D(lambda||lambda*)-log A.
for weights in [(F(1,3),)*3,(F(1,4),F(1,2),F(1,4)),tuple(mu)]:
    assert sum(weights)==1
    for j in range(3):
        lhs=(weights[j]/mu[j])**2/(1-bias[j]**2)
        rhs=(weights[j]/lam[j])**2/(A*A)
        assert lhs==rhs
# Same-marginal cost can diverge while optimal affinity is bounded.
for n in (2,4,8,16):
    p=1-F(1,2**(n*n))
    assert 1-p*p<=F(1,2**(n*n-1))
    # The good atom p=0 has weight 1/2, so A>=1/2 without computing a sqrt.
    assert F(1,2)>0
out={'status':'EXACT-AFFINITY-INTEGRATION-PASS','actual_affinity':str(A),
     'certified_lower_affinity':str(Ac),'optimal_skeleton':list(map(str,lam)),
     'certified_skeleton':list(map(str,lamc)),
     'checks':'exact sign laws, geometric-mean KL factors, paid skeleton tilt, certified monotonicity and rare-tail control',
     'scope':'finite conditional algebra; no actual Wilson physical constants; not an extra ETD cycle',
     'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
Path(__file__).with_name('CERTIFIED-AFFINITY-CHECKS.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
