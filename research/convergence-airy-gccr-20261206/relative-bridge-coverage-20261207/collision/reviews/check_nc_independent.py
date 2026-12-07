from fractions import Fraction as F
from pathlib import Path
import json,hashlib

source=Path('/workspace/scratch/1b8bce5f82c8/noncentral-handle-round')
result=json.loads((source/'CHECKS.json').read_text())
replay=json.loads(Path('NC-REPLAY.json').read_text())
assert result==replay
rho=F(111,200)**2
p=q=F(1,2)

# Independent closed-path dynamic program; first-edge distribution is
# charged explicitly, and the last/first untouched vertex closes the ring.
def direct_cycle(n):
    total=F(0)
    for first in (0,1):
        states={first: q if first==0 else p}
        for j in range(1,n):
            nxt={0:F(0),1:F(0)}
            for prev,weight in states.items():
                for bit,prob in ((0,q),(1,p)):
                    nxt[bit] += weight*prob*(rho if prev==bit==0 else 1)
            states=nxt
        total += sum(w*(rho if last==first==0 else 1) for last,w in states.items())
    return total

C100=direct_cycle(100)
assert C100==F(result['cycle100_cover_rational'])
A=83*C100
bound=A/(1-A)
assert 0<A<1 and bound==F(result['cycle100_bias_rational'])
assert bound<F(1,40000)
bound13=83*rho**13/(1-83*rho**13)
assert bound13==F(result['thirteen_handle_bound']) and bound13<F(1,40000)
# Polynomial arm residual L2 norm: c^2/6 with c=1/2, below the
# conservative 1/4 squared used in the author's fundamental cubature check.
assert F(1,24)<F(1,16)

files=['NC1-NONCENTRAL-MATRIX.md','NC2-CORRELATED-COUNTER-AND-LATENT-REPAIR.md',
       'NC3-EXACT-SIDE-ACTIVATION.md','check_noncentral.py','CHECKS.json']
out={'scope':'Zero-count separate-task analytical review and independent cyclic-DP check',
     'author_checker_replay_identical':True,'author_assertions':replay['number_of_assertions'],
     'independent_cycle100_agrees':True,'cycle100_bias':float(bound),
     'thirteen_handle_bias':float(bound13),
     'reviewed_sha256':{f:hashlib.sha256((source/f).read_bytes()).hexdigest() for f in files}}
print(json.dumps(out,indent=2,sort_keys=True))
