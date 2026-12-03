from fractions import Fraction as F
import json
import sympy as s
from pathlib import Path
x,q=s.symbols('x q', positive=True)
identities=[]
for K in range(6):
    R=2*K+1;y=x/q
    p=1+2*sum(s.chebyshevt(j,2*y-1) for j in range(1,K+1))
    ok=s.expand(1-(1-y)*p*p-(1+s.chebyshevt(R,2*y-1))/2)==0
    assert ok
    identities.append({'R':R,'exact_identity':ok})
z=F(3,4)/F(1,3);P=4*z-1
mass=1/(1+(z-1)*P*P)
assert mass==F(1,81)
assert F(11,4)**82/F(2)**128<F(1,20)
examples=[]
for off in [F(1,8),F(1,4)]:
    diag=F(1,2);rho=2*off/diag
    inverse_bottom=1/diag
    cs=[]
    for n in range(1,9):
        cs.append(off*off*inverse_bottom/diag)
        inverse_bottom=1/(diag-off*off*inverse_bottom)
    examples.append({'diagonal':str(diag),'off_diagonal':str(-off),'row_sum':str(rho),'uniform_lower':str((1-rho)*diag),'sequential_c2':[str(t) for t in cs]})
A=F(1,2);E=F(2,5);r=F(1,10);eta=F(1,10)
residual=E-eta-r*r/(A-eta)
assert residual>0
out={'chebyshev':identities,'sharp_mass':str(mass),'thin_tail_841_integer_bound':True,'jacobi':examples,'finite_core_schur_residual':str(residual),'scope':'Exact algebraic controls only; not Wilson dynamics verification.'}
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))

