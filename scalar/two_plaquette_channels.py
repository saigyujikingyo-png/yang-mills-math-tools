"""Independent finite controls for the two-square shared-edge identities.

Exact rational projection/moment checks and separate direct Haar quadrature.
No Wilson production simulation, interval certificate, or mass-gap claim.
"""
from fractions import Fraction as F
import json
import math

import numpy as np
import sympy as sp
from scipy.special import ive


def qmul(a,b):
    return (
        a[0]*b[0]-sum(a[i]*b[i] for i in (1,2,3)),
        a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
        a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1],
        a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0],
    )


def qinv(a):
    return (a[0],-a[1],-a[2],-a[3])


def exact_shared_projection():
    unit = [
        (F(1),F(0),F(0),F(0)),
        (F(0),F(1),F(0),F(0)),
        (F(3,5),F(4,5),F(0),F(0)),
        (F(1,3),F(2,3),F(2,3),F(0)),
        (F(-1,2),F(1,2),F(1,2),F(1,2)),
        (F(3,5),F(0),F(0),F(4,5)),
    ]
    points = [tuple(F(sign if i==k else 0) for i in range(4))
              for k in range(4) for sign in (-1,1)]
    count = 0
    for a in unit:
        for b in unit:
            projected = sum(qmul(a,qinv(c))[0]*qmul(c,qinv(b))[0]
                            for c in points)/8
            target = qmul(a,qinv(b))[0]/4
            if projected != target:
                raise RuntimeError((a,b,projected,target))
            count += 1
    aa = sp.symbols("a0:4")
    bb = sp.symbols("b0:4")
    symbolic_projection = sum(qmul(aa,qinv(c))[0]*qmul(c,qinv(bb))[0]
                              for c in points)/8
    symbolic_target = qmul(aa,qinv(bb))[0]/4
    if sp.expand(symbolic_projection-symbolic_target) != 0:
        raise RuntimeError("general shared-edge polynomial identity failed")
    return {"symbolic_identity_for_arbitrary_A_B":True,
            "rational_quaternion_pairs":count,
            "cubature":"8 signed coordinate vectors, exact for quadratic C dependence",
            "identity":"P_shared_spin0(h1*h2)=hout/4"}


a,b,d = sp.symbols("a b d",real=True)


def sphere_moment(power):
    if power%2:
        return sp.Integer(0)
    k=power//2
    return sp.Rational(sp.catalan(k),4**k)


def exact_haar(expr):
    # Given a,b, d=vec(H1).vec(H2) is sqrt(1-a^2)*sqrt(1-b^2)*s,
    # with s uniform on [-1,1]. Integrate d then independent S^3 coordinates.
    reduced=0
    for (pa,pb,pd),coefficient in sp.Poly(sp.expand(expr),a,b,d).terms():
        if pd%2:
            continue
        reduced += coefficient*a**pa*b**pb*(1-a*a)**(pd//2)*(1-b*b)**(pd//2)/(pd+1)
    answer=0
    for (pa,pb),coefficient in sp.Poly(sp.expand(reduced),a,b).terms():
        answer += coefficient*sphere_moment(pa)*sphere_moment(pb)
    return sp.simplify(answer)


def exact_basis_checks():
    c=a*b-d
    e0=2*c
    e1=2/sp.sqrt(3)*(4*a*b-c)
    checks={
        "norm_e0_squared":(exact_haar(e0**2),sp.Integer(1)),
        "norm_e1_squared":(exact_haar(e1**2),sp.Integer(1)),
        "inner_e0_e1":(exact_haar(e0*e1),sp.Integer(0)),
        "linear_magnetic_mixing":(exact_haar(e0*e1*(a+b)),sp.Integer(0)),
        "quadratic_magnetic_mixing":(exact_haar(e0*e1*(a+b)**2/2),1/(4*sp.sqrt(3))),
    }
    for name,(actual,expected) in checks.items():
        if sp.simplify(actual-expected)!=0:
            raise RuntimeError((name,actual,expected))
    return {name:str(actual) for name,(actual,_) in checks.items()}


def direct_magnetic_block(lam,n):
    # Gauss-Chebyshev second kind, normalized S^3 coordinate Haar measure.
    angle=np.arange(1,n+1)*np.pi/(n+1)
    nodes=np.cos(angle)
    weights=2/(n+1)*np.sin(angle)**2
    aa=nodes[:,None]
    bb=nodes[None,:]
    ww=weights[:,None]*weights[None,:]*np.exp(lam*(aa+bb-2))
    result=np.zeros((2,2))
    for s in (-1/math.sqrt(3),1/math.sqrt(3)):
        dd=np.sqrt(1-aa*aa)*np.sqrt(1-bb*bb)*s
        cc=aa*bb-dd
        ee=[2*cc,2/math.sqrt(3)*(4*aa*bb-cc)]
        for i in range(2):
            for j in range(2):
                result[i,j]+=0.5*np.sum(ww*ee[i]*ee[j])
    return result


def closed_magnetic_block(lam):
    if lam==0:
        z,m=1.0,0.25
    else:
        z=2*ive(1,lam)/lam  # exp(-lambda)*Z4(lambda)
        m=1-3*ive(2,lam)/(lam*ive(1,lam))
    return z*z*np.array([
        [4/3*(4*m*m-2*m+1),4/(3*math.sqrt(3))*(4*m-1)*(2*m+1)],
        [4/(3*math.sqrt(3))*(4*m-1)*(2*m+1),4/9*(28*m*m-2*m+1)],
    ])


def numerical_block_checks():
    rows=[]
    for lam in (0.0,0.1,1.0,2.299188,4.0,8.0,16.0):
        coarse=direct_magnetic_block(lam,40)
        fine=direct_magnetic_block(lam,72)
        formula=closed_magnetic_block(lam)
        residual=float(np.max(np.abs(fine-formula)))
        refinement=float(np.max(np.abs(fine-coarse)))
        if residual>2e-12 or refinement>2e-12:
            raise RuntimeError((lam,residual,refinement))
        if lam>0 and formula[0,1]<=0:
            raise RuntimeError(("nonpositive offdiagonal",lam,formula))
        rows.append({"lambda":lam,"scaled_offdiagonal":float(formula[0,1]),
                     "max_direct_formula_difference":residual,
                     "max_refinement_difference":refinement})
    return rows


def main():
    result={
        "scope":"exact rational/symbolic identities and floating-point quadrature diagnostics",
        "shared_projection":exact_shared_projection(),
        "orthonormal_basis_and_magnetic_series":exact_basis_checks(),
        "magnetic_2x2_block":numerical_block_checks(),
    }
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    main()
