"""AX4 finite-box scalar checker and AX6--9 controls. Python standard library.
Use exact upper/lower inputs per RECTANGLE.md, see README. No sample certification.
"""
from fractions import Fraction as F
from math import isqrt
from itertools import product
import json
import sys


def check(p, msg):
    if not p:
        raise ArithmeticError(msg)


def number(x):
    if type(x) not in (int, F, str):
        raise ValueError("use exact rational inputs")
    return F(x)


def up_sqrt(x, bits=144):
    u = number(x) * (1 << (2*bits))
    if u < 0:
        raise ValueError("negative square")
    i = isqrt(u.numerator // u.denominator)
    return F(i + int(i*i < u), 1 << bits)


def bound(S_lower, Ax_lower, C_upper, eps_upper, rank, H0_upper=None,
          dominated=False):
    """Upper bound on K given the true-law geometric and QA assumptions.
    dominated requires an independent proof of |Q_sigma| <= M_sigma everywhere.
    Missing the threshold is inconclusive. H0 is joint, never a product of means.
    """
    S,A,C,e = map(number,(S_lower,Ax_lower,C_upper,eps_upper))
    if not (0 <= S <= 1 and 0 < A <= 1 and C >= 1 and 0 <= e <= 1):
        raise ValueError("input interval")
    if type(rank) is not int or rank < 1 or type(dominated) is not bool:
        raise ValueError("rank or domination")
    H = number(H0_upper) if H0_upper is not None else None
    if (H is None and not dominated) or (H is not None and H < 0):
        raise ValueError("need joint H0 upper bound or pointwise domination")
    z = max(F(0),1-up_sqrt((1-S)/A))
    delta = z**4-e
    if delta <= 0:
        return {"status":"INCONCLUSIVE","delta_lower":delta}
    candidates = []
    if dominated:
        candidates.append(C*rank**4/delta**3)
    if H is not None:
        candidates.append(256*C*rank**4*H/(27*A*delta**4))
    result = min(candidates)
    if result < 1:
        raise ValueError("inconsistent hypotheses or input bounds: K >= 1")
    return {"status":"CONDITIONAL_BOUND","delta_lower":delta,"K_upper":result}


def strong():
    n,T = 128,64
    beta = F(1,14)
    alpha = 9*beta
    m = 3*(4*n+2)*(8*n)*(32*n)
    def osc(a):
        return 36*F(22,7)*beta*m*alpha**(a*n-2)
    eps = 3*T*n*(8*n)*(32*n)*alpha**(n-2)
    check(osc(1)<F(348,10**16) and osc(2)<F(954,10**41), "rectangle")
    check(eps < F(685,10**16), "joint QA2")
    k = bound(1-2*osc(1),1-osc(2),1,eps,1,dominated=True)["K_upper"]
    check(1 <= k < F(1000004,1000000), "strong coupling")
    # q solves q^2-16q+1 = 0, decreasing polynomial on [0,1].
    q = F(6275,100000)
    check(q*q-16*q+1 < 0, "small root")
    print("AX6--8 PASS | beta=1/14 n=128 T=64 | K < 1.000004 | q < 0.06275")


def matmul(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def frame():
    # Simultaneous spectral basis checks every term of the reflected HS cost.
    count = 0
    for t,w,a,lam in product((12,20),(2,4),(1,2),(F(1,3),F(3,4),F(99,100))):
        if a >= w:
            continue
        def Z(m):
            return 1+lam**m
        A = Z(4*w)/Z(2*w)**2
        def D(n):
            return [[(1+(-1)**(i+j)*lam**n)/2 for j in range(2)] for i in range(2)]
        den = D(w)
        H = D(t-w)
        sum2 = sum(den[i][j]**2/Z(2*w) *
                   (Z(2*w)*H[i][j]/Z(t)/den[i][j])**2
                   for i,j in product(range(2),repeat=2))
        check(sum2 == Z(2*w)*Z(2*(t-w))/Z(t)**2 <= 1/A, "radon")
        for u in range(w-a,t-w-a+1):
            v = t-2*a-u
            def mixed(h,k):
                return sum(lam**(i*h+j*k)*F(1+2*i+j)**2
                           for i,j in product(range(2),repeat=2))
            check(mixed(u,v) <= mixed(w-a,w-a), "HS reflection")
            count += 1
    print("AX3--4 PASS |", count,"reflected spectral checks")


def processing():
    # Half-step positive 2x2 kernel with M*1=1. V may be copied or randomized.
    # Push a thinned sublaw with an intentionally mismatched first marginal.
    tests = 0
    for t,p,b,C in product((F(1,4),F(3,4),F(99,100)),(F(1,8),F(2,3),F(1)),
                            (F(1,9),F(1,3),F(1)),(F(1),F(3,2))):
        K = 1+t*t
        # Relative to two uniform marginals, physical density (1 +- t)^2/K.
        # B carries a noisy record of V. sigma_B is uniform.
        mass = excess = F(0)
        for h,i,j in product(range(2),repeat=3):
            obs = p if j==h else 1-p
            a = (1+(-1)**(i+j)*t)**2/(4*K)*obs
            v_given_h = obs
            l_given_h = F(2,3) if i==h else F(1,3)
            mass += min(a,b*l_given_h*v_given_h/2)
            if i==0:
                excess += max(F(0),obs/2-C/4)
        check(max(0,mass-excess)**3*K <= b*C,"tilt")
        tests += 1
    for S,A in [(F(1,3),F(2,3)),(F(0),F(1)),(F(1,4),F(1,3))]:
        check(bound(S,A,1,0,1,dominated=True)["status"] == "INCONCLUSIVE","edge")
    check(bound(1,1,1,0,1,dominated=True)["K_upper"] == 1,"perfect")
    check(bound(1,1,1,0,2,3)["K_upper"] == F(256*16*3,27),"mixed")
    check(bound(1,1,1,1,1,1)["status"] == "INCONCLUSIVE","zero delta")
    print("AX1--2 PASS |",tests,"tilted tables, endpoint and rejection controls")


def hidden():
    values = list(product((0,1),repeat=2))
    H = [[F((-1)**(a*d+b*c),4) for c,d in values] for a,b in values]
    check(matmul(H,H)==[[F(i==j,4) for j in range(4)] for i in range(4)],"sign")
    check(all(H[i][i]==F(1,4) for i in range(4)),"hold")
    # Given two public values, the conditional channel is a permutation plus
    # independent reset. Verify with finite stationary path weights.
    e = F(1,8)
    for i,j in product(range(4),repeat=2):
        a = (1-e)*(F(i==j,2)+F(1,8))
        b = e/4
        hidden_p = b/(a+b)
        B = [[(a*int((-1)**(s+t)==4*H[i][j])+b/2)/(a+b)
              for s in range(2)] for t in range(2)]
        check(all(sum(row)==1 for row in B),"mixture")
        R = matmul(B,B)
        check(R[0][1]==(1-(1-hidden_p)**2)/2,"permutation reset")
    print("AX9 PASS | 16 observed pairs, hidden spectrum and return law")


if __name__ == "__main__":
    if len(sys.argv)==1:
        processing()
        frame()
        strong()
        hidden()
    elif len(sys.argv)==2:
        with open(sys.argv[1], encoding="utf-8") as f:
            params=json.load(f,parse_float=F)
        print(json.dumps(bound(**params), default=str))
    else:
        raise SystemExit("usage: python3 -B ax_bound.py [input.json]")
