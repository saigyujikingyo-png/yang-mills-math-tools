"""Fractional-Wick moment checks with singular signed Gram and exact resolvents."""
import sympy as s
from fractions import Fraction as F
from math import factorial,comb


def verify():
    x=s.Symbol('x')
    # Use exact rationals throughout including noninteger variances.
    def E(p,mu,v):
        p=s.Poly(p,x)
        return sum(p.nth(i)*sum(comb(i,2*a)*mu**(i-2*a)*v**a*
            s.Rational(factorial(2*a),2**a*factorial(a)) for a in range(i//2+1))
            for i in range(1+int(p.degree()))) if p!=0 else s.Integer(0)
    def invheat(p,v):
        return sum(s.diff(p,x,2*i)*(-v/2)**i/factorial(i)
                   for i in range(1+s.degree(p,x)//2))
    v=s.Rational(7,19)
    polys=[x**4-3*x**2+7*x,2*x**5-x**3+4*x-1]
    polys.append(3*polys[0]-2*polys[1])
    grams=[s.zeros(3) for _ in range(6)]
    means=[(s.Rational(-2,3),s.Rational(1,5)),(s.Rational(3,7),s.Rational(4,5))]
    for u,w in means:
        for j in range(6):
            t=s.Matrix([E(s.diff(p,x,j),u,v) for p in polys])
            grams[j]+=w*v**j/factorial(j)*(t*t.T)
    cases=0
    for tau in (s.Rational(1,11),s.Rational(2,5),s.Rational(3,4),s.Integer(1)):
        res=s.zeros(3)
        r=v*(1/tau-1)
        table=[invheat(p,r) for p in polys]
        for i,p in enumerate(table):
            assert s.expand(E(p,x,r)-polys[i])==0
            for j,q in enumerate(table):
                res[i,j]=sum(w*E(p*q,u,v/tau) for u,w in means)
        assert res==sum((g/tau**j for j,g in enumerate(grams)),s.zeros(3))
        assert res.rank()==2 and res*s.Matrix([-3,2,1])==s.zeros(3,1)
        assert (sum(grams,s.zeros(3))/tau**5-res).is_positive_semidefinite
        cases+=len(table)**2
    # Atomic modes. Half response, full Gram and one-quarter Schur ratio.
    ab=[]
    for q in (1,3,9,27,81):
        # exact rational per-segment factors for a discrete OU law, 1-step root x.
        x=F(100*q-1,100*q+1)
        step=(1-x)/(1-x*x)
        ab.append(round(float(step),10))
        assert step==1/(1+x)
    assert ab[-1]>.5 and ab[-1]<.5001
    return {'wick_entries':cases,'singular_gram_rank':2,'finite_half_ratios':ab}
