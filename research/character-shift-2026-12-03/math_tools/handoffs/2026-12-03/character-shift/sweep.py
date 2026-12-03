"""Certified degree selection and finite-sweep diagnostics."""
from fractions import Fraction as F
from bounds import cheb,schedule,passes
from itertools import product
import json

def test():
    nodes=0
    for x in [F(i,80) for i in range(41)]:
        u,v=F(0),F(4,3)
        p,q=F(1),4*x-1
        for i in range(1,81):
            assert 1-(1-x)*v==q/cheb(i)
            assert abs(q)<=1
            a,b=F(2*cheb(i),cheb(i+1)),F(cheb(i-1),cheb(i+1))
            assert a<=F(6,17) and b<=F(1,17)
            assert (a+b)*F(12,5)+4*a<=F(12,5)
            u,v=v,a*((4*x-1)*v+4)-b*u
            p,q=q,2*(4*x-1)*q-p
            nodes+=1
    r=F(1,1089)**2*F(2,22869)**10/(48*(F(5,2)+F(3,44))**4)
    target=F('5.58e-101')
    assert schedule(r*r,target)==70
    assert not passes(r*r,F(1,cheb(70)),target) and passes(r*r,F(1,cheb(71)),target)
    # A=left sign X. The right sign Y has E[Y|X]=rho X, and K partially refreshes Y.
    # F=X-Y is odd under x,y exchange. b sets a chosen multiple of X.
    cases=0
    for rho,keep,c in product([F(j,10) for j in range(10)],[F(j,8) for j in range(9)],[F(j,4) for j in range(-4,6)]):
        weights={(x,y):F(1,4)*(1+rho*x*y) for x,y in product([-1,1],repeat=2)}
        ell=lambda x,y:(1-c)*x-y
        K=lambda x,y,u:keep*(y==u)+(1-keep)*(1+rho*x*u)/2
        cost=sum(w*ell(x,y)**2 for (x,y),w in weights.items())
        R=sum(w*ell(x,y)*(x-y) for (x,y),w in weights.items())
        D=2*(1-rho)
        E=sum(w*K(x,y,u)*K(x,y,v)*ell(x,u)*ell(x,v) for (x,y),w in weights.items() for u,v in product([-1,1],repeat=2))
        old=(1-c-rho)**2
        assert cost>=E==old+keep**2*(1-rho**2)>=old
        assert (R-(1-rho**2))**2<=D*old/2
        assert cost-old==1-rho**2
        # For (12) the interior minimum is r^2-1/2. At the endpoint prove by squaring.
        true=(1-rho**2)/D
        r2=R**2/(D*cost)
        e2=E/cost
        if r2*e2>=F(1,2):
            assert true>=r2-F(1,2)
        elif r2>e2/2 and e2<1:
            d=r2+e2/2-true*(1-e2)
            assert d<=0 or d*d<=2*r2*e2
        cases+=1
    return dict(recurrence_nodes=nodes,exact_sweep_cases=cases,local_conditional_degree=70,
                local_input=str(r),local_share=str(target))

if __name__=='__main__':print(json.dumps(test(),sort_keys=True))
