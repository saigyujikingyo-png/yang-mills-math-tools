"""Finite-grid spectral checks, exact degree bounds, two-spin stress test and three-slice trial formulas."""
from math import sqrt, exp, log, log1p, erfc, factorial
from fractions import Fraction as Q
import json

def threshold(mu_left,mu_right,arm):
    """Unit-norm direction. mu = sqrt(beta) u(Y).(neighbor+Y) - offset."""
    p,q=(.5*erfc(-x/sqrt(2)) for x in [mu_left,mu_right])
    return arm*(p-q), .5*(p*(1-q)+q*(1-p))

def linear(beta,left,right,norm2,arm):
    """left/right = u(Y).X and u(Y).X'. Outputs a response and its quadratic cost."""
    return beta*arm*(left-right),beta**2*(left-right)**2/2+beta*norm2

def degree_bound(d,k,b_upper):
    # b=log(d)/2. Rational interval for b verified by log2 series in main.
    p=Q(1,1+d)
    return (2*p*(1-p)/(1-2*p))*sum((4*b_upper)**j/factorial(j) for j in range(1,k+1))

def two_state(d):
    # p=probability of a flip in a step, b=effective log coupling.
    b=.5*log(d)
    p=1/(1+d)
    eps=.5*erfc(sqrt(2*b))
    g=1-2*eps
    sign=(2*p*(1-p)*g)**2/(p*(2-p)+4*(1-p)**2*eps*(1-eps))
    true=2*p*(1-2*p)
    lin=b*(4*p*(1-p))**2/(1+b*4*p*(1-p))
    assert 0<lin<true*(1+1e-10) and 0<sign<true*(1+1e-10)
    return dict(power_of_two=d.bit_length()-1,linear_pct=float('%.10g'%(100*lin/true)),
                sign_pct=round(100*sign/true,9),
                scaled=round(4*d*exp(2*d*log1p(-2*p))*true,10))

def response_check():
    from scipy.integrate import quad
    from math import pi,cosh,tanh
    def normal(g):
        return quad(lambda x:exp(-x*x/2)*g(x)/sqrt(2*pi),-12,12,epsabs=1e-12)[0]
    for b in [.25,1,3,6]:
        p=1/(1+exp(2*b))
        r=1-2*p
        def resp(t):
            return sum(w*normal(lambda x:1/cosh(b+t*s+sqrt(t)*x)**4)
                       for s,w in [(1,1-p),(-1,p)])
        for t in [b/4,b/2,b]:
            num=quad(resp,0,t,epsabs=2e-12)[0]
            val=2*p*normal(lambda x:1-tanh(b-t+sqrt(t)*x))-4*p*p
            assert abs(num-val)<2e-11
            if t==b:
                assert abs(val-r*(1-r))<1e-12
        for kind in ['linear','threshold']:
            j,c=0.,0.
            for x,px in [(1,1-p),(-1,p)]:
                for y,py in [(1,1-p),(-1,p)]:
                    l,r1=(linear(b,x,y,1,x) if kind=='linear'
                          else threshold(sqrt(b)*(x+1),sqrt(b)*(y+1),x))
                    j+=px*py*l
                    c+=px*py*r1
            err=.5*erfc(sqrt(2*b))
            g=1-2*err
            exact=((2*p*(1-p)*g)**2/(1-(1-p)**2*g*g) if kind=='threshold'
                   else b*(4*p*(1-p))**2/(1+b*4*p*(1-p)))
            assert abs(j*j/c-exact)<1e-12
    return 12

def main():
    n=0
    for d in [1,2,3,4,8,16,64,128]:
        for i in range(65):
            x=Q(i,64)
            a=4*d*x**(2*d+1)*(1-x)
            b=2*d*x**(2*d)*(1-x*x)
            assert b-a==2*d*x**(2*d)*(1-x)**2
            assert a+(1-x**(2*d))**3/3<=1-x**(4*d)
            n+=1
    s=sum(2*Q(1,3)**(2*i+1)/(2*i+1) for i in range(16))
    top=Q(693148,10**6)
    assert Q(693147,10**6)<s<s+Q(9,4)*Q(1,3)**33/33<top
    poly={}
    for k in [8,16,32,64]:
        a=degree_bound(2**(6*k),k,3*k*top)
        poly[str(k)]=float('%.9g'%float(a))
    print(json.dumps(dict(grid=n,quadrature_checks=response_check(),
                          binary=[two_state(2**k) for k in [4,12,32,64,128,256]],
                          degree_cap_at_d_eq_2_pow_6k=poly),indent=2))
if __name__=='__main__':
    main()
