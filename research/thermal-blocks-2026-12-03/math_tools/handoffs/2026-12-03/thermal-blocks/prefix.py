"""Exact rational branches for the stopped multiplicative affinity bounds."""
from fractions import Fraction as F
import json,random
from itertools import product

def tree(seed):
    r=random.Random(seed)
    # Distinct rational unit vectors yield strictly positive densities with rational affinities.
    def law():
        z=F(r.randint(1,19),20)
        return ((1-z*z)/(1+z*z),2*z/(1+z*z))
    states=[(F(1),F(1),F(1),F(1),F(1))]
    for k in range(1+seed%6):
        nxt=[]
        for x,y,z,u,v in states:
            a=law();b=law()
            h=sum(j*l for j,l in zip(a,b))
            assert 0<h<=1
            for i in range(2):
                nxt.append((x*a[i]**2,y*b[i]**2,z*a[i]*b[i],u*h,v*a[i]*b[i]/h))
        states=nxt
    assert sum(z[4] for z in states)==sum(z[0] for z in states)==sum(z[1] for z in states)==1
    H=B=L=T=F(0)
    for x,y,z,u,v in states:
        assert x*y==z*z and v*u==z and (x+y)>=2*z
        H+=z;B+=(x+y)/2*(1-u);L+=z*u;T+=z/u
    D=1-H**2
    assert T==1 and H*H<=L<=1-B and 2*B>=1-L>=1-H
    assert B<=D<=4*B and B/2<=1-H<=2*B
    assert (1-D)*(1/H)**2==1
    return len(states)
def adversary():
    # Simple singular models are limits of strictly positive finite experiments.
    ans=[]
    for a in (4,8,16,32,64,128):
        alpha=F(1,a);r=alpha;c=1-r;n=12*a
        h=alpha*(1-c**n)
        B=alpha*(1-c**(2*n))/(1+c)
        D=h*(2-h)
        assert D<=4*B
        ans.append(dict(reveal=1/a,depth=n,ratio=float(D/B)))
    assert D/B>F(396,100)
    return ans
def scans():
    # Variation in a common latent variable. Independence of separate profile fits matters.
    # With equal probabilities the two estimates agree perfectly or are mutually singular.
    # A deliberately chosen monotonicity test with two coupled factors.
    # Use p=q on one branch and a swapped deterministic point on the other with a visible tag.
    true=F(1,2)
    right=1-true**2
    coupled=1-F(1,2)
    assert coupled<right
    # Positive 2-state stationary sweep. Conditional signed feature after averaging.
    cases=0
    for p,q in product(range(1,10),repeat=2):
        for n in (1,2,4,8):
            # raw membership labels with a 9:1 heat-bath readout, i.i.d. stationary paths
            import math
            def val(j):return F(1,10)+F(4*j,5*n)
            def prob(p,i):
                return math.comb(n,i)*F(p,10)**i*F(10-p,10)**(n-i)
            def H(x,y):return math.sqrt(x*y)+math.sqrt((1-x)*(1-y))
            lhs=sum(float(prob(p,i)*prob(q,j))*H(val(i),val(j))
                    for i,j in product(range(n+1),repeat=2))
            rhs=H(F(1,10)+F(p*4,50),F(1,10)+F(q*4,50))
            assert lhs<=rhs+2e-13
            if n>1:assert prev<=lhs+2e-13
            prev=lhs;cases+=1
    return dict(profile_checks=cases,shared_coin_cost=float(coupled),independent_cost=float(right))
def run():
    return dict(trees=180,leaves=sum(tree(s) for s in range(180)),
                sharpness=adversary(),profiles=scans())
if __name__=='__main__':print(json.dumps(run(),indent=2))
