"""Finite probability-space audits. Every arithmetic comparison uses exact fractions."""
from fractions import Fraction as F
from itertools import product
import json

def strength():
    fine=F(383,2)
    def cost(b):return 40-98/(b+2)+min(16*b,48)+48+128/b+128/b**2
    for j in range(16,801):
        b=F(j,8)
        l=(b-F(3,2))/(b+2)
        assert 8*b*(1-2*l*(1-F(3,2)/b)+l*l)+16*l*l==40-98/(b+2)
        assert cost(b)<=fine
    assert cost(F(2))==fine
    x=8*32*(1-F(3,64))**2
    assert x>216
    return dict(uncorrected_first_at_32=str(x),upper=str(fine),sampled=785)
def conditional():
    n=0
    for w in product(range(1,4),repeat=4):
        p=[F(v,sum(w)) for v in w]
        dot=lambda a,b:sum(c*x*y for c,x,y in zip(p,a,b))
        sub=lambda a,b:[x-y for x,y in zip(a,b)]
        def proj(a,h):
            return [sum(p[j]*a[j] for j in range(4) if (i^j)&h==0)/sum(p[j] for j in range(4) if (i^j)&h==0) for i in range(4)]
        Q=lambda a:proj(a,1)
        R=lambda a:proj(a,2)
        for aa,bb in product([-1,0,2],repeat=2):
            g=[F(aa),F(aa),F(bb),F(bb)]
            h=sub(g,Q(g))
            d=dot(h,h)
            c=dot(R(h),R(h))
            u=dot(sub(h,R(h)),sub(h,R(h)))
            assert d==c+u==dot(g,R(h))
            loss=dot(g,g)-dot(R(Q(g)),R(Q(g)))
            assert loss==d+u and loss<=dot(g,g)-dot(proj(g,0),proj(g,0))
            if c:
                assert d*d==c*loss+u*u
                assert d*d/c==dot(g,g)-dot(proj(g,0),proj(g,0))
            n+=1
    return dict(cases=n,example=['9/25','369/625','1'])
def degree():
    # Exact Boolean ANOVA check of the counting step. Multiplication by an edge
    # character repeated an even number of times cancels on these sign variables.
    colors=[0,1,2,0,1,2]
    tests=0
    for powers in product(range(3),repeat=6):
        support={e for e,i in enumerate(powers) if i}
        if not support:continue
        s=len(support)
        kmax=max(sum(colors[i]==c for i in support) for c in range(3))
        active={e for e,i in enumerate(powers) if i%2}
        for bits in product(range(2),repeat=6):
            A={i for i,v in enumerate(bits) if v}
            if not A<=active: continue
            q=len(A)
            assert len(active-A)<=min(3*kmax-q,3*(s-q))
            tests+=1
    return tests
def recursion():
    # Noncommuting conditional projections, with four different local test families.
    prob=[F(i,36) for i in range(1,9)]
    dot=lambda a,b:sum(x*y*p for x,y,p in zip(a,b,prob))
    norm=lambda a:dot(a,a)
    def Q(a,k):
        return [(prob[i]*a[i]+prob[i^k]*a[i^k])/(prob[i]+prob[i^k]) for i in range(8)]
    sub=lambda a,b:[x-y for x,y in zip(a,b)]
    add=lambda a,b:[x+y for x,y in zip(a,b)]
    n=0
    for steps in product([1,2,4],repeat=4):
        v=[F((7*i+2)%5) for i in range(8)]
        y=v
        S=[]
        pay=F(0)
        for k,h in enumerate(steps):
            a=[F((i*k+i*i+2*h)%13,7) for i in range(8)]
            s=sub(a,Q(a,h))
            S.append(s)
            pay+=2*dot(y,s)-norm(s)
            y=Q(y,h)
        t=[F(0)]*8
        gain=F(0)
        for h,s in reversed(list(zip(steps,S))):
            a=Q(t,h)
            gain+=norm(sub(t,a))
            t=add(s,a)
        assert gain>=0 and pay+gain==2*dot(v,t)-norm(t)
        assert pay+gain<=norm(v)-dot(v,[F(1)]*8)**2
        n+=1
    return n
if __name__=='__main__':
    print(json.dumps(dict(radial=strength(),updates=conditional(),color_count=degree(),signed_recursion=recursion()),indent=2))
