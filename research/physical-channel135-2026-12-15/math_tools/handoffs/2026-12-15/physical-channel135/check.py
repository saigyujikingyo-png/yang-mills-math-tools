"""Finite checks for CH2--5, CH7--9, CH11--17. Python standard library only."""
import math
from fractions import Fraction as F
from itertools import product
from random import Random
from collections import defaultdict
from pathlib import Path
import re


def sphere_rule(j):
    # Integrate all surviving Hopf monomials both by Gauss and by moments.
    n = 4*j+1
    radial = []
    for k in range(1,n+1):
        x = math.cos(math.pi*(k-.25)/(n+.5))
        for _ in range(12):
            p, q = 1., x
            for t in range(2,n+1):
                p, q = q, ((2*t-1)*x*q-(t-1)*p)/t
            deriv = n*(p-x*q)/(1-x*x)
            step = q/deriv
            x -= step
            if abs(step) < 1e-16:
                break
        radial.append(((1+x)/2,1/((1-x*x)*deriv**2)))
    b = 16*j+1
    angles = [(math.cos(2*math.pi*i/b), math.sin(2*math.pi*i/b)) for i in range(b)]
    return radial, angles


def kernel(j,x):
    s, a, b = 1+2*x, 1, x
    for _ in range(2,j+1):
        a,b = b, 2*x*b-a
        s += 2*b
    return s**8


def moment(l):
    if l % 2:
        return F(0)
    return F(math.comb(l,l//2),4**(l//2)*(l//2+1))


def normalization(j):
    # Polynomial arithmetic at integer coefficients, compared with quadrature.
    def add(x,y):
        p=x+[0]*max(0,len(y)-len(x))
        for k,v in enumerate(y):
            p[k]+=v
        return p
    def mul(x,y):
        p=[0]*(len(x)+len(y)-1)
        for i,a in enumerate(x):
            for k,b in enumerate(y):
                p[i+k]+=a*b
        return p
    a,b,p=[1],[0,1],[1,2]
    for _ in range(2,j+1):
        a,b=b,add([0]+[2*x for x in b],[-x for x in a])
        p=add(p,[2*x for x in b])
    for _ in range(3):
        p=mul(p,p)
    def mu(p):
        return sum(a*moment(k) for k,a in enumerate(p))
    return mu(p),mu(mul(p,p)),mu(mul([1,-2,1],p))


def audit_cubature():
    rnd=Random(71)
    worst=0
    count=0
    for j in [1,2,3,4]:
        radial,azimuth=sphere_rule(j)
        b=len(azimuth)
        first,second,fourth=normalization(j)
        assert fourth*j**4<first*100
        for i in range(8*j+1):
            for k in range(8*j-i+1):
                value=math.fsum(c*p**i*(1-p)**k for p,c in radial)
                exact=F(1,(i+k+1)*math.comb(i+k,i))
                worst=max(worst,abs(value/exact-1))
                count+=1
        for i in range(b):
            for k in range(b-i):
                value=math.fsum(c**i*s**k for c,s in azimuth)/b
                exact=0.
                if i%2==k%2==0:
                    a,d=i//2,k//2
                    exact=float(F(math.comb(2*a,a)*math.comb(2*d,d),
                                  4**(a+d)*math.comb(a+d,d)))
                worst=max(worst,abs(value-exact))
                count+=1
        for _ in range(4):
            v=[rnd.gauss(0,1) for k in range(4)]
            x,y,z,w=[i/math.hypot(*v) for i in v]
            data=[]
            for p,f in radial:
                left=[math.sqrt(p)*(x*c+y*s) for c,s in azimuth]
                right=[math.sqrt(1-p)*(z*c+w*s) for c,s in azimuth]
                data += [(f/b**2,kernel(j,a+d)) for a,d in product(left,right)]
            for h,exact in [(1,first),(2,second)]:
                value=math.fsum(t*k**h for t,k in data)
                worst=max(worst,abs(value/exact-1))
                count+=1
    assert worst<1e-11
    print("CH2--3 Hopf moments and two independent Dirichlet integrals",count,"max error %.3g"%worst)


def conditional_tv():
    # On a binary sphere a symmetric flip plays the role of the averaged noise.
    count=0
    for n in range(1,11):
        for p in [F(1,3),F(1,5),F(3,4)]:
            for s in [F(1,4),F(1,10),F(1,20)]:
                q=p+s*s*(1-2*p)
                tv=sum(math.comb(n,k)*abs(p**k*(1-p)**(n-k)-q**k*(1-q)**(n-k))
                       for k in range(n+1))/2
                assert tv*tv<=n*(q-p)**2/(p*(1-p))
                count+=1
    print("CH5 product TV bounds",count)


def group_checks():
    count=0
    tables=0
    # Random code with iid uniform binary rows and BSC observations,
    # followed by a second random encoder, or a fixed one.
    for s,q in [(4,2),(6,2),(6,3),(8,4),(9,3)]:
        for noise in [F(1,5),F(2,5)]:
            for r in [F(1,8),F(0),F(1,2)]:
                entries=[(x,y) for x,y in product([0,1],repeat=2)]
                joint={(v,x,t):F(1,2)*(noise if v!=x else 1-noise)*
                       (r if x!=t else 1-r) for v,x,t in product([0,1],repeat=3)}
                p={(v,t):sum(2*joint[v,x,t] for x in range(2)) for v,t in entries}
                # CH12: square of the mean affinity is bounded by the mean pair affinity.
                b=math.fsum(float(a)*math.sqrt(float(p[v,t]/(noise if v!=x else 1-noise)))
                            for (v,x,t),a in joint.items())
                d=math.fsum(.5*math.fsum(float(r if x!=t else 1-r)*
                          math.sqrt(float(2*(noise if v!=x else 1-noise))) for x in range(2))**2
                          for v,t in entries)/2
                assert b*b<=d+2e-15<=1+3e-15
                # Exact row and group MAP success using exchangeable rows.
                row=group=left=right=F(0)
                for rows in product([0,1],repeat=s):
                    for t in range(2):
                        a=[p[v,t] for v in rows]
                        total=sum(a)
                        mass=total/F(s*2**s)
                        weights=[x/total for x in a]
                        z=[sum(weights[k::q]) for k in range(q)]
                        row+=mass*max(weights)
                        group+=mass*max(z)
                        left+=mass*sum((x-F(1,q))**2 for x in z)
                        right+=mass*(sum(x*x for x in weights)-F(1,s))*(s-F(s,q))/(s-1)
                        count+=1
                assert left==right<=row
                assert (group-F(1,q))**2<=row
                for u in [F(1,4),F(1,2),F(1),F(2),F(3)]:
                    high=sum(k for (v,x,t),k in joint.items() if 2*p[v,t]>=u)
                    assert row<=high+u/s
                tables+=1
    print("CH12--17 random row groups",tables,"weighted observations",count)

def label_checks():
    # Aggregate all variables except the two readouts and a simulated guess.
    n=0
    for cut in [F(1,4),F(1,2),F(2,3)]:
        for keep in product((0,1),repeat=2):
            joint=defaultdict(F)
            for row in product([0,1],repeat=10):
                w,a,b,c,d,e,f,g,h,i=row
                x=a^w
                y=b^w
                label=x^y^c
                t0,t1=x^(d&e),y^(f&g)
                # Second channel uses only the two observed symbols and an outside bit.
                guess=t0^t1^(h&i)
                given=(w,x if keep[0] else t0,y if keep[1] else t1)
                prob=F(3 if a==b else 1,4)*F(1 if c else 2,3)/256
                joint[given,guess,label]+=prob
            assert sum(joint.values())==1
            prob=F(0)
            for v in product([0,1],repeat=3):
                cells=[[joint[v,a,b] for a in range(2)] for b in range(2)]
                assert cells[0][0]*cells[1][1]==cells[0][1]*cells[1][0]
                mass=sum(map(sum,cells))
                for j in range(2):
                    if sum(cells[j])<=cut*mass:
                        prob+=cells[j][j]
                n+=1
            assert prob<=cut
    print("CH8 mixed observations",n)


def sources():
    s=Path(__file__).with_name('README.md').read_text()
    assert re.findall(r'\\tag\{CH(\d+)\}',s)==list(map(str,range(1,18)))
    for name in re.findall(r'\]\(([^)]*\.md)\)',s):
        assert (Path(__file__).parent/name).exists(), name


if __name__=="__main__":
    sources()
    audit_cubature()
    conditional_tv()
    label_checks()
    group_checks()
