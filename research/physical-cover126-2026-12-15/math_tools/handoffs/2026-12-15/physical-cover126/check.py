"""Finite probability and original-geometry checks for CV1--CV25. No simulation."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, exp, isclose, log, sqrt
from pathlib import Path
from random import Random
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
RNG = Random(20261215126)


def row(size):
    p = [RNG.randrange(1, 90) for _ in range(size)]
    return [Q(x, sum(p)) for x in p]


def hell(p, q):
    return sqrt(sum((sqrt(a) - sqrt(b))**2 for a, b in zip(p, q)))


def dot(p, q):
    return sum(a*b for a, b in zip(p, q))


def mul(x, y):
    yt = list(zip(*y))
    return [[dot(r, s) for s in yt] for r in x]


def check_probabilities():
    rounds = 0
    for size in range(2, 7):
        for _ in range(56):
            p, q, l = [row(size) for _ in range(3)]
            t = [(sqrt(a)-sqrt(b))/(sqrt(a)+sqrt(b)) for a, b in zip(p, q)]
            d = hell(p, q)
            s = hell(l, p)
            assert abs(dot(p,t)-dot(q,t)-d*d)<1e-13
            assert abs(dot(l,t)-dot(p,t)) <= s*(2*d+s)+1e-14
            assert all(dot(z,[v*v for v in t])<=(d+e)**2+1e-14
                       for z,e in [(p,0),(l,s)])
            # Direct probability of a competitor likelihood overtaking a true row.
            if size == 2:
                for m in (1, 3, 7, 11):
                    err = Q(0)
                    for n in range(m+1):
                        a, b = (z[0]**n*z[1]**(m-n) for z in (p,q))
                        if b>=a:
                            err += comb(m,n)*a
                    assert float(err)<=(1-d*d/2)**m+1e-13
            rounds += 1
    print("CV8-9 likelihood and robust pair scores", rounds)


def check_centres():
    n = 0
    # Every finite set of outputs, including empty set and ties.
    for d in range(1, 8):
        sets = [set(j for j in range(d) if m>>j&1) for m in range(2**d)]
        for _ in range(10):
            k = d+4
            weights = [row(d) for i in range(3)]
            masses = [[sum(w[j] for j in a) for a in sets] for w in weights]
            centres = [sets[max(range(2**d), key=lambda j: m[j] if len(sets[j])<=2 else 0)]
                       for m in masses]
            uncovered = [j for j,a in enumerate(sets)
                         if len(a)<=2 and not any(a&c for c in centres)]
            for v in masses:
                assert all(v[j] <= Q(1,2) for j in uncovered)
                assert sum(v[j]**k for j in uncovered)<=Q(2**d,2**k)
            # The actual proof may choose any restricted class of ball sets.
            for j in range(2**d):
                a=sets[j]
                if not a:
                    continue
                for w in weights:
                    if sum(w[x] for x in a)>Q(1,2):
                        assert sum(w[x] for x in range(d) if x not in a)<Q(1,2)
                n+=1
    print("CV10 candidate output subsets",n)


def check_glue():
    n = 0
    for a,b,y in product(range(2,6),range(2,5),range(2,6)):
        raw = [row(a*y), row(b*y), row(a*y),row(y)]
        p, h, q, qq = (raw[i] for i in range(4))
        # Arbitrary transfers, even when posterior likelihoods do not agree.
        q = [v*Q(3,4) for v in q]
        qq = [v*Q(3,4) for v in qq]
        pq = [min(s,t) for s,t in zip(p,q)]
        tab = [[Q(0) for _ in range(b)] for _ in range(a)]
        for v in range(y):
            p0=pq[v*a:v*a+a]
            h0=h[v*b:v*b+b]
            mass=min(sum(p0),sum(h0),qq[v])
            for i,j in product(range(a),range(b)):
                tab[i][j]+=mass*p0[i]*h0[j]/(sum(p0)*sum(h0))
        assert all(sum(tab[i])<=min(sum(q[i::a]),sum(p[i::a])) for i in range(a))
        assert all(sum(tab[i][j] for i in range(a))<=sum(h[j::b]) for j in range(b))
        assert sum(map(sum,tab))==sum(min(sum(pq[v*a:v*a+a]),sum(h[v*b:v*b+b]),qq[v])
                                      for v in range(y))
        n+=1
    print("CV13 common mass with true row and column caps",n)


def check_gaps():
    n=0
    for t in (360,720,1440):
        for k in range(2,10):
            step=Q(t,12*k)
            intervals=[((2*j-1)*step,2*j*step) for j in range(1,k+1)]
            assert intervals[-1][1] < Q(t,5)
            # A positive margin remains before the auxiliary label.
            assert Q(t,4)+Q(5,4)<Q(t,3)
            for j in range(1,k):
                assert intervals[j][0]-intervals[j-1][1]==step
            for b in (Q(1,40),Q(1,4),Q(1,2)):
                g=Q(1,64)
                widths=[]
                for start,end in intervals:
                    v=start+g
                    while v+b+g<=end:
                        widths.append((v,v+b))
                        v+=b+g
                a=Q(t,4)+1
                tp=Q(t,3)+1
                slots=[(x+tp-a,y+tp-a) for x,y in widths]
                for j,(x,y) in enumerate(slots):
                    left=slots[j-1][1] if j else Q(1,4)
                    right=max(x+1,y)
                    assert x-left>=g and tp-right>=g
                    assert tp-right+left>=g
                    n+=1
    print("CV3, CV5 ordered two-band placements",n)


def check_matching():
    n=0
    for a,b in product(range(2,7),range(2,6)):
        r=row(b)
        q=[row(a) for _ in r]
        p=[sum(w*d[i] for w,d in zip(r,q)) for i in range(a)]
        acc=Q(0)
        for x,y in product(range(b),repeat=2):
            s,t=q[x],q[y]
            swap=Q(0)
            tv=Q(0)
            for i,j in product(range(a),repeat=2):
                u,v=s[i]*t[j],t[i]*s[j]
                swap+=u*v/(u+v)
                tv+=min(u,v)
                n+=1
            m=sum(min(u,v) for u,v in zip(s,t))
            assert swap<=tv<=m
            acc+=r[x]*r[y]*m
        m0=sum(r[i]*sum(min(u,v) for u,v in zip(p,q[i])) for i in range(b))
        assert acc<=m0
    print("CV25 two true endpoints, ordered middle tickets",n)

def check_renewal():
    n=0
    for q in (2,3,4,5,7):
        for p,u in product((2,4,8),(2,Q(5,4),Q(100,99))):
            def jump(power):
                return [Q(i==0,power)+(1-Q(1,power))/q for i in range(q)]
            def conv(a,b):
                return [sum(a[j]*b[(i-j)%q] for j in range(q)) for i in range(q)]
            # The observed increment adds under concatenation.
            assert conv(jump(p),jump(p))==jump(p*p)
            assert conv(jump(u),jump(u))==jump(u*u)
            nx=jump(p)
            nz=jump(u)
            prob={}
            for a,m,b,w1,w2 in product(range(q),repeat=5):
                v=nx[(m-a)%q]*nx[(b-m)%q]*nz[(w1-m+a)%q]*nz[(w2-b+m)%q]/q
                prob[a,m,b,w1,w2]=v
                assert v>0
                n+=1
            assert sum(prob.values())==1
            tv=Q(0)
            info=0.
            for a,b,x,y in product(range(q),repeat=4):
                vec=[prob[a,m,b,x,y] for m in range(q)]
                den=sum(vec)
                info+=sum(float(v)*log(float(v*q/den)) for v in vec)
            for x,y in product(range(q),repeat=2):
                v=[sum(prob[a,m,b,x,y] for a,b in product(range(q),repeat=2))
                   for m in range(q)]
                assert max(v)==min(v)
            for a,b in product(range(q),repeat=2):
                vec=[nx[(m-a)%q]*nx[(b-m)%q]/q for m in range(q)]
                tv+=sum(abs(v-sum(vec)/q) for v in vec)/2
            err=sum(v for (a,m,b,x,y),v in prob.items() if (a+x)%q!=m)
            assert err==(1-1/Q(u))*(1-Q(1,q))
            assert float(err)<=log(float(u))
            assert info>=(1-float(err))*log(q)-log(2)-1e-12
            assert info>=(1-log(float(u)))*log(q)-log(2)-1e-12
            assert tv<=Q(4,p)
    print("CV24 oriented increment semigroup entries",n)


def check_positive():
    n=0
    for size in range(2,6):
        # Two equal top sectors with rare symmetric reset and a fast intra-sector kernel.
        for r in range(1,5):
            q=2*size
            base=[[Q(1,q) for _ in range(q)] for _ in range(q)]
            cell=[[Q(int(i//size==j//size),size) for j in range(q)] for i in range(q)]
            def mat(power):
                return [[base[i][j]+(cell[i][j]-base[i][j])*Q(997,1000)**power
                         +(int(i==j)-cell[i][j])*Q(1,2)**power
                         for j in range(q)] for i in range(q)]
            S=mat(r)
            assert mul(S,mat(2))==mat(r+2)
            for _ in range(12):
                f=[Q(i<size) for i in range(q)]
                v=[Q(RNG.randint(-20,20),20) for _ in f]
                mean=dot(f,v)/size
                R=[[S[i][j]*v[j] for j in range(q)] for i in range(q)]
                a=dot(f,[dot(row,f) for row in R])/dot(f,[dot(row,f) for row in S])
                B=[[R[i][j]-a*S[i][j] for j in range(q)] for i in range(q)]
                b=[dot(row,f) for row in B]
                lhs=dot(b,[dot(row,b) for row in S])
                rhs=dot(f,[dot(row,f) for row in mul(mul(list(zip(*B)),S),B)])
                assert lhs==rhs
                assert lhs>=Q(997,1000)**r*dot(b,[dot(row,b) for row in cell])
                g=[fi*(vi-mean) for fi,vi in zip(f,v)]
                assert dot(g,[dot(row,g) for row in S])==dot(g,g)*Q(1,2)**r
                n+=1
    print("CV15, CV17 spectrum, centering and reflected bands",n)


def check_files():
    for folder in [HERE]+[HERE.parent/("physical-"+part+"126") for part in ("cone","glue","trace")]:
        for file in folder.glob("*.md"):
            content=file.read_text()
            for ref in re.findall(r"\]\(([^()#]+?\.md)(?:#[^)]*)?\)",content):
                if "://" not in ref:
                    assert (file.parent/ref).is_file(),(file.name,ref)
    tags=[int(x) for x in re.findall(r"\\tag\{CV([0-9]+)\}",(HERE/"README.md").read_text())]
    assert tags==list(range(1,len(tags)+1)) and len(tags)>=25,tags
    print("CV consecutive formulas",len(tags),"and relative document links")


def main():
    check_files()
    check_probabilities()
    check_centres()
    check_glue()
    check_gaps()
    check_matching()
    check_renewal()
    check_positive()
    for part in ("cone","glue","trace"):
        folder=HERE.parent/("physical-"+part+"126")
        print("running",folder.name,flush=True)
        subprocess.run([sys.executable,"-B","-I","check.py"],cwd=folder,check=True)
    print("CV126 finite controls passed. The Wilson dynamical hypothesis is not tested.")


if __name__=="__main__":
    main()
