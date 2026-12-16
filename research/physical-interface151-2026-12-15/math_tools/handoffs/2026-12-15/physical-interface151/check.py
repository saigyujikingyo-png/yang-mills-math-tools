"""Regression checks for IN, exact except for the tests identified as numerical."""
from fractions import Fraction as Q
from itertools import product
from random import Random
from math import exp, sqrt, log
from pathlib import Path
import re


def layer_tests():
    # Invert the dyadic shell recurrence with no loss from last to first.
    rng = Random(151776)
    tests = 0
    for n in range(1, 48):
        for c in (Q(1, 4), Q(19, 10), Q(7)):
            r = Q(1)
            forcing = []
            for j in range(n):
                r /= rng.randint(3, 23)
                forcing.append(r * (2*j + 3)**5)
            values = []
            for f in reversed(forcing):
                values.append(f + c*sum(values))
            assert sum(values) == sum((1+c)**j * f for j, f in enumerate(forcing))
            tests += 1
    # Endpoint inequality IN9 for sample heat traces. Distinct degeneracies.
    for box in range(1, 73):
        en = [0.] + [rng.random()**6*20 for _ in range(box)]
        def S(t):
            return log(sum(exp(-e*t) for e in en))
        s = box / 20
        pi = [exp(-e*s-S(s)) for e in en]
        dif = s * sum(p*e for p, e in zip(pi, en))
        assert dif <= 2*(S(s/2)-S(s)) + 1e-12
        for r in (s, 2*s, 51*s):
            cost = sum(p * (e*(r-s)+S(r)-S(s)) for p, e in zip(pi, en))
            assert cost >= -1e-12
            assert abs(cost - (S(r)-S(s)+(r/s-1)*dif)) < 2e-11
            assert cost <= (r/s-1)*dif+1e-12
            tests += 1
    print("IN9,17  layer recursions and thermal convexity", tests)


def good_seeds():
    # The true density ratio varies jointly with output and table, as in IN19.
    # Rows 0..6 have a single bad seed each in different places, row 7 has 16.
    seed = list(product(range(10), repeat=2))
    outs = range(8)
    p = [Q(k, sum(range(11, 18))+1) for k in range(11, 18)]
    p.append(1-sum(p))
    n = len(seed)
    bad = {t:{(3*t+1) % n} if t<7 else set(range(16)) for t in outs}
    ratio = {(t,j):Q(1,16) if j in bad[t] else Q(16*n-len(bad[t]), 16*(n-len(bad[t])))
             for t in outs for j in range(n)}
    assert all(sum(ratio[t,j] for j in range(n))==n for t in outs)
    g = lambda t,j: ratio[t,j]>=Q(1,4)
    kc = Q(1,16*4)
    omega = [t for t in outs if len(bad[t]) <= n*kc]
    assert omega==list(range(7))
    kl = sum(float(p[t]*f/n)*log(float(f)) for (t,j),f in ratio.items())
    h2 = sum(float(p[t]/n)*(sqrt(float(f))-1)**2 for (t,j),f in ratio.items())
    assert h2<=kl and sum(p[t]*len(bad[t])/n for t in outs) <= 4*h2
    assert sum(p[t] for t in outs if t not in omega) <= 4*h2/float(kc)
    # Test arbitrary unequal endpoints, a two-colour path and both median orders.
    rng = Random(805110)
    y = [[rng.randrange(9) + (t+4)*3 for j in range(n)] for t in outs]
    med = [sorted(row)[n//2-1] for row in y]
    pred = [sum(ratio[t,j]*y[t][j]/n for j in range(n)) for t in outs]
    for t in omega:
        lhs=(Q(1,2)-kc)*(med[t]-pred[t])**2
        rhs=sum(ratio[t,j]*(y[t][j]-pred[t])**2/n for j in range(n))
        assert lhs<=4*rhs
    count = 0
    for t,u in product(omega, repeat=2):
        paid = kept = 0
        for j,k in product(range(n),repeat=2):
            mid = (k//10)*10+j%10
            path = [(t,j),(t,mid),(t,k),(u,k)]
            for (a,i),(b,h) in zip(path, path[1:]):
                if g(a,i) and g(b,h):
                    paid += (y[a][i]-y[b][h])**2
            sign = 1 if med[t] <= med[u] else -1
            event = sign*(y[t][j]-med[t])<=0 and sign*(y[u][k]-med[u])>=0
            if event and all(g(a,i) for a,i in path):
                kept+=1
            count += 1
        assert kept>=n*n*(Q(1,4)-4*kc)
        assert kept*(med[t]-med[u])**2<=3*paid
    # IN25 selects a single seed after summing the entire family of fees.
    scores = []
    for j in range(n):
        ok = [t for t in outs if g(t,j)]
        deletion = sum(p[t] for t in outs if t not in ok)
        approx = sum(p[t]*(y[t][j]-pred[t])**2 for t in ok)
        regions = 0
        for rad in (1,2,4,8):
            for r in range(rad):
                pts = [t for t in ok if t % rad==r]
                if not pts:
                    continue
                # Two possible conditional kernels, compared with a common anchor.
                a = 17+r
                charge = sum(p[t]*(y[t][j]-a)**2 for t in pts)
                z = sum(p[t] for t in pts)
                for flip in (0,1):
                    energy = sum(p[t]*p[u]*(y[t][j]-y[u][j])**2/(2*z)
                                 for t,u in product(pts,repeat=2)
                                 if not flip or (t+u)%2==1)
                    assert energy<=charge
                regions += rad*charge
        scores.append((deletion,approx,regions))
    budget=[4*sum(v)/n for v in zip(*scores)]
    found=[i for i,v in enumerate(scores) if all(s<=b for s,b in zip(v,budget))]
    assert len(found)>=n//4
    print("IN19–25 paired seed paths, common seed witnesses", count,len(found))


def retained_gap():
    # A strictly positive table on two bits with unequal coordinates rare.
    # K is the average of the two conditional heat baths. For centered signs
    # the eigenvalues of K are 1-e and e. On the other centered dimension K=0.
    # Restrict to equality. Both rejected and renormalized kernels are identity.
    states=list(product((0,1),repeat=2))
    tests=0
    for k in range(2,66):
        e=Q(1,2**k)
        p=[e/2 if a!=b else (1-e)/2 for a,b in states]
        K=[[sum(p[j] if s[r]==t[r] else 0 for r in (0,1))
             for j,t in enumerate(states)] for s in states]
        assert all(sum(row)==1 for row in K)
        for eig, vec in ((1-e, [1-a-b for a,b in states]),
                         (e, [a-b for a,b in states]),
                         (0, [Q(a!=b)-e for a,b in states])):
            assert [sum(k*x for k,x in zip(row,vec)) for row in K]==[eig*x for x in vec]
        assert K[0][3]==K[3][0]==0
        for i in (0,3):
            assert sum(K[i][j] for j in (1,2))==e
        # For 1/e steps the exact upper bound by exp(-1) follows
        # from log(1-e) <= -e. Check the finite lower-side denominator.
        assert 1/(1-e)>=1+e
        tests+=1
    print("IN26–27 strictly positive sharp deletion examples", tests)


def syntax():
    p=Path(__file__).with_name("README.md")
    doc=p.read_text()
    ids=[int(i) for i in re.findall(r"\\tag\{IN(\d+)\}",doc)]
    assert ids==list(range(1,1+len(ids))) and len(ids)>=27
    for a,b in (("\\(","\\)"),("\\[","\\]")):
        assert doc.count(a)==doc.count(b),(a,b)
    print("IN equation labels in order",len(ids))


if __name__=="__main__":
    layer_tests()
    good_seeds()
    retained_gap()
    syntax()
    print("No four-dimensional estimate inferred from numerical checks.")
