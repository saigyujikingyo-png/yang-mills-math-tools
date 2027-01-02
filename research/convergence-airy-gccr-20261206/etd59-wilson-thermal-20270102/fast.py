"""FA: compare every local block row with the adjacency polynomial."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product

sig = [0,1,3,3,2,1,2,0,0,2,1,2,3,3,1,0]


def move(x,d,k=1):
    return x[:d]+(x[d]+k,)+x[d+1:]


def active(e):
    x,d = e
    return sig[sum((i%2)*(8>>j) for j,i in enumerate(x))]!=d


def blocks(e):
    x,d = e
    for a in range(4):
        if a==d:
            continue
        for y in (x,move(x,a,-1)):
            yield frozenset(filter(active,[(y,d),(y,a),(move(y,d),a),(move(y,a),d)]))


def row(e):
    return set().union(*blocks(e))-{e}


def check(e):
    direct,indirect = Counter(),Counter()
    for b in blocks(e):
        assert len(b)==3 and e in b
        for i in b:
            (direct if i==e else indirect).update(row(i)-b)
    A = row(e)
    A2 = Counter(j for i in A for j in row(i))
    assert len(A)==12 and A2[e]==12
    assert direct==Counter({i:5 for i in A})
    assert indirect+Counter({e:12})+Counter(A)==A2
    assert sum(indirect.values())==120


if __name__=="__main__":
    rows = [(x,d) for x in product((0,1),repeat=4) for d in range(4) if active((x,d))]
    assert len(rows)==48
    for e in rows:
        check(e)
    print("FA: 48 infinite-cover rows, including two-step multiplicities.")
    for beta,cap,tilt,j in [(".300",".831","1.73",512),(".350",".993","1.11",3072),
                            (".352",".999","1.039",8192)]:
        b,a,z = map(Q,(beta,cap,tilt))
        r = 5*b
        w = b*b*r*r/96
        s = Q(1,4)+w*Q(".288676")/(1-w)
        C = b*r*s/(4+r*r/(6+r*r/8))+w*Q(".577351")/(1-w/2)
        assert 10*b*(1+b/4)*s/(1-C)<a
        d = (C+(1+C)*b/4)/2
        assert 0<d<Q(1,14)
        x = (z+1/z)/2
        p = a*(x+(12*x*x-11*x-1)/80)
        assert p<1 and z>1 and (1+Q(4,j))**5<z
        assert 144*b*(2*(j+2))**3*(j+2)**2/z**(j//4-2)/(1-p)<Q(1,10**6)
        print(f"beta<={beta}, even j>={j}: both exponents <1e-6")
