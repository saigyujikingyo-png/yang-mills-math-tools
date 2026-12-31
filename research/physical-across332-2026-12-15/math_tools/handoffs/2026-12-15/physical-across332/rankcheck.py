"""Exact finite checks for local lifts, Fourier aliasing and interval inertia."""
from fractions import Fraction as F
from math import comb, prod, lcm, factorial
from itertools import product
from collections import Counter
from random import Random


def add(p, q, a=1):
    return [(p[j] if j < len(p) else 0) + a*(q[j] if j < len(q) else 0)
            for j in range(max(len(p), len(q)))]


def mul(p, q):
    f = [0] * (len(p)+len(q)-1)
    for j, x in enumerate(p):
        for k, y in enumerate(q):
            f[j+k] += x*y
    return f


def cosine(n):
    ans = [[1], [0, 1]]
    while len(ans) <= n:
        ans.append(add(mul([0, 2], ans[-1]), ans[-2], -1))
    return ans[:n+1]


def evaluate(p, x):
    val = 0
    for c in reversed(p):
        val = c+x*val
    return val


def inertia(matrix, margin=F(0)):
    """Return (strictly above margin, equal to margin, below margin) by exact congruence."""
    a = [[F(c) - (i == j)*margin for j, c in enumerate(row)]
         for i, row in enumerate(matrix)]
    assert all(len(row) == len(a) for row in a)
    assert all(x == y for row, col in zip(a, zip(*a)) for x, y in zip(row, col))
    plus = minus = 0
    while a:
        k = next((i for i, row in enumerate(a) if row[i]), None)
        if k is None:
            pair = next(((i, j) for i, row in enumerate(a)
                         for j, c in enumerate(row) if c), None)
            if pair is None:
                return plus, len(a), minus
            i, j = pair
            for col in range(len(a)):
                a[i][col] += a[j][col]
            for row in a:
                row[i] += row[j]
            k = i
        lead = a[k][k]
        assert lead
        plus += int(lead > 0)
        minus += int(lead < 0)
        rest = [i for i in range(len(a)) if i != k]
        a = [[a[i][j] - a[i][k]*a[k][j]/lead for j in rest] for i in rest]
    return plus, 0, minus


def heat(nodes, t):
    return sum((weight*x**t for x, weight in nodes), start=F(0))



def gate(m):
    h = 3*m//2
    p = [0]*(h+1)
    for j in range(m, h+1):
        for k in range(h-j+1):
            p[j+k] += comb(h, j)*comb(h-j, k)*(-1)**k
    assert p[:m] == [0]*m
    assert sum(map(abs, p)) <= 3**h
    return p


def as_matrix(rows, lo, hi, n, m, noise):
    c = cosine(n)
    weight = mul(mul(gate(m), gate(m)), [-lo*hi, lo+hi, -1])
    mats = [[mul(weight, mul(r, v)) for v in c] for r in c]
    cost = max(sum(map(abs, p)) for mat in mats for p in mat)
    assert all(not any(p[:2*m]) and len(p) <= 3*m+2*n+3 for mat in mats for p in mat)
    powers = {j:heat(rows, j) for j in range(2*m, 3*m+2*n+3)}
    def assemble(err):
        return [[sum(a*(powers[j]+err*(-1)**j) for j, a in enumerate(p) if a)
                 for p in mat] for mat in mats]
    g = assemble(0)
    v = {x:[evaluate(r, x) for r in c] for x, _ in rows}
    w = {x:evaluate(gate(m), x)**2*(x-lo)*(hi-x) for x, _ in rows}
    assert g == [[sum(count*w[x]*v[x][i]*v[x][j] for x, count in rows)
                  for j in range(n+1)] for i in range(n+1)]
    cnt = len({x for x,z in rows if z > 0 and lo < x < hi})
    true = inertia(g)[0]
    assert inertia(assemble(noise), (n+1)*cost*noise)[0] <= true <= cnt
    if len({x for x,z in rows if z and w[x]}) <= n+1:
        assert true == cnt
    return true


def ranks():
    rng = Random(357)
    checks = Counter()
    assert inertia([[0,3],[3,0]]) == (1,0,1)
    assert inertia([[0,0],[0,0]]) == (0,2,0)
    for n in range(1,6):
        for m in [1,2,3,7]:
            for i in range(26):
                rows = [(F(rng.randrange(1,14), 14), rng.randrange(1,100))
                        for _ in range(i%9)]
                rows += [(F(4,14), 10**31), (F(10,14), 10**29)]
                if i%3:
                    rows += [(F(5,14), 1), (F(5,14)+F(1,10**(3+i%8)), 2)]
                checks['forms'] += 1
                checks['positive'] += as_matrix(rows, F(4,14), F(10,14), n,m,
                                                 F(1,10**(5+i%12)))
    assert checks['positive'] > 10
    return checks


def character4(k):
    return [(1,0),(0,1),(-1,0),(0,-1)][k % 4]


def alias():
    # (k, h1, h2, x, multiplicity), energy decreasing as x increases.
    rows = [(i, j, k, F((i+2*j+3*k)%9+1, 10), 1+(i+j)%3)
            for i,j,k in product(range(-2,3), range(-1,2), range(-1,2))]
    rows.append((0,0,0,F(1),10**64))
    rows += [(1,5,1,F(1,100),23), (2,-5,0,F(1,90),280)]
    stats = Counter()
    for q in [1,2,4]:
        for r,j,k in product(range(q), range(-1,2), range(-1,2)):
            if (r,j,k)==(0,0,0):
                continue
            def level(kk, a, b, x, mult):
                return (kk-r)%q == (a-j)%4 == (b-k)%4 == 0
            sub = [(x,c) for i,a,b,x,c in rows if level(i,a,b,x,c)]
            actual = [(x,c) for i,a,b,x,c in rows if (i-r)%q==0 and (a,b)==(j,k)]
            assert {x for x,c in actual if x>F(1,20)} == {x for x,c in sub if x>F(1,20)}
            assert (F(1),10**64) not in sub
            for t in [1,3,9]:
                R, I = F(0), F(0)
                for i,a,b,x,c in rows:
                    z = x**t*c
                    terms = [character4((4//q)*p*(i-r)+h1*(a-j)+h2*(b-k))
                             for p,h1,h2 in product(range(q), range(4),range(4))]
                    R += z*sum(v[0] for v in terms)
                    I += z*sum(v[1] for v in terms)
                assert I==0 and R/(16*q)==heat(sub,t)
                stats['aliases'] += 1
            stats['negative_only'] += int(len(sub)>len(actual))
            stats['passes'] += int(as_matrix(sub,F(1,20),F(19,20),6,2,F(1,10**27))>0)
    assert stats['negative_only'] and stats['passes']
    # Deliberately put an exterior row inside. The union can then overcount the intended row.
    assert as_matrix([(F(3,5),1)], F(1,5),F(4,5),1,2,F(0)) == 1
    return stats


def test_divisibility():
    out = Counter()
    for R in [2,6,120,5040]:
        for a in range(1,51):
            ls = [1+R*(a+j) for j in range(1,a+1)]
            d = lcm(*ls)
            assert d*factorial(a-1)>=prod(ls) and d >= 2**a
            for k in [1,2,3,4,7,11,(2**a)-1]:
                for n in [1,2,5,10**19,10**91]:
                    b = n*d
                    cond = (k % d != 0)
                    assert cond==any((b+k)%l for l in ls)
                    assert all((b+d)%l==0 for l in ls)
                    out['increments']+=1
    for J in range(1,100):
        counts = [(i*i+4*i+17)%41+1 for i in range(J)]
        N=sum(counts)
        a = (F(2*N+2*J,J).__ceil__()-1).bit_length()
        assert 2**a>F(2*N,J)
        assert 2*sum(1 for c in counts if c*J<=2*N)>=J
        out['median']+=1
    return out


def product_separation():
    result=Counter()
    rng=Random(9601)
    for n in range(2,10):
        for _ in range(18):
            pts=rng.sample(range(-25,26),n)
            gap=F(1,25**(n-1))
            nodes=[F(x,25) for x in pts]
            for j,x in enumerate(nodes):
                p=[1]
                for i,y in enumerate(nodes):
                    if i!=j:
                        p=mul(p,[-y,1])
                d=evaluate(p,x)
                assert abs(d)>=gap and sum(map(abs,p))<=2**(n-1)
                assert all(evaluate(p,z)/d==(x==z) for z in nodes)
                result['lagrange']+=1
    return result


if __name__ == '__main__':
    for fn in [test_divisibility,product_separation,alias,ranks]:
        print(fn.__name__, dict(fn()), flush=True)
