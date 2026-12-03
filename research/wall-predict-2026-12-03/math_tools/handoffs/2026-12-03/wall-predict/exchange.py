"""Signed sorting and local predictions. Exact controls use rational arithmetic."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import prod
import json


def log_interval(x):
    assert 1 <= x
    def reduced(t):
        z = (t-1)/(t+1)
        lo = sum(2*z**k/k for k in range(1,64,2))
        return lo,lo+2*z**65/(65*(1-z*z))
    k = 0
    while x > 2:
        x /= 2
        k += 1
    return tuple(a+k*b for a,b in zip(reduced(x),reduced(Q(2))))


def rates():
    rows = []
    for r,w,intercept,slope in [(1,450,64,467),(2,500,60,445),(4,600,50,409)]:
        lam = Q(4*w,w*w-1)
        assert 2*r*lam <= Q(1,2)
        b = [x+lam*y/2 for x,y in zip(log_interval(Q(w+1,w-1)), log_interval(Q(w)))]
        c = Q(3,4)*log_interval(1/(1-2*r*lam))[1]+Q(1,100000)
        margin = b[0]-2*c/r
        assert margin>Q(slope,100000) and 2*b[1]<Q(intercept,1000)
        rows.append(dict(r=r,w=w,margin_1e12_floor=int(margin*10**12),
                         intercept=str(Q(intercept,1000)),rate=str(Q(slope,100000))))
    # exp(x) >= x^2/2, R >= 1. This includes the r=4 pressure argument.
    assert Q(12*4*8*7000*2,200000**2)<Q(1,2)
    c = 12*7000*Q(106,100)
    margin24 = 100000*21-c*23
    assert margin24 == 52080 and 4*margin24>22 and 4*(100000-c)>1
    return dict(columns=rows,cube_after_one_extra_drop=int(margin24),cube_slope=int(100000-c))


def signed():
    # Four layers with unordered pairs from a 3-state alphabet, including ties.
    K = [((5,1,3),(2,4,6),(7,3,2)),((1,5,8),(6,3,1),(2,9,4)),
         ((7,4,2),(2,6,1),(1,3,5))]
    node = ((1,3,2),(3,7,1),(2,1,5),(1,1,4))
    def path(s):
        return prod(node[i][x] for i,x in enumerate(s))*prod(k[s[i]][s[i+1]] for i,k in enumerate(K))
    T = [[sum(path((x,a,b,y)) for a,b in product(range(3),repeat=2)) for y in range(3)] for x in range(3)]
    pairs = tuple(combinations_with_replacement(range(3),2))
    rows = mixed = negative = wrong = 0
    example = None
    for start,end in product(pairs,repeat=2):
        A = T[start[0]][end[0]]*T[start[1]][end[1]]
        B = T[start[0]][end[1]]*T[start[1]][end[0]]
        z = v = u = Q(0)
        for a,b in product(pairs,repeat=2):
            L = (start,a,b,end)
            p = Q(prod(node[i][x]*node[i][y] for i,(x,y) in enumerate(L)),
                  2**int(a[0]==a[1])*2**int(b[0]==b[1]))
            t = Q(1)
            for k,(x,y),(j,l) in zip(K,L,L[1:]):
                D,C = k[x][j]*k[y][l],k[x][l]*k[y][j]
                p *= D+C
                t *= Q(D-C,D+C)
            z += p
            v += p*t
            u += p*abs(t)
            mixed += int(t<0)
        assert z==A+B and v==A-B and u>=abs(v)
        negative += int(v<0)
        wrong += int(u>abs(v))
        if v < 0 and u>abs(v) and example is None:
            example = dict(endpoints=(start,end),signed=str(v/z),unsigned=str(u/z))
        rows += 1
    assert negative and wrong and example
    return dict(endpoint_pairs=rows,negative=negative,wrong_absolute=wrong,negative_paths=mixed,example=example)


def parity():
    # p is the product of the *actual* sorting signs, not the preferred signs.
    values = (Q(-4,5),Q(-1,4),Q(0),Q(1,3),Q(2,3))
    rows = dropped = 0
    example = None
    for t in product(values,repeat=4):
        for p in (-1,1):
            z = m = Q(0)
            bonds = [Q(0)]*4
            for bits in product((-1,1),repeat=3):
                b = (*bits,p*prod(bits))
                w = prod(1+x*y for x,y in zip(t,b))
                z += w
                m += w*b[0]*b[1]
                for j,x in enumerate(b):
                    bonds[j] += w*x
            a,b = t[0]*t[1],p*t[2]*t[3]
            assert z==8*(1+a*b) and m/z==(a+b)/(1+a*b)
            assert abs(m/z)<=(abs(a)+abs(b))/(1+abs(a*b))
            signs = [1 if x>=0 else -1 for x in t]
            sigma = p*prod(signs)
            bad = []
            for j,x in enumerate(t):
                other = prod(abs(y) for i,y in enumerate(t) if i!=j)
                e = (abs(x)+sigma*other)/(1+sigma*abs(x)*other)
                assert e==signs[j]*bonds[j]/z
                if e<0:
                    bad.append(j)
                    if example is None and x!=0:
                        example = dict(t=list(map(str,t)),p=p,bad_index=j,
                                       preferred_probability=str((1+e)/2))
            assert len(bad)<=1
            dropped += len(bad)
            rows += 1
    assert example
    return dict(rows=rows,one_bad=dropped,example=example)


def information(u):
    def prob(s):
        return prod((1+a*b)/2 for a,b in zip(u,s))
    k = Q(0)
    for s in product((-1,1),repeat=len(u)):
        p,q = prob(s),prob([-i for i in s])
        k += (p-q)**2/(2*(p+q))
    assert 0<=k<=min(1,sum(x*x for x in u))
    return k


def paired_exterior():
    # Two units, two buffers of one step. Exterior weights on all four endpoints
    # couple the two units and the two times. The chosen word is not additive.
    left  = (((5,2),(3,7)), ((1,6),(4,1)))
    right = (((2,5),(6,1)), ((3,1),(2,5)))
    ext = tuple(product(range(2),repeat=4))
    states = tuple(product(range(2),repeat=2))
    F = {(0,0):Q(1),(0,1):Q(-1),(1,0):Q(-1,2),(1,1):Q(3,4)}
    def mass(e,s):
        return prod(left[j][e[j]][s[j]]*right[j][s[j]][e[j+2]] for j in range(2))
    def outside(e):
        a,b,c,d = e
        return 1+9*(a==b==c)+2*(c!=d)+4*(a==d)
    z = {e:sum(mass(e,s) for s in states) for e in ext}
    total = sum(outside(e)*z[e] for e in ext)
    law = {e:Q(z[e]*outside(e),total) for e in ext}
    r = {e:sum(mass(e,s)*F[s] for s in states)/z[e] for e in ext}
    avg = sum(law[e]*r[e] for e in ext)
    haar = sum(z[e]*r[e] for e in ext)/sum(z.values())
    var = sum(law[e]*(r[e]-avg)**2 for e in ext)
    budget = exact = Q(0)
    for e,g in product(ext,repeat=2):
        blocks = {}
        for x,y in product(states,repeat=2):
            label = tuple(tuple(sorted(p)) for p in zip(x,y))
            blocks.setdefault(label,[]).append((F[x]-F[y],mass(e,x)*mass(g,y)))
        local = Q(0)
        for L,items in blocks.items():
            u = []
            for j,(x,y) in enumerate(L):
                def t(a,b):
                    return Q(a-b,a+b)
                K,T = left[j],right[j]
                a = t(K[e[j]][x]*K[g[j]][y],K[e[j]][y]*K[g[j]][x])
                b = t(T[x][e[j+2]]*T[y][g[j+2]],T[x][g[j+2]]*T[y][e[j+2]])
                u.append((a+b)/(1+a*b))
            norm = sum(w for d,w in items)
            d1 = sum(w*d for d,w in items)
            d2 = sum(w*d*d for d,w in items)
            cost = information(u)*d2
            assert d1*d1 <= cost*norm
            local += cost
        budget += law[e]*law[g]*local/(2*z[e]*z[g])
        exact += law[e]*law[g]*(r[e]-r[g])**2/2
    assert exact == var and 0 < var <= budget and haar != avg
    return dict(true_predictor=str(avg),free_predictor=str(haar),variance=str(var),
                conditional_budget=str(budget),bridge_pairs=len(ext)**2)


def contrast():
    # Exact wall projections on a non-product law. Equality for the fair example.
    seen = 0
    for a,b,c,d in product((1,2,4),repeat=4):
        weights = [Q(x,a+b+c+d) for x in (a,b,c,d)]
        points = list(product((-1,1),repeat=2))
        for f in ([x+y for x,y in points],[2*x-y+x*y for x,y in points]):
            def dot(x,y):
                return sum(p*r*s for p,r,s in zip(weights,x,y))
            def proj(j):
                def m(key):
                    group = [i for i,t in enumerate(points) if t[j]==key]
                    return sum(weights[i]*f[i] for i in group)/sum(weights[i] for i in group)
                return [m(t[j]) for t in points]
            l,r = proj(0),proj(1)
            w = dot(f,f)
            B = w-(dot(l,l)+dot(r,r))/2
            delta = [x-y for x,y in zip(l,r)]
            D = dot(delta,delta)/4
            assert w*D <= B*(w-B)
            if a==b==c==d and f[0]==-2:
                assert 4*D==w and 2*B==w
            seen += 1
    return dict(tests=seen,independent_wall_example="D/W=1/4, B/W=1/2",
                blind_example="Both retained walls reveal f: D=B=0 regardless of released mixing.")


def test():
    ans = dict(rates=rates(),signed=signed(),parity=parity(),
               correlated_exterior=paired_exterior(),contrast=contrast())
    values = (Q(-4,5),Q(0),Q(1,3),Q(2,3))
    for u in product(values,repeat=4):
        information(u)
    ans["posterior_tests"] = len(values)**4
    return ans


if __name__=="__main__":
    print(json.dumps(test(),indent=2))
