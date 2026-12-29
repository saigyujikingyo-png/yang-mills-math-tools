"""Sequential information on exact transcript tables, clipped sums and two-state interference."""
from fractions import Fraction as F
from itertools import product
from math import exp, log, sqrt, cos, sin, fsum
from random import Random

TOL = 4e-11


def normalize(v):
    s = sum(v)
    return [F(x, s) for x in v]


def board(seed):
    rng = Random(seed)
    def coins(n):
        return normalize([rng.randrange(1, 90) for _ in range(n)])
    a = coins(3)
    table = []
    def visit(step, p, branches, d, info, history):
        if step == 4:
            q = sum(branches)
            alpha = min(p, q)*F(1+sum(history) % 3, 3)
            table.append((p, q, branches, d, info, alpha))
            return
        if step == 1:
            u = coins(2)
            v = [coins(2) for _ in a]
            for j in range(2):
                visit(step+1, p*u[j], [x*y[j] for x,y in zip(branches,v)], d, info, history+(j,))
            return
        u = coins(4)
        r = [(coins(2), coins(2)) for _ in a]
        cond = [[w*x[i]*y[j] for w, (x,y) in zip(branches,r)]
                for i,j in product(range(2),repeat=2)]
        v = normalize(list(map(sum, cond)))
        def ratio(b, i, j):
            return b[2*i+j]/((b[2*i]+b[2*i+1])*(b[j]+b[j+2]))
        for i,j in product(range(2),repeat=2):
            t = 2*i+j
            visit(step+1,p*u[t],cond[t],d*ratio(u,i,j),info*ratio(v,i,j),history+(i,j))
    visit(0,F(1),a,F(1),F(1),())
    assert sum(p for p,*_ in table) == sum(q for _,q,*_ in table) == 1
    assert sum(p/d for p,q,b,d,c,alpha in table) == 1
    assert sum(q/c for p,q,b,d,c,alpha in table) == 1
    ac = sum(alpha for *_,alpha in table)
    score = fsum(float(alpha)*log(d) for p,q,b,d,c,alpha in table)
    cost = 0.
    partial = 0.
    for i, ai in enumerate(a):
        masses = [alpha*b[i]/q for p,q,b,d,c,alpha in table]
        assert sum(masses) <= ai
        s = fsum(float(m)*log(d) for m,(p,q,b,d,c,alpha) in zip(masses,table))
        j = sum(masses)
        part = float(j)*log(ai/(j*j))
        assert s <= part+TOL
        cost += float(j)*log(1/ai)
        partial += part
        assert fsum(sqrt(p*d*b[i]/ai) for p,q,b,d,c,alpha in table) <= 1+TOL
    assert score <= partial+TOL <= cost+2*float(ac)*log(1/ac)+2*TOL
    total = fsum(float(q)*log(c) for p,q,b,d,c,alpha in table)
    assert total <= fsum(-float(x)*log(x) for x in a)+TOL
    h = lambda x: -float(x)*log(x) if x else 0.
    assert score <= total+h(ac)+h(1-ac)+h(ac)+TOL
    return len(table)


def interference():
    def change(t):
        return ((cos(t),sin(t)),(-sin(t),cos(t)))
    ct = 0
    for scale,i,j in product((2,4,8,16,64,512,2048),range(9),range(9)):
        d = 1/scale
        X,Y = change((i+1)/5),change((j+1)/7)
        abc = [(sqrt(1-d)*x[0]*y[0],sqrt(d)*x[1]*y[1]) for x in X for y in Y]
        assert abs(sum((a+b)**2 for a,b in abc)-1)<TOL
        assert abs(sum(b*b for a,b in abc)-d)<TOL
        for row in ((1,5000,30000,1),(50000,1,2,23),(1,1,1,1)):
            p = normalize(row)
            for t in (0.01,.1,.3,.6,1.,2.,4.,6.):
                for u in (0,t/2,t*.99):
                    tail = sum(x for x in (1-d,d) if x < exp(-u))
                    score = 0.
                    for h, (a,b) in enumerate(abc):
                        x,y = h//2,h%2
                        ratio = p[h]/((p[2*x]+p[2*x+1])*(p[y]+p[y+2]))
                        if log(ratio)>=t:
                            score += min(float(p[h]),(a+b)**2)
                    assert sqrt(score)<=sqrt(tail)+exp((u-t)/4)+TOL
                    ct += 1
    return ct


def clipping():
    ct = 0
    for k, L in product((1,2,3,4),(1,3)):
        for d in product((-7,-2,0,2,7),repeat=k+1):
            a,*g = d
            neg = lambda x:max(0,-x)
            sat = lambda x:max(0,min(x,L))
            assert k*sum(d)>=k*sat(a)+sum(map(sat,g))-k*neg(a)-sum(map(neg,g))-(k-1)*neg(sum(g))
            ct += 1
    return ct


if __name__ == '__main__':
    print("adaptive leaves",sum(board(seed) for seed in range(64)))
    print("interference",interference(),"clipped negatives",clipping())
