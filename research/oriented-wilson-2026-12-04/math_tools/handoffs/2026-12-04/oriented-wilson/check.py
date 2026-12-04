"""Exact conditional-bit, rectangle and matrix controls. The Wilson cohort is read separately."""
from fractions import Fraction as Q
from itertools import product


def cheb(n, x):
    prev, value = Q(1), x
    for _ in range(1, n):
        prev, value = value, 2*x*value-prev
    return value if n else prev


def conditional_bit(p, a, b, limit):
    # a and b are label-specific (source, reader) means. Trigger and fresh streams are independent.
    prob, rows = (p, 1-p), (a, b)
    true = p*(1-p)*(a[0]-b[0])*(a[1]-b[1])
    mean, additional = Q(0), Q(0)
    for i, j in ((0, 1), (1, 0)):
        trigger = prob[i]*prob[j]
        if not trigger:
            continue
        mean += trigger*(rows[i][0]-rows[j][0])*(rows[i][1]-rows[j][1])/2
        additional += trigger*(1/prob[i]+1/prob[j]-1)
    assert mean == true and additional+2 <= 4
    if not 0 < p < 1:
        return
    v = 4*p*(1-p)
    cf, cg = v*(a[0]-b[0])/2, v*(a[1]-b[1])/2
    for k in range(2, limit+1):
        r = (1-cheb(k, 1-2*v))/(2*k*k)
        assert 0 <= r <= min(v, Q(1,k*k))
        assert abs(mean-cf*cg*(v-r)/v**2) <= max(abs(a[0]),abs(b[0]))*max(abs(a[1]),abs(b[1]))*r


def boundary(a, b, size):
    x = y = 0
    edges = []
    for axis, step, count in ((0,1,a), (1,1,b), (0,-1,a), (1,-1,b)):
        for _ in range(count):
            u, v = (x+step*(axis==0))%size, (y+step*(axis==1))%size
            edge = (axis, x, y) if step>0 else (axis, u, v)
            edges.append(edge)
            x, y = u, v
    assert (x, y)==(0, 0)
    return edges


def pinned_update(law, source, reader, old, keep, scale, trial):
    # K retains the father with probability keep, otherwise refreshing exactly on its old fibre.
    def mean(vec):
        return sum(w*x for w,x in zip(law,vec))
    def project(vec):
        result=[]
        for tag in old:
            mass=sum(w for w,t in zip(law,old) if tag==t)
            value=sum(w*x for w,x,t in zip(law,vec,old) if tag==t)
            result.append(value/mass)
        return result
    def inner(left,right):
        return mean([u*v for u,v in zip(left,right)])
    assert project(trial)==trial
    x=[scale*a+b/scale for a,b in zip(source,reader)]
    y=[scale*a-b/scale for a,b in zip(source,reader)]
    kx=[keep*u+(1-keep)*v for u,v in zip(x,project(x))]
    old_cross=inner(project(source),project(reader))
    rhs=inner(kx,kx)-2*inner(y,trial)+inner(trial,trial)
    assert rhs>=4*old_cross
    excess=inner([u-v for u,v in zip(kx,project(x))],[u-v for u,v in zip(kx,project(x))])
    error=[u-v for u,v in zip(project(y),trial)]
    assert rhs-4*old_cross==excess+inner(error,error)


def verify():
    for keep,scale in product((Q(0),Q(2,5),Q(1)),(Q(1,4),Q(2),Q(11,3))):
        pinned_update([Q(i,10) for i in range(1,5)], [1,-4,3,2], [-2,8,1,-3],
                      [0,0,1,1],keep,scale,[Q(1,5),Q(1,5),Q(-1,3),Q(-1,3)])
    for d in (3, 13, 127):
        for i in range(d+1):
            conditional_bit(Q(i,d),(Q(-2,5),Q(7,9)),(Q(1,2),Q(-4,7)),12)
    for n in range(4,13):
        a, b = boundary(2,1,n), boundary(1,2,n)
        assert len(set(a))==len(set(b))==6
        assert sum(e not in b for e in a) > 0
    # D is nonzero on an explicit periodic abelian Wilson configuration on even tori.
    # On neighbouring x columns the xy fluxes alternate pi/2 and -pi/2.
    for n in (4,6,8,10):
        mag = [1,-1]*(n//2)
        for x in range(n):
            assert (mag[x]+mag[(x+1)%n])%4 == 0 and (2*mag[x])%4 == 2
    heat = Q(420,1000)**24
    budget = 16*Q(301,16)*12*heat
    assert budget < Q(328,10**8)
    assert Q('0.00001672') + budget < Q('0.000020')
    # Equal single-symbol/source laws and two-point data, different exact losses.
    models = []
    for see_new in (False,True):
        rows=[(sig,t,sig*(u if see_new else t)) for sig,t,u in product((-1,1),repeat=3)]
        law=sorted((sig,f) for sig,t,f in rows)
        means={(sig,t):sum(Q(f,2) for a,b,f in rows if a==sig and b==t)
               for sig,t in product((-1,1),repeat=2)}
        loss=sum(Q(1,8)*(means[1,t]-means[-1,t])**2 for t in (-1,1))
        models.append((law,loss))
    assert models[0][0]==models[1][0]
    assert [m[1] for m in models]==[1,0]
    print("Conditional signs, bounded-cost estimator, Chebyshev residual, periodic rectangles and blind control passed.")
    print("Four-replica absolute truncation budget at halfwidth 96:",format(float(budget),".13g"))


if __name__=="__main__":
    verify()
    from denominator import ARCHIVE, analyze, np
    with np.load(ARCHIVE, allow_pickle=False) as archive:
        print("Independent four-box source-square check:",analyze(archive["frames"]))
