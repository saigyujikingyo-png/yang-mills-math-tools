"""Exact checks for Wilson open curvature, the lattice estimates and shell tests.

No dependencies other than the Python standard library. Integer quaternion
coordinates always have the common denominator 2**(total path length).
"""
from fractions import Fraction as Q
from itertools import product, combinations, permutations
from math import prod
from random import Random

N = 4
axes = tuple(range(4))
zero = (0,0,0,0)
basis = tuple(tuple(int(i==j) for j in axes) for i in axes)
sites = tuple(product(range(N), repeat=4))
pairs = tuple(combinations(axes, 2))
plus = lambda a,b: tuple(x+y for x,y in zip(a,b))
neg = lambda a: tuple(-i for i in a)
sub = lambda a,b: plus(a,neg(b))
times = lambda a,k: tuple(x*k for x in a)
norm = lambda a: sum(x*x for x in a)
dot = lambda a,b: sum(x*y for x,y in zip(a,b))
bar = lambda a: (a[0],-a[1],-a[2],-a[3])
shift = lambda x,i: tuple((u+v)%N for u,v in zip(x,i))


def mul(x,y):
    a,b,c,d=x
    e,f,g,h=y
    return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)


def vector_sum(it):
    return tuple(map(sum,zip(*it)))


def audit_links(label):
    rng=Random(55791)
    hurwitz=list(product((-1,1),repeat=4))
    hurwitz+=[times(a,c) for a in basis for c in (-2,2)]
    link={(x,i): rng.choice(hurwitz) for x in sites for i in axes}
    if label=="center":
        link={k:times(basis[0],2) for k in link}
        link[zero,0]=times(basis[0],-2)
    if label=="flat":
        g={x:rng.choice(hurwitz) for x in sites}
        # In this case use one signed permutation quaternion per vertex.
        g={x:times(rng.choice(basis),rng.choice((-1,1))) for x in sites}
        link={(x,i):times(mul(g[x],bar(g[shift(x,basis[i])])),2) for x,i in link}
    assert all(norm(q)==4 for q in link.values())
    curv={(x,i,j):sub(mul(link[x,i],link[shift(x,basis[i]),j]),
                       mul(link[x,j],link[shift(x,basis[j]),i]))
          for x in sites for i in axes for j in axes}

    def step(f,i,v,x):
        return sub(mul(link[x,i],f(shift(x,basis[i]))),
                   mul(f(x),link[shift(x,v),i]))

    def star(f,i,v,x):
        # v is the ORIGINAL endpoint difference (before the adjoint).
        xi=shift(x,neg(basis[i]))
        return sub(mul(bar(link[xi,i]),f(xi)),
                   mul(f(x),bar(link[shift(x,sub(v,basis[i])),i])))

    def lap(f,i,v,x):
        return star(lambda a:step(f,i,v,a),i,plus(v,basis[i]),x)

    def comm(f,j,i,v,x):
        return sub(step(lambda a:star(f,i,v,a),j,sub(v,basis[i]),x),
                   star(lambda a:step(f,j,v,a),i,plus(v,basis[j]),x))

    def div_at(j,x):
        return vector_sum(star(lambda a:curv[a,i,j],i,plus(basis[i],basis[j]),x)
                          for i in axes if i!=j)
    div={(x,i):div_at(i,x) for x in sites for i in axes}
    s=Q(sum(norm(curv[x,i,j]) for x in sites for i,j in pairs),32)
    tang=0
    for x in sites:
        for j in axes:
            radial=sum(norm(curv[y,i,j]) for i in axes if i!=j
                       for y in (x,shift(x,neg(basis[i]))))
            assert dot(div[x,j],link[x,j])*2==radial
            tang += norm(sub(times(div[x,j],8),times(link[x,j],radial)))
        for i,j,k in combinations(axes,3):
            assert vector_sum(step(lambda a:curv[a,b,c],l,plus(basis[b],basis[c]),x)
                              for l,b,c in ((i,j,k),(j,k,i),(k,i,j)))==zero

    energy=0
    dnorm=0
    count=0
    for x in sites:
        for i,j in pairs:
            v=plus(basis[i],basis[j])
            f=lambda a:curv[a,i,j]
            curl=sub(step(lambda a:div[a,j],i,basis[j],x),
                     step(lambda a:div[a,i],j,basis[i],x))
            w=zero
            laplace=zero
            for l in axes:
                dnorm += norm(step(f,l,v,x))
                term=lap(f,l,v,x)
                assert term==step(lambda a:star(f,l,v,a),l,sub(v,basis[l]),x)
                laplace=plus(laplace,term)
                w=plus(w,comm(lambda a:curv[a,l,j],i,l,plus(basis[l],basis[j]),x))
                w=sub(w,comm(lambda a:curv[a,l,i],j,l,plus(basis[l],basis[i]),x))
                for k in axes:
                    # Formula (5) before taking norms.
                    xl=shift(x,neg(basis[l]))
                    left=mul(mul(link[x,k],bar(link[shift(xl,basis[k]),l])),
                             f(shift(xl,basis[k])))
                    left=sub(left,mul(mul(bar(link[xl,l]),link[xl,k]),
                                      f(shift(xl,basis[k]))))
                    origin=shift(x,sub(v,basis[l]))
                    y=shift(x,v)
                    right=mul(f(x),sub(mul(bar(link[origin,l]),link[origin,k]),
                                        mul(link[y,k],bar(link[shift(origin,basis[k]),l]))))
                    assert norm(left)==norm(curv[xl,l,k])*norm(f(shift(xl,basis[k])))
                    assert norm(right)==norm(curv[origin,l,k])*norm(f(x))
                    assert comm(f,k,l,v,x)==plus(left,right)
                    count+=1
            assert curl==plus(w,laplace)
            energy+=dot(f(x),laplace)
    assert energy==dnorm
    if label=="random":
        assert s>0 and tang>0
    elif label=="flat":
        assert (tang,s,energy)==(0,0,0)
    else:
        assert (tang,s)==(0,12) and energy>0
    return label, str(s), count, len(sites)*len(pairs)


def wedge(k,subset):
    if k in subset:return None,0
    return tuple(sorted((k,)+subset)),(-1)**sum(i<k for i in subset)


def projection():
    """Algebraic Kato projection P=1-(wedge*wedge+contraction*contraction)/3."""
    cols=list(product(axes,pairs))
    rows=[]
    for subset in list(combinations(axes,3))+list(combinations(axes,1)):
        row=[]
        for i,pair in cols:
            span,sgn=wedge(i,pair) if len(subset)==3 else wedge(i,subset)
            row.append(sgn if span==(subset if len(subset)==3 else pair) else 0)
        rows.append(row)
    assert all(dot(r,s)==3*(i==j) for i,r in enumerate(rows) for j,s in enumerate(rows))
    tests=0
    rng=Random(55792)
    for _ in range(1000):
        l=[rng.randrange(-3,4) for _ in axes]
        n=[rng.randrange(-3,4) for _ in pairs]
        v=[a*b for a in l for b in n]
        assert sum(dot(r,v)**2 for r in rows)==norm(v)
        tests+=1
    return tests


def constants():
    A=Q(1,10**10)
    sq23=Q(8165,10000)
    assert sq23**2>Q(2,3)
    x=Q(181,100)
    y=Q(49,100000)
    assert x**2>4*sq23 + Q(192,100000)*x+6*A
    assert y**2>A*(2336+12*x*x)
    assert Q(15,10**6)**2>2*A
    assert (sq23+4*A)*x+2*y+Q(15,10**6)<Q(148,100)
    assert (1-32*A)*Q(44,9)>Q(221,100)**2
    assert Q(221,100)>Q(148,100)**2
    # c4^2=32/3, Sobolev square = (32/3) pi^2.
    assert Q(9,8)>Q(12,11) and Q(12,11)<2
    assert Q(4)+Q(1,4)==Q(17,4)>3
    return "x<1.81, y<0.00049, opposite bounds 2.1904 and 2.21"


def ring_tests():
    rng=Random(5598)
    examples=0
    for _ in range(500):
        m=rng.randrange(3,18)
        c=[rng.randrange(20) for i in range(m)]
        terms=[Q(4)**i+Q(4)**(m-i) for i in range(m+1)]
        for i in range(1,m):
            assert terms[i-1]+terms[i+1]==Q(17,4)*terms[i]
        assert sum(terms[1:m])<=terms[0]+terms[m]
        w=[1+x for x in c]
        f=[rng.randrange(30) for i in range(m)]
        t=lambda k:Q(sum(u*v**k for u,v in zip(w,f)),sum(w))
        assert t(4)-t(1)**4<=3*(t(4)-t(2)**2)
        examples+=1
    return examples


if __name__=='__main__':
    print("exact quaternion tests: (type, action, endpoint commutators, Hodge identities)")
    for label in ("random","flat","center"):
        print(audit_links(label))
    print("algebraic Kato tests",projection())
    print("ring and interpolation tests",ring_tests())
    print(constants())
