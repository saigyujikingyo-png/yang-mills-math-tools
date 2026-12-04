"""Exact reversible-chain audits of the signed two-face and old-plane bounds."""
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial

import sympy as sp


def transition():
    pi = (Q(1, 2), Q(1, 3), Q(1, 6))
    p = [[Q(0) for _ in pi] for _ in pi]
    for i, j, flux in [(0, 1, Q(1, 24)), (0, 2, Q(1, 48)), (1, 2, Q(1, 36))]:
        p[i][j], p[j][i] = flux/pi[i], flux/pi[j]
    for i in range(3):
        p[i][i] = 1-sum(p[i])
        assert p[i][i] > Q(1, 2)
    return pi, sp.Matrix(p)


def fit_endpoints(weights, value):
    """Independent projection by full nine-cell averaging, then all additive columns."""
    endpoints = list(product(range(3), repeat=2))
    joint = {key: Q(0) for key in endpoints}
    num = joint.copy()
    for k, prob in weights.items():
        x, z = k[1:3]
        joint[x, z] += prob
        num[x, z] += prob*value[k]
    both = {ij: num[ij]/joint[ij] for ij in endpoints}
    # Drop just the repeated constant. No symmetry or stationary marginal is assumed.
    design = sp.Matrix([[1, int(x==0), int(x==1), int(z==0), int(z==1)]
                        for x,z in endpoints])
    wt = sp.diag(*[joint[k] for k in endpoints])
    fit = design*(design.T*wt*design).inv()*design.T*wt*sp.Matrix(list(both.values()))
    additive = dict(zip(endpoints,map(Q,fit)))
    return both, additive, joint


def square_bound(delta, first, second):
    """Exact test of |delta| <= sqrt(first) + sqrt(second)."""
    excess = delta**2-first-second
    return first >= 0 and second >= 0 and (excess <= 0 or excess**2 <= 4*first*second)


def exact_case(N, ell, sign):
    pi, P = transition()
    M, g, h = (2,-1,3), (3,-2,1), (1,4,-2)
    coeff = (Q(1,256), Q(-44,256), Q(1))
    weights, target, plus, minus, reader = {}, {}, {}, {}, {}
    mat = {i:P**i for i in range(max(8,N)+1)}
    for y,x,z,o in product(range(3),range(3),range(3),range(3) if N else [-1]):
        k = y,x,z,o
        if N:
            half = N//2
            prob = mat[ell][y,x]*mat[half-ell][x,o]*mat[half-ell][o,z]*mat[ell][z,y]/mat[N].trace()
            def expectation(v,j):
                return Q((mat[j]*sp.diag(*v)*mat[half-j])[y,o]/mat[half][y,o])
        else:
            prob = pi[y]*mat[ell][y,x]*mat[ell][y,z]
            def expectation(v,j):
                return Q((mat[j]*sp.Matrix(v))[y])
        weights[k] = Q(prob)
        target[k] = sum(c*expectation(M,j) for j,c in enumerate(coeff,1))
        # Different inner algorithms on the reflected arcs with the correct means.
        mean_h = expectation(h,ell)
        plus[k] = target[k]+(h[x]-mean_h)/3
        minus[k] = target[k]+2*(h[z]-mean_h)/5
        reader[k] = Q(sign*g[y])
    assert sum(weights.values()) == 1
    def avg(fn):
        return sum(prob*fn(k) for k,prob in weights.items())
    both, add, joint = fit_endpoints(weights,reader)
    _, add_f, _ = fit_endpoints(weights,target)
    def two(k): return both[k[1:3]]
    def a(k): return add[k[1:3]]
    def r(k): return two(k)-a(k)
    def b(k): return Q(sign*(g[k[1]]+g[k[2]]),8)
    def w(k): return Q(sign*(h[k[1]]*h[k[2]]-1),16)
    def Z(k): return two(k)+(reader[k]-two(k))/5-b(k)
    def F(k): return (plus[k]+minus[k])/2
    A=avg(lambda k:target[k]**2)
    V=avg(lambda k:(plus[k]-minus[k])**2/4)
    U=avg(lambda k:Z(k)**2)
    C=avg(lambda k:F(k)*Z(k))
    true=avg(lambda k:target[k]*r(k))
    assert true==avg(lambda k:(target[k]-add_f[k[1:3]])*r(k))
    assert A==avg(lambda k:plus[k]*minus[k])
    assert V==avg(lambda k:(F(k)-target[k])**2)
    assert avg(lambda k:r(k)*(Z(k)-r(k)))==0
    left={x:sum(q for (i,_),q in joint.items() if i==x) for x in range(3)}
    v1=sum(avg(lambda k,x=x:(reader[k]-b(k))*int(k[1]==x))**2/left[x] for x in left)
    assert avg(lambda k:(a(k)-b(k))**2)<=2*v1
    W=min(U,min(U,avg(lambda k:(Z(k)-w(k))**2))+2*v1)
    gap=avg(lambda k:(Z(k)-r(k))**2)
    assert gap<=W
    assert avg(lambda k:r(k)**2)>=avg(lambda k:2*(reader[k]-b(k))*w(k)-w(k)**2)-2*v1
    for i,j in product(range(9),repeat=2):
        s,t=Q(i,8),Q(j,8)
        assert square_bound(true-s*t*C,A*((1-s)**2*U+max(0,2*s-1)*W),
                            s**2*U*((1-t)**2*A+t**2*V))
    return true


def old_plane():
    # A consists of an orientation bit and an observed environment. Limit enclosed
    # by a genuine independent conditional fork, even when its raw cross reverses sign.
    pts=list(product((-1,1),range(2),range(2)))
    mass={k:Q((1,3)[k[1]],16) for k in pts}
    assert sum(mass.values())==1
    f=lambda k:k[0]*(3,-1)[k[2]]
    g=lambda k:k[0]*(-1,3)[k[2]]
    proj=lambda k:Q(k[0])
    def mean(fn): return sum(p*fn(k) for k,p in mass.items())
    assert mean(lambda k:f(k)*g(k))==-3 and mean(lambda k:proj(k)**2)==1
    # Three positive orientation operators: Gram(lower) <= true <= Gram(upper).
    for a,b in product(range(1,7),repeat=2):
        F=lambda k:proj(k)+Q(a,7)*(f(k)-proj(k))
        G=lambda k:proj(k)+Q(b,7)*(g(k)-proj(k))
        h=lambda k:k[0]*(1+k[1])
        hh=mean(lambda k:h(k)**2)
        uf,ug,ufg=mean(lambda k:F(k)**2),mean(lambda k:G(k)**2),mean(lambda k:F(k)*G(k))
        lf=mean(lambda k:f(k)*h(k))**2/hh
        lg=mean(lambda k:g(k)*h(k))**2/hh
        lfg=mean(lambda k:f(k)*h(k))*mean(lambda k:g(k)*h(k))/hh
        assert (2-ufg-lfg)**2<=(uf-lf)*(ug-lg)
    return {"same_arm":-3,"true_fee":1,"gram_enclosures":36}


def remote_orientation():
    states=list(product((-1,1),(0,1)))
    spin,hidden=sp.Matrix([[6,1],[1,6]])/7,sp.Matrix([[3,1],[1,3]])/4
    P=sp.kronecker_product(spin,hidden)
    f=[b*(3,-1)[i] for b,i in states]
    g=[b*(-1,3)[i] for b,i in states]
    ans={}
    for ell in (1,2,4,8):
        T=P**ell
        probs={(y,x,z):Q(T[y,x]*T[y,z]/4) for y,x,z in product(range(4),repeat=3)}
        def grouped(key):
            groups={}
            for (y,x,z),mass in probs.items():
                v=groups.setdefault(key(y,x,z),[Q(0)]*3)
                v[0]+=mass
                v[1]+=mass*f[y]
                v[2]+=mass*g[y]
            return groups
        def cross(table):
            return sum(u*v/p for p,u,v in table.values())
        oriented=grouped(lambda y,x,z:(x,z,states[y][0]))
        folded=grouped(lambda y,x,z:(x,z))
        old=grouped(lambda y,x,z:states[y][0])
        ee=Q(0)
        for (x,z),(mass,_,_) in folded.items():
            plus,u,v=oriented[x,z,1]
            minus,a,b=oriented[x,z,-1]
            ee+=plus*minus/mass*(u/plus-a/minus)*(v/plus-b/minus)
        fee=cross(oriented)-cross(folded)
        assert fee==ee and cross(old)==1 and fee!=1
        tail=Q((P**(2*ell)).trace()-1)
        assert abs(fee-cross(old))<=32*max(map(abs,f))*max(map(abs,g))*tail
        ans[str(ell)]=float(fee)
    return ans


def axial():
    # Independent coefficient recurrence in the time-shift polynomial, then a
    # convolution of the full preparation before evaluating the Maxwell kernel.
    def convolve(x,y):
        out=[Q(0)]*(len(x)+len(y)-1)
        for i,u in enumerate(x):
            for j,v in enumerate(y): out[i+j]+=u*v
        return out
    base=[Q(1),Q(-1)]
    poly=[Q(1)]
    coeff=[Q(0)]*39
    for j in range(39):
        a=Q(comb(48,38-j),comb(48,38)*factorial(j))*(-Q(13*152,5))**j
        for i,u in enumerate(poly): coeff[i]+=a*u
        poly=convolve(poly,base)
    assert sum(coeff)==1
    def ratio(stencil):
        # Orbit45 uses the one-step difference of the frozen three-time source.
        time={152:1,304:-45,456:300,608:-256}
        # Sparse convolution avoids multiplying the many exact zeros.
        combined={}
        for i,c in enumerate(stencil):
            for j,v in time.items(): combined[i+j]=combined.get(i+j,0)+c*v
        square={}
        for i,c in combined.items():
            for j,v in combined.items(): square[i+j]=square.get(i+j,0)+c*v
        def moment(shift):
            return sum(c*Q(152,k+shift)**8 for k,c in square.items())
        return moment(152)/moment(0)
    pt,table=ratio([1]),ratio(coeff)
    assert Q(".25027014")<pt<Q(".25027015")
    assert Q(".75478753")<table<Q(".75478754")
    return [float(pt),float(table)]


def run():
    cases={}
    for N,ell in product((0,8,12),(1,2)):
        pos=exact_case(N,ell,1)
        neg=exact_case(N,ell,-1)
        assert pos==-neg and pos
        cases[str((N,ell))]=float(pos)
    assert cases["(8, 1)"]!=cases["(0, 1)"]
    return {"signed_crosses":cases,"rational_signed_enclosures":972,
            "old_plane":old_plane(),"true_two_ends_old_directions":remote_orientation(),
            "maxwell_ratios":axial()}
