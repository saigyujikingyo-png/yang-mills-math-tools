"""Cold exact replay for the signed spin-two cubic matrix element."""
from fractions import Fraction as F
from itertools import permutations, product

import cartesian
import dual
import isotropic
import quartic
from moments import inner, apply_h, tensor, residual, derivatives
from signed import SCALE, operator


def absolute_intervals(w,norm,a,B,d,t,kerr):
    # Common rotational average of the column dilation energy.
    iw = isotropic.operator(w)
    avg = F(inner(w,iw),SCALE*norm)
    assert avg == (2*d+3*t)/5 and F("13.84811249") < avg < F("13.84811250")
    eps,cap,delta = F(".016"), F("1.306"), F("1e-8")
    aux = dual.load(44,2,"isotropic.txt")
    e2,c,n2 = dual.evaluate(w,apply_h(w,7,4),norm,iw,avg,aux)
    assert 0 < e2 < eps**2 and abs(c) < F("1e-15") and 0 < n2 < cap**2
    ierr = a*eps+delta*cap+F("1e-15")
    for value,r,lo,hi in ((d,F(6,5),F("-3.834263"),F("-3.834248")),
                          (t,F(4,5),F("-2.733931"),F("-2.733916"))):
        error = (2*(ierr + r*kerr)+B+abs(value)*a**2)/(1-a**2)
        assert error < F("1.42e-5")
        assert lo < F(15,4)-(value+error)/2 < F(15,4)-(value-error)/2 < hi
    print("absolute A_E (-3.834263,-3.834248), A_T2 (-2.733931,-2.733916)")

    # Ground scalar has its own projection, barrier and dual.
    g = isotropic.ground()
    m = F("4.116719735")
    N,mu,var,r2 = residual(g,m)
    delta = F("1.5e-10")
    assert m-delta == F("4.11671973485") < F("4.11671973489") < m+delta
    a,b,X,omega = F("3.5e-6"),F("2.25e-5"),F(".000016"),F(".000043")
    assert 0 < mu < F("6.38")
    assert 0 < var < F(".000008")**2 and var < (a*(F("6.38")-mu))**2
    assert b > F(".000008")+mu*a
    assert F(3,2)*X*X > b*X + F(13,8)*a*a
    assert F(3,2)*25 > (m+delta)*5 + F(13,8)
    assert 0 < r2 < omega*omega
    B = 2*X*(m*X+omega+5*delta)+9*a*a
    assert B < F("3.595e-9")
    ig = isotropic.operator(g)
    value = F(inner(g,ig),SCALE*N)
    assert F("11.092433915") < value < F("11.092433916")
    aux = dual.load(32,0,"ground.txt")
    e2,c,n2 = dual.evaluate(g,apply_h(g,7,4),N,ig,value,aux,m)
    eps,cap = F(".014"),F(".827")
    assert 0 < e2 < eps**2 and 0 < n2 < cap**2 and abs(c) < F("1e-15")
    err = (2*(a*eps+delta*cap+F("1e-15"))+B+value*a*a)/(1-a*a)
    assert err < F("1.02e-7")
    assert F("-1.79621702") < F(15,4)-(value+err)/2
    assert F(15,4)-(value-err)/2 < F("-1.79621689")
    print("absolute A_0 (-1.79621702,-1.79621689)")


def loop_test():
    # Three quaternions of norm 5, with common denominators suppressed.
    def mul(p,q):
        a,b,c,d = p
        e,f,g,h = q
        return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
                a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)

    def flip(p,s):
        return (p[0],s*p[1],s*p[2],s*p[3])

    def comm(p,q):
        return mul(mul(mul(p,q),flip(p,-1)),flip(q,-1))

    def words(X):
        row = []
        for i in range(3):
            p,q = X[(i+1)%3],X[(i+2)%3]
            z = comm(p,q)
            b = [0]*3
            for s,t in product((-1,1),repeat=2):
                a = comm(flip(p,s),flip(q,t))
                assert a[0] == z[0]
                for k in range(3):
                    b[k] += s*t*a[k+1]
            row.append((z[0],tuple(b),z[1:]))
        return row

    X = [(1,2,2,4),(2,1,4,-2),(4,-2,1,2)]
    assert all(mul(p,flip(p,-1)) == (25,0,0,0) for p in X)
    src = words(X)
    assert all(any(row[1]) for row in src)
    naive_failure = False
    for pi in permutations(range(3)):
        parity = (-1)**sum(pi[i]>pi[j] for i in range(3) for j in range(i+1,3))
        for eps in product((-1,1),repeat=3):
            Y = [None]*3
            for i in range(3):
                Y[pi[i]] = flip(X[i],eps[i])
            dst = words(Y)
            det = parity * eps[0]*eps[1]*eps[2]
            for i in range(3):
                assert src[i][0] == dst[pi[i]][0]
                assert dst[pi[i]][1] == tuple(det*eps[i]*a for a in src[i][1])
            naive_failure |= (
                sum(a*b for a,b in zip(dst[pi[0]][2],dst[pi[1]][2])) !=
                eps[0]*eps[1]*sum(a*b for a,b in zip(src[0][2],src[1][2])))
    assert naive_failure
    print("48 signed permutations of the exact Wilson words passed")


def main():
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    loop_test()
    cartesian.main()
    w = tensor()
    norm,mu,var,r2 = residual(w)
    d,t = derivatives(w,norm)
    assert F("15.16851067") < d < F("15.16851068")
    assert F("12.96784704") < t < F("12.96784705")
    mean = (t-d)/2
    assert F("-1.100331817") < mean < F("-1.100331816")
    print("trial D^2: E (15.16851067,15.16851068), T2 (12.96784704,12.96784705)")

    # Barrier and eigenvalue interval from the complete level count in round 72.
    barrier = F("6.4")
    m = dual.SHIFT
    delta = F("1e-8")
    assert m == F("6.01449916")
    assert m-delta < F("6.0144991505") < F("6.0144991608") < m+delta
    a = F(".000163")
    b = F(".001044")
    X = F(".00074")
    omega = F(".000365")
    assert 0 < mu < F("6.015") < barrier
    assert 0 < var < F(".000063")**2 and var < (a*(barrier-mu))**2
    assert b > F(".000063")+mu*a
    assert F(3,2)*X*X > b*X + F(13,8)*a*a
    assert F(3,2)*25 > (m+delta)*5 + F(13,8)
    assert 0 < r2 < omega**2
    B = 2*X*(m*X+omega+5*delta)+9*a*a
    assert B < F("7.367e-6")
    q = F(".002715")
    assert B < q*q
    # Triangle inequality for the two derivative norms, no auxiliary vector.
    for value,lo,hi in ((d,F("15.147"),F("15.190")),
                        (t,F("12.948"),F("12.988"))):
        assert value+q*q-lo > 0 and hi*(1-a*a)-value-q*q > 0
        assert (value+q*q-lo)**2 > 4*value*q*q
        assert (hi*(1-a*a)-value-q*q)**2 > 4*value*q*q
    assert F("-1.121") == (F("12.948")-F("15.190"))/2
    assert F("-1.0795") == (F("12.988")-F("15.147"))/2
    print("weighted-residual interval without dual (-1.121,-1.0795)")

    kw = operator(w)
    assert F(inner(w,kw),SCALE*norm) == mean
    # Direct application of the signed operator is also a smaller check.
    assert 0 < F(inner(kw,kw),SCALE**2*norm)-mean*mean < F(".752")**2
    direct_error = (2*a*F(".752")+B/2+abs(mean)*a*a)/(1-a*a)
    assert F("-1.10059") < mean-direct_error < mean+direct_error < F("-1.10008")
    print("SO(3)-projected second derivative agrees exactly with the first derivatives")

    aux = dual.load(44)
    e2,c,n2 = dual.evaluate(w,apply_h(w,7,4),norm,kw,mean,aux)
    eps = F(".003")
    cap = F(".267")
    assert 0 < e2 < eps**2 and 0 < n2 < cap**2
    assert abs(c) < F("1e-15")
    err = (2*(a*eps+delta*cap+F("1e-15"))+B/2+abs(mean)*a*a)/(1-a*a)
    assert err < F("4.696e-6")
    assert F("-1.100337") < mean-err < mean+err < F("-1.100327")
    print("cubic coefficient A_E - A_T2 in (-1.100337,-1.100327)")
    absolute_intervals(w,norm,a,B,d,t,a*eps+delta*cap+F("1e-15"))
    quartic.verify(w,norm,a,X,omega,delta)
    assert 4*(F("6.3863457")-F("6.0144991608"))**3 > F(1,2)**3
    print("small-numeric73 checks passed")


if __name__ == "__main__":
    main()
