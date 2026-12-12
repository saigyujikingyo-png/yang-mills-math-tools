"""Difference of fourth column moments in the unit cross product Hamiltonian."""
from moments import F, inner, tensor, mul, weighted, kernels, DEN
from signed import maps, SCALE


ZETA = F(7,2)


def operator(w):
    # 49*SCALE times the signed multiplication on the common tensor module.
    out = {}
    for (i,j,k,m),v in w.items():
        for n,x in enumerate(maps()[m-1][0],1):
            for (a,b,c),u in x.items():
                key = i+a,j+b,k+c,n
                out[key] = out.get(key,0)-32*u*v
    return out


def moments(w,N):
    P = {m+1:{(i,j,k):v for (i,j,k,n),v in w.items() if n==m} for m in (1,2)}
    d = t = 0
    for i,j in [(2,2),(2,3),(3,3)]:
        v = mul(P[i],P[j])
        kd,kt = kernels()[i,j]
        a = 1 if i==j else 2
        d += a*weighted(v,kd)
        t += a*weighted(v,kt)
    return F(45*d,2*DEN*N)/ZETA**2,F(45*t,3*DEN*N)/ZETA**2


def verify(w,norm,a,X,omega,delta):
    from moments import apply_h
    import dual
    m = dual.SHIFT
    Y = F(".00325")
    assert F(3,2)*Y**2 > Y*(m*X+omega+5*delta)+F(9,8)*a*X
    d,t = moments(w,norm)
    assert F("25.13884909") < d < F("25.13884910")
    assert F("19.51775489") < t < F("19.51775490")
    kw = operator(w)
    mean = F(inner(w,kw),49*SCALE*norm)
    assert d-t == mean
    assert F("5.621094193") < mean < F("5.621094194")
    size = F(inner(kw,kw),(49*SCALE)**2*norm)
    assert 0 < size-mean**2 < F("5.87")**2
    direct_cost = (2*a*F("5.87")+Y**2+mean*a*a)/(1-a*a)
    assert F("5.619") < mean-direct_cost < mean+direct_cost < F("5.624")
    aux = dual.load(40,2,"quartic.txt")
    # The stored proposal and the target are both scaled by 49.
    e2,c,n2 = dual.evaluate(w,apply_h(w,7,4),norm,kw,49*mean,aux)
    eps,cap = F(".045"),F("3.17")
    assert 0 < e2 < (49*eps)**2 and 0 < n2 < (49*cap)**2 and abs(c)<49*F("1e-15")
    cost = (2*(a*eps+delta*cap+F("1e-15"))+Y**2+mean*a*a)/(1-a*a)
    assert cost < F(".000025446")
    assert F("5.621068") < mean-cost < mean+cost < F("5.621120")
    print("fourth column moment E - T2 in (5.621068,5.621120)")


if __name__ == "__main__":
    w = tensor()
    n = inner(w,w)
    v = operator(w)
    U = F(inner(w,v),49*SCALE*n)
    V = F(inner(v,v),(49*SCALE)**2*n)
    d,t = moments(w,n)
    print("E T E-T trial, projected norm",float(d),float(t),float(U),float(V)**.5)
    assert d-t == U
