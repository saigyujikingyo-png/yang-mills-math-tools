"""L1-L5. Outward power sum for the low-SNR window, plus diagnostics."""
from fractions import Fraction as Q
from math import comb, factorial, exp, log, pi, sqrt


def rational(x):
    if type(x) not in (str, int, Q):
        raise ValueError("give exact input")
    return Q(x)


def low(V, L, beta, t):
    """Use p <= 3t and exact geometric moments. V,L geometry checked by caller."""
    if type(V) is not int or V <= 0 or type(L) is not int or L < 4:
        raise ValueError("geometry")
    t, beta = rational(t), rational(beta)
    if not 0 <= t <= 1 or beta <= 0:
        raise ValueError("invalid time or coupling")
    trivial = 3*V*t
    p = 3*t
    r = 5*p
    if r >= 1:
        return trivial
    # For L>128 enlarge the short sum to infinity and round r^L upwards.
    if L <= 128:
        s = sum(j**8 * r**j for j in range(4,L))
    else:
        # M[k] = sum_{j>=0} j^k r^j
        M = [1/(1-r)]
        for k in range(1,9):
            M.append(r*sum(comb(k,j)*M[j] for j in range(k))/(1-r))
        s = r**4 * sum(comb(8,k)*4**(8-k)*M[k] for k in range(9))
    return min(trivial, Q(12*V,5)*(1+4*p/(1-r))*
               (48*s/beta**2 + 16*r**min(L,128)/(1-r)))


def coeff(k, x):
    # 2 exp(-x) I_k(x)/x
    a = (x/2)**k / factorial(k)
    v = a
    for j in range(1,160):
        a *= x*x/(4*j*(k+j))
        v += a
    return 2*exp(-x)*v/x


def tests():
    for x in (.125,1,5,32,100):
        ratios = [coeff(k,x/2)/coeff(k,x) for k in range(1,21)]
        assert 2**1.5 > ratios[0]
        assert all(a>b for a,b in zip(ratios, ratios[1:]))
    print("L4 floating SU(2) coefficient ratios: 100 checks PASS")
    # Binary signal embedded in a single quaternion, asymmetric prior.
    def information(v):
        val = 0
        for i in range(-11000,11001):
            z = i/1000
            a,b = (exp(-(z-c)**2/2)/sqrt(2*pi) for c in (sqrt(v),-sqrt(v)))
            q = .7*a+.3*b
            val += (.7*a*log(a/q)+.3*b*log(b/q))/1000
        return val
    end = information(1)
    for t in (.001,.05,.25,.5,.9):
        assert 0 < information(t) < t*exp(1-t)*end
    print("L2 scalar Gaussian channel diagnostics PASS")
    # A cycle with a dangling path plus a chordless second square sharing one edge.
    edges = [(0,1),(1,2),(2,3),(3,0),(3,4),(4,5),(5,2),(0,6),(6,7)]
    for p in (Q(1,10), Q(1,20)):
        mean = Q()
        for flags in range(32):
            seen = {0,1,2,3}
            others = [e for j,e in enumerate(edges[4:]) if (flags>>j)&1]
            for _ in edges:
                for e in others:
                    if seen.intersection(e):
                        seen.update(e)
            size = 4+sum(set(e)<=seen for e in others)
            mean += size * p**len(others)*(1-p)**(5-len(others))
        assert 4 < mean < 4*(1+4*p/(1-5*p))
    print("L5 exact attached edge means PASS")
    for L in (4, 9, 256):
        V = L**3
        t = Q(1,10**6)
        assert low(V,L,4,0) == 0
        assert 0 < low(V,L,4,t) < 3*V*t
        assert low(V,L,4,1) == 3*V
    print("L1 rational majorant and winding checks PASS")


if __name__ == "__main__":
    tests()
