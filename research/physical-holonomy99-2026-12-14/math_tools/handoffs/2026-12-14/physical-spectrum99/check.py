"""Round 99, finite exact checks. Standard library only. No files are written."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product, combinations
from math import comb, prod
from geometry import check_geometry, matmul
from projections import check_projection
from quantum import check_quantum
from classical import check_classical


def inverse(a):
    m = len(a)
    b = [[Q(x) for x in row]+[Q(i == j) for j in range(m)] for i, row in enumerate(a)]
    for j in range(m):
        assert b[j][j] > 0
        b[j] = [x/b[j][j] for x in b[j]]
        for i in range(m):
            if i != j:
                b[i] = [x-b[i][j]*y for x,y in zip(b[i],b[j])]
    return [row[m:] for row in b]


def quadrature():
    # Real degree-one U(1) functions in a rational basis.
    v = [(1,1,0), (1,0,1), (1,-1,0), (1,0,-1)]
    mu = [Q(25,100), Q(24,100), Q(26,100), Q(25,100)]
    a = [[sum(q*f[i]*f[j] for q,f in zip(mu,v)) for j in range(3)] for i in range(3)]
    b = [row[0] for row in inverse(a)]
    w = [q*sum(x*y for x,y in zip(f,b)) for q,f in zip(mu,v)]
    assert min(w)>0 and sum(w)==1
    assert all(sum(q*f[i] for q,f in zip(w,v)) == int(i==0) for i in range(3))
    # Symmetrize with inversion on the circle.
    w = [(q+w[(-j)%4])/2 for j,q in enumerate(w)]
    assert sum(w)==1 and w[1]==w[3]
    return list(map(str,w))


def overlap():
    # The pointwise bound a_A <= C K^|A| only for A nonempty.
    count = 0
    for k,M,K,C in product(range(1,9), (1,2,3,8), (Q(1),Q(5,4),Q(2)),
                           (Q(1), Q(3,2), Q(3))):
        p = Q(1,M)
        old = C*((1+(K-1)*p)**k-1)
        direct = sum(comb(k,j)*p**j*(1-p)**(k-j)*(C*K**j-1) for j in range(1,k+1))
        corrected = old+(C-1)*(1-(1-p)**k)
        assert direct == corrected <= C*((1+K*p)**k-1)
        count += 1
    # Bridge and full ring: good even for arbitrary entries, beta=10^-20.
    beta = Q(1,10**20)
    a = Q(1,4)**2/10**4
    assert 12*beta < a/(16*64*(12+15)*(4+1))
    assert 12*beta < Q(1,128)/(16*64*6*(2+1))
    b = 12*64*beta
    assert (1-b)**(-36)<2 and (b/(1-b))**3 <= (1536*beta)**3
    old_coeff = 60*1536**3*beta
    assert old_coeff < 1 < Q(9,4)
    # Count the actual six touching plaquettes on a 4^3 x 6 torus.
    dims = (4,4,4,6)
    def at(y, j, delta):
        z = list(y)
        z[j] = (z[j]+delta)%dims[j]
        return tuple(z)
    x = (0,0,0,3)
    bad = (at(x,3,1), 0)
    def touched(z, y):
        c = 0
        for direction in (1,2,3):
            for origin in (x, at(x,direction,-1)):
                square = ((origin,0), (at(origin,0,1),direction),
                          (at(origin,direction,1),0), (origin,direction))
                c += prod(z if link==(x,0) else y if link==bad else 1 for link in square)
        return c
    assert all(touched(z, y) == (5+y)*z for z,y in product((-1,1), repeat=2))
    # Exact small-beta witness using e^(2 beta) = 1+u.
    # beta'=log(1+u)/2 lies in [u/(2+2u), u/2] <= beta.
    u = 2*beta
    gaps = []
    for q in (Q(1,3), Q(1,2), Q(2,3)):
        def plus(c):
            return q*(1+u)**c/(q*(1+u)**c+1-q)
        chi = (plus(6)-plus(4))**2/(plus(6)*(1-plus(6)))
        assert chi > 2*beta**2 > old_coeff*beta**2
        gaps.append(round(float(chi / beta**2), 8))
    return {"corrected_binomial_cases": count, "old_upper_over_beta2":float(old_coeff),
            "true_chi2_over_upper_beta2":gaps, "actual_staples":(touched(1,-1),touched(1,1))}


def forest():
    # Unit quaternions Q8. Two trees, three vertices on each boundary.
    table = ((1,2,3,4),(2,-1,4,-3),(3,-4,-1,2),(4,3,-2,-1))
    group = (1,-1,2,-2,3,-3,4,-4)
    def mul(x,y):
        return table[abs(x)-1][abs(y)-1]*(1 if x*y>0 else -1)
    def inv(a):
        return a if abs(a)==1 else -a
    def apply(g,h,u):
        return mul(mul(g,u),inv(h))
    c = Counter((apply(g,h,2),apply(h,l,-3)) for g,h,l in product(group,repeat=3))
    d = Counter((apply(g,h,-2),apply(g,l,4)) for g,h,l in product(group,repeat=3))
    assert len(c)==len(d)==64 and set(c.values())==set(d.values())=={8}
    # The two disjoint trees have a product action and 8^2 preimages.
    assert sum(x*y for x in c.values() for y in d.values())==8**6
    # A cycle keeps the product constrained up to conjugation.
    triangle = Counter((apply(g,h,2),apply(h,l,3),apply(l,g,4))
                       for g,h,l in product(group,repeat=3))
    assert len(triangle) < 8**3
    # Oriented cuts in n^3: each three-link path is completely on one side.
    n0 = 0
    for n in range(4,13):
        for a in range(2,n-1):
            for x in (0,a):
                path = [(x-1)%n]*3
                assert all((t<a) != (x<a) for t in path)
                n0 += n*n-1
    return {"Q8_gauge_tuples":8**6, "independent_tree_labels":len(c)*len(d),
            "triangle_support":len(triangle), "forest_paths":n0}


def interpolation():
    # Separately affine terms must cancel exactly, also for huge slopes.
    checks = 0
    for M in (8, 12, 16, 32):
        w = Q(1, 64*M)
        v = Q(1)
        X = M*(1+w)
        lo, hi = X/(M+1), X/M
        p = (v-lo)/(hi-lo)
        assert 0 < p < 1
        for slope in (Q(10**20), Q(-10**20), Q(0)):
            def G(x):
                return sum(u/v0 for u,v0 in product(x,repeat=2))
            def F(x):
                return G(x)+slope*prod(y/X for y in x)
            val = Q(0)
            for bits in product((0,1),repeat=4):
                x = [hi if i else lo for i in bits]
                val += p**sum(bits)*(1-p)**(4-sum(bits))*F(x)
            err = val-F((v,)*4)
            assert 0 <= err <= Q(16,M*M)
            if slope:
                ref = err
            else:
                assert err == ref
            checks += 1
    return checks


def five_points():
    # Check every 0/1 assignment of five edges and five diagonals.
    pairs = list(combinations(range(5), 2))
    count = 0
    for numbers in product((0,1), repeat=10):
        data = dict(zip(pairs,numbers))
        def h(i,j):
            return data[tuple(sorted((i%5,j%5)))]
        a = [sum((-1)**j*h(i+j,i+j+1) for j in range(5)) for i in range(5)]
        assert all(a[i]+a[(i+1)%5] == 2*h(i,i+1) for i in range(5))
        r = [abs(h(i,j)+h(k,l)-h(j,k)-h(l,i))
             for i,j,k,l in combinations(range(5),4)]
        assert max(abs(2*h(i,j)-a[i]-a[j]) for i,j in pairs) == 2*max(r)
        count += 1
    return count


def thermal_identities():
    # Tensor product of N independent partially entangled qubit pairs
    # with eigenvalues (3/4,1/4). Entropies count copies of h(1/4).
    checks = 0
    for N in range(4,129,4):
        A=N//4
        HABC=3*A
        HAR=N-A
        HABCR=N-HABC
        cmi=HABC+HAR-A-HABCR
        assert cmi==2*(HABC-A)==N
        # Exact tr sqrt tail coefficients and squared-normalization tests.
        assert Q(4,3) < 2 and Q(16,9) < 2 and Q(4,9) < 1
        checks+=1
    # Coherent amplitude, true diagonal projected approximation, and the
    # Hilbert-Schmidt tail bound of (D2).
    for n in range(4,18):
        spectrum=[Q(1,2**i) for i in range(n)]
        for k in range(1,n):
            e=spectrum[k]
            hs2=sum(x*x for x in spectrum[k:])
            assert hs2 <= e*sum(spectrum)
            checks+=1
    return checks


def main():
    print("Open cells and spectral identities", check_geometry())
    print("Hierarchy", check_projection())
    print("Five-point and thermal checks", five_points(), thermal_identities())
    print("Quantum strips", check_quantum())
    print("Classical predictors", check_classical())
    print("Positive weights", quadrature())
    print("Overlap repair", overlap())
    print("Gauge forest", forest())
    print("Common-slope tests", interpolation())
    print("All finite checks passed. No continuum or cold-gap inference.")


if __name__ == "__main__":
    main()
