"""Exact arithmetic checks for CROSS, FRAME, SNAPSHOTS. No external modules."""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, prod


def constants():
    pi = F(22, 7)
    e = sum((F(1, factorial(n)) for n in range(12)), F()) + F(13, 12 * factorial(12))
    assert F(5, 6) > pi / 4
    m2, m4, m6, m8 = [
        pi**k * sum(comb(4, j)**2 * (4-2*j)**k for j in range(5))/70
        for k in (2, 4, 6, 8)
    ]
    total = 4*m8 + 336*m6*m2 + 420*m4**2 + 5040*m4*m2**2 + 2520*m2**4
    direct = sum(
        prod(comb(4, j)**2 for j in row) * sum(4-2*j for j in row)**8
        for row in product(range(5), repeat=4)
    ) * pi**8 / 70**4
    assert direct == total < 17**8
    assert 1-F(1, 36*2**4) > F(99, 100)
    cap = 384*6*34**3 * e**4 * F(100, 99)
    assert cap < 5_000_000_000
    assert 24*26*2*(2**15*24*e/2**30)**4 < F(1, 8)
    print("四重八阶矩上整", -(-total//1), "低窗常数上整", -(-cap//1))


def dyadic():
    count = 0
    for n in range(7):
        k = 1 << n
        for h in range(1, k + 1):
            # One axis. Distances are measured in half mesh spacings.
            mass = sum(min(2*j+1, 2*k-2*j-1) <= h for j in range(k))
            assert F(mass, k) <= 4 * F(h, 2*k)
            count += 1
    cube = list(product(range(2), repeat=3))
    # On a four-cell torus test the exact common shift for dense, sparse
    # and mixed neighbourhoods. Grid units below have edge one.
    for n, points in [(4, cube), (4, [(0,0,0),(0,0,1),(2,2,2)]),
                      (8, [(0,0,0),(1,0,0),(4,4,4),(4,4,2),(0,0,4)])]:
        nearest = [min(max(min(abs(x-y), n-abs(x-y)) for x,y in zip(p,q))
                       for q in points if p != q) for p in points]
        lengths = [2**(r.bit_length()-1) for r in nearest]
        best = 0
        for shifts in product(range(n), repeat=3):
            occupied = set()
            distances = []
            for p, length in zip(points, lengths):
                offset = [(x-a)%length for x,a in zip(p, shifts)]
                distances.append(min(min(2*z+1, 2*length-2*z-1) for z in offset))
                cell = {tuple((x-z+e)%n for x,z,e in zip(p,offset,row))
                        for row in product(range(length), repeat=3)}
                assert not (occupied & cell)
                occupied |= cell
            best = max(best, prod(distances))
            count += 1
        assert best * 24**len(points) >= 2**len(points) * prod(nearest)
    print("格界概率与共同移位", count)


def counter():
    # Hadamard rows. If h_xy = <u_x,v_y> with both norms <=1, then
    # n*n = sum_x <u_x, sum_y h_xy v_y> <= n*sqrt(n), impossible.
    cases = 0
    for n in (2,4,8,16):
        rows = [[(-1)**(bin(x & y).count("1")) for y in range(n)] for x in range(n)]
        for a,b in product(range(n), repeat=2):
            assert sum(row[a]*row[b] for row in rows) == n*(a==b)
        assert n**4 > n**3
        cases += 1
    print("逐片收缩分解反例", cases)


def rail():
    # Four two-dimensional slots, real measurements can be noncommuting
    # between slots. The two pairings recover exactly the cyclic heat trace.
    def mul(a,b):
        return [[sum(a[i][j]*b[j][k] for j in range(2)) for k in range(2)] for i in range(2)]
    weights = [(1,F(1,2**k)) for k in (1,2,3,4)]
    slots = [([[1,0],[0,0]],[[0,0],[0,1]]),
             ([[F(1,2)]*2]*2,[[F(1,2),F(-1,2)],[F(-1,2),F(1,2)]])]*2
    for labels in product(range(2),repeat=4):
        meas = [s[label] for s,label in zip(slots, labels)]
        mat = [[1,0],[0,1]]
        for p,w in zip(meas,weights):
            mat=mul(mul(mat, p), [[w[0],0],[0,w[1]]])
        ans=0
        for i,j,k,l in product(range(2),repeat=4):
            lhs=weights[0][i]*weights[2][k]
            rhs=weights[1][j]*weights[3][l]
            ans += lhs*rhs*meas[0][i][l]*meas[1][i][j]*meas[2][k][j]*meas[3][k][l]
        assert ans == mat[0][0]+mat[1][1]
    print("四片交替配对", 16)


if __name__ == "__main__":
    constants()
    dyadic()
    counter()
    rail()
