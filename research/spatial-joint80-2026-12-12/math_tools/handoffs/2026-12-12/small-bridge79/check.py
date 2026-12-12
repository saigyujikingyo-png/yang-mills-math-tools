"""Independent finite checks for the single-seam estimates and thermal limits."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import re
import sys

sys.dont_write_bytecode = True
import numpy as np
import roots


def contour():
    # Three charges, two return coordinates and one outside coordinate.
    # Include a negative eigenvalue to probe the regularized trace.
    H = np.array([[.8, .071, .084], [.071, .31, .09], [.084, .09, -.037]])
    J = np.array([[.001, .0008, .0005], [.001, .002, .0006], [.0007, .0006, .0009]])
    C = np.exp(2j*np.pi*np.arange(3)/3)
    kernels = [H + z*J + z.conjugate()*J.T for z in C]
    top = np.linalg.eigvalsh(kernels[0])[-1]
    kernels = [K/top for K in kernels]
    maximum = 0.
    n = 7
    observed = []
    for K in kernels:
        E = np.linalg.eigvalsh(K)
        assert E[0] < 0 < E[1] < .6 < .93 < E[2] <= 1.00001
        assert abs(K[2, 2]) < .2
        A, b, d = K[:2, :2], K[:2, 2:], K[2, 2]
        total = []
        for z in .71*np.exp(2j*np.pi*np.arange(128)/128):
            R = A + b@b.conj().T/(z-d)
            Rp = -b@b.conj().T/(z-d)**2
            W = np.linalg.inv(z*np.eye(2) - R)
            lhs = (np.sum(E**2/(z-E)) - d**2/(z-d))/z**2
            rhs = np.trace((R-A + W@R@R)/z**2 - W@Rp)
            maximum = max(maximum, abs(lhs-rhs))
            total.append(z**(n+1)*rhs)
        predicted = np.mean(total) + E[-1]**n + d**n
        observed.append(predicted)
        assert abs(predicted - np.sum(E**n)) < 1e-12
    assert maximum < 3e-13
    # Sum cyclic paths in position space and compare to the character integral.
    S = np.roll(np.eye(3), 1, axis=1)
    K0 = (np.kron(np.eye(3), H)+np.kron(S, J)+np.kron(S.T, J.T))/top
    block = np.linalg.matrix_power(K0, n)[:3, 3:6]
    assert abs(np.trace(block) - np.dot(C.conj(), observed)/3) < 2e-13
    assert np.trace(block).real > 0
    print("H7 regularized Schur trace / H10 contour, max error", f"{maximum:.3g}")


def overlap():
    # J4 before integration in the extra one-dimensional arcsine angle.
    lengths = 4, 7, 6
    phi, theta = .71*np.pi, -.94*np.pi
    def spectrum(L, a):
        return 2-2*np.cos((np.arange(L)*2*np.pi+a)/L)
    x0, y0, z0 = [spectrum(L, 0) for L in lengths]
    x1 = spectrum(lengths[0], phi)
    y1 = spectrum(lengths[1], theta)
    def logdet(x, y, v):
        return np.log(x[:, None, None]+y[None, :, None]+z0[None, None, :]+v).sum()
    u = np.linspace(-22, 8, 1025)
    r = np.exp(u)
    def F(a):
        return np.exp(-r[:, None]*a).sum(axis=1)
    p = (F(x0)-F(x1))*(F(y0)-F(y1))*F(z0)
    assert np.min(p) > -1e-14
    maximum = 0.
    for v in [.04, .17, .93, 2.15]:
        integrand = np.exp(-v*r)*p
        integral = ((integrand[:-1]+integrand[1:])*np.diff(u)).sum()/2
        exact = logdet(x1, y0, v)+logdet(x0, y1, v)-logdet(x1, y1, v)-logdet(x0, y0, v)
        maximum = max(maximum, abs(integral-exact))
        assert 0 < integral and abs(integral-exact) < 3e-12
    print("J4 simultaneous flat shift identity, max error", f"{maximum:.3g}")


def cyclic():
    # Exact shortest cost of a word on every cyclic quotient in this range.
    cases = 0
    for N in range(2, 27):
        B = [2*j*(N-j) for j in range(N+1)]
        for b in range(2, N+1):
            if N % b:
                continue
            q = [B[min(j, b-j)] for j in range(b)]
            for alpha in {0, 2*N, B[1], *range(1, 2*N, 2), *range(2, b+1, 2)}:
                cost = [max(0, x-alpha) for x in q]
                dist = cost[:]
                # Bellman-Ford, integer weights.
                for _ in range(b):
                    nxt = [min(dist[(j-i) % b]+cost[i] for i in range(b)) for j in range(b)]
                    if nxt == dist:
                        break
                    dist = nxt
                assert all(d == min(cost[j], min(j, b-j)*cost[1])
                           for j, d in enumerate(dist))
                cases += b
            counts = [1]+[0]*(b-1)
            for k in range(1, b//2+1):
                counts = [counts[(i-1) % b]+counts[(i+1) % b] for i in range(b)]
                if k >= 2:
                    assert counts[k] == 1+int(2*k == b)
                    assert k*B[1] - B[k] == 2*k*(k-1)
    print("N1-N5 cyclic costs and endpoint multiplicities, values", cases)


def spin_and_mesh():
    # Elements of the Klein four group numbered 0, v, s, c, with XOR as addition.
    chars = [[1 if i == 0 or j in [0, i] else -1 for j in range(4)] for i in range(4)]
    a = [0, F(1, 17), F(9, 10**7), F(11, 10**7)]
    d = [sum((1-row[x])*a[x] for x in range(4)) for row in chars]
    assert all(-sum(chars[j][x]*d[j] for j in range(4))/4 == a[x] for x in [1, 2, 3])
    assert (d[2]-d[3])/d[1] == (a[3]-a[2])/(a[3]+a[2])
    mu = [F(7, 10), F(2, 10), F(4, 100), F(6, 100)]
    p = [F(0)]*4
    q = [F(0)]*4
    for x, y, z, seam in product(range(4), repeat=4):
        # Product of density factors m nu over the uniform nodes, then uniform seam.
        p[seam] += F(1, 4**4)*(4*mu[x ^ y])*(4*mu[y ^ z])*(4*mu[z ^ seam ^ x])
    for x, y, z in product(range(4), repeat=3):
        q[x ^ y ^ z] += mu[x]*mu[y]*mu[z]
    assert p == q and sum(p) == 1
    print("V1 / W1 exact spin Fourier and twisted path normalization OK")


def links():
    base = Path(__file__).resolve().parent
    tags = []
    docs = sorted(base.glob("*.md"))
    for doc in docs:
        s = doc.read_text()
        for x, y in [(r"\(", r"\)"), (r"\[", r"\]"), (r"\begin{", r"\end{")]:
            assert s.count(x) == s.count(y), (doc, x, y)
        for name in re.findall(r"\]\(([^()\s]+\.(?:md|py)(?:#[^()\s]+)?)\)", s):
            if name.startswith(("https://", "http://", "#")):
                continue
            assert (base/name.split("#", 1)[0]).is_file(), (doc, name)
        tags.extend(re.findall(r"\\tag\{([^}]+)\}", s))
    assert len(set(tags)) == len(tags)
    print("local links, math delimiters and distinct tags", len(docs), len(tags))


if __name__ == "__main__":
    roots.check()
    contour()
    overlap()
    cyclic()
    spin_and_mesh()
    links()

