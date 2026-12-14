"""Dense finite Z2 torus. Electric sectors, physical gauge orbits, marked cycles."""
from itertools import product
from math import isclose
import numpy as np


def geometry(dims):
    """Three oriented positive edges per site, including nontrivial self links."""
    sites = list(product(*(range(n) for n in dims)))
    root = (0, 0, 0)
    edges = [(x, j) for x in sites for j in range(3)]

    def step(x, j):
        y = list(x)
        y[j] = (y[j] + 1) % dims[j]
        return tuple(y)

    def edge(x, j):
        return 1 << edges.index((x, j))

    def path(x, i):
        a = 0
        for _ in range(dims[i]):
            a ^= edge(x, i)
            x = step(x, i)
        return a

    # Tree no seam. Centre cuts translate only the three loop coordinates.
    tr = 0
    for y in sites[1:]:
        i = next(i for i in range(3) if y[i])
        x = list(y)
        x[i] -= 1
        tr |= edge(tuple(x), i)
    mask = (1 << len(edges)) - 1
    faces = [edge(x, i) ^ edge(x, j) ^ edge(step(x, i), j) ^ edge(step(x, j), i)
             for x in sites for i in range(3) for j in range(i)]
    loops = [path(root, i) for i in range(3)]
    cycles = [sum(edge(x, j) for x in sites if x[j] == dims[j]-1)
              for j in range(3)]
    ctr = [sum(c for j,c in enumerate(cycles) if k>>j & 1) for k in range(8)]
    flip = [sum(edge(x, i) for x,i in edges if (v == x) != (v == step(x,i)))
            for v in sites[1:]]
    gauge = []
    for k in range(1 << len(flip)):
        g = 0
        for i, y in enumerate(flip):
            if k>>i & 1:
                g ^= y
        gauge.append(g)
    assert len(set(g & tr for g in gauge)) == len(gauge)
    assert all(not (g & a).bit_count() % 2 for g in gauge for a in loops+faces)
    assert all(not (c & a).bit_count() % 2 for c in ctr for a in faces)

    def sector(x):
        return sum(((a & x).bit_count() % 2) << j for j, a in enumerate(loops))

    assert [sector(s) for s in ctr] == list(range(8))
    ref = [x for x in range(mask+1) if not x & tr and sector(x) == 0]
    reps = [x ^ c for c in ctr for x in ref]
    assert set(reps) == set(x for x in range(mask+1) if not x & tr)
    assert len(ref) == (1 << (2*len(sites)-2))
    bits = np.array([j.bit_count() for j in range(mask+1)], np.int64)
    flux = np.array([sum((x & a).bit_count() % 2 for a in faces) for x in ref])
    diff = np.bitwise_xor.outer(np.array(ref), np.array(ref))
    dist = np.array([[bits[diff ^ (c ^ g)] for g in gauge] for c in ctr])
    return flux, dist, bits[np.bitwise_and.outer(np.arange(8),np.arange(8))]


def test():
    cases = terms = 0
    errors = []
    for dims in ((1,1,1),(2,1,1),(2,2,1),(3,1,1)):
        flux, dist, char = geometry(dims)
        walsh = 1-2*(char % 2)
        assert np.all(walsh @ walsh.T == 8*np.eye(8, dtype=int))
        for te,tm in ((2,3),(3,2),(4,5),(7,7),(10,6),(40,40)):
            # e^(-2 beta_e) = 1/te, e^(-2 beta_m) = 1/tm.
            # This is the exact Gauss sum divided by a common scalar.
            blocks = (float(te)**(-dist)).mean(axis=1) * (
                float(tm)**(-0.5*np.add.outer(flux,flux)))
            t = np.tensordot(walsh, blocks, axes=1)
            ev = np.linalg.eigvalsh(t)[:,::-1]
            assert ev.min() > -1.e-11 and ev[0,0] >= ev.max()-1e-11
            ev /= ev[0,0]
            # In-place normalization of the matrices always uses the initial root.
            t /= np.linalg.eigvalsh(t[0])[-1]
            evhalf = np.linalg.eigvalsh(np.mean(t @ t, axis=0))[::-1]
            for k in (2,4,12,20,64):
                # Q=T^2, R_f=T P_f T, nonzero spectrum through P_f T^2 P_f.
                a = ev**(2*k)
                b = evhalf**k
                eta = np.sum(a*a) - 8*(b @ b)
                err = max(np.sum((u-v)**2) for u in a for v in a)
                assert eta >= -1.e-10
                assert err <= 4*eta+2.e-9
                assert np.sum((a-b)**2) <= 2*eta+1.e-9
                # Independent full marked kernel tests on smaller layouts.
                if len(flux) <= 16 and k <= 4:
                    tot = np.tensordot(walsh, t, axes=1)/8
                    matrix = np.block([[tot[h^j] for j in range(8)] for h in range(8)])
                    q = np.linalg.matrix_power(matrix,2*k)
                    parts = []
                    for j in range(8):
                        a1=matrix[:,j*len(flux):(j+1)*len(flux)]
                        parts.append(np.linalg.matrix_power(a1 @ a1.T,k))
                    diff = q-sum(parts)
                    assert diff.min()>=-2.e-13
                    eta2 = np.sum(q*q)-sum(np.sum(v*v) for v in parts)
                    assert isclose(eta2,eta,abs_tol=5.e-10)
                    assert (np.sum(diff*diff)+sum(np.sum(x*y) for i,x in enumerate(parts)
                            for j,y in enumerate(parts) if i!=j) <= eta+5.e-10)
                    terms += 1
                if eta>1.e-10:
                    errors.append(err/eta)
                cases += 1
    assert cases == 120 and terms == 36
    print("finite Z2 Gauss spectra, 8 characters", cases,
          "full marked kernels", terms, "max squared pair error / eta %.8f"%max(errors))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    test()
