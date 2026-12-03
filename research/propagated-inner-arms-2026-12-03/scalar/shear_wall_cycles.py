"""Cycle affinities of opposite Wilson bands and the historical spatial budget."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations_with_replacement
import argparse
import json
from math import sqrt
from pathlib import Path
from statistics import mean, stdev

import numpy as np
from scipy.special import ive
from scipy.stats import t as student


BASE = Path(__file__).resolve().parent


def budget(raw=False):
    def read(part):
        return json.loads((BASE / ("mixed_paired_spatial_resumed_"+part+".json")).read_text())
    a, b = read("discrimination"), read("remainder")
    assert a["raw_hash_by_old_extra_coupled_folder"] == b["original_input_sha256"]
    if raw:
        for key, digest in b["original_input_sha256"].items():
            paths = sorted((BASE/key).glob("root[0-9][0-9].csv.gz"))
            assert len(paths) == 24
            h = sha256()
            for path in paths:
                h.update(path.read_bytes())
            assert h.hexdigest() == digest
    assert a["tree_first_chords"] == 2*12**3+1
    cost = (1-sqrt(.94636))/a["tree_first_chords"]
    roots = []
    for j, (x, y) in enumerate(zip(a["roots"], b["roots"], strict=True)):
        assert x["root"] == y["root"] == j and x["rank"] == y["rank"]
        old, rem = (r["fine"]["full"]["coupled_weight_2"] for r in (x, y))
        roots.append(mean(old["linear"])+mean(rem["residual_upper"]))
    assert len(roots) == 24
    se = stdev(roots)/sqrt(len(roots))
    up = mean(roots)+student.ppf(.95, 23)*se
    assert abs(up-b["summary"]["coupled_weight_2"]["H_upper"]["upper95"]) < 1e-16
    return dict(roots=len(roots), per_chord=round(cost, 16), working_upper=round(up, 16),
                factor=round(up/cost, 8))


def sing(law):
    assert law.min() >= 0 and abs(law.sum()-1) < 2e-12
    return np.linalg.svd(np.sqrt(law), compute_uv=False)**2


def cycles(t):
    return np.array([np.linalg.norm(t, k) for k in (2, 3, 4, 8, np.inf)])


def bands(t, center, n, w):
    """Keep both physical endpoints of each band. Integer n is the full circumference."""
    r, vectors = np.linalg.eigh(t)
    assert r[0] > -1e-13
    T = t/r[-1]
    v = abs(vectors[:, -1])
    np.testing.assert_allclose(T@center, center@T, atol=2e-14)
    np.testing.assert_allclose(center@center, center, atol=2e-14)
    r = np.linalg.eigvalsh(T@center).clip(0, 1)
    r[-1] = 1.
    def weights(j):
        z = r**j
        return z/z.sum()
    g = n//2-w
    m = 2*g
    assert n%2 == 0 and g > 0
    Lm, Ln = (sum(r**i) for i in (m, n))
    P = np.linalg.matrix_power(T, w)
    G = center@np.linalg.matrix_power(T, g)
    law = np.einsum("ab,bc,cd,da->abcd", P, G, P, G)/Ln
    band = P*np.outer(v, v)
    ref = np.einsum("ab,cd->abcd", band, band)
    q = G/np.outer(v, v)
    left = ref*q[None,:,:,None]**2/Lm
    right = ref*q[:,None,None,:]**2/Lm
    B = Ln/Lm
    np.testing.assert_allclose(np.sqrt(left*right), B*law, atol=1e-14)
    overlap = np.sqrt(left*law).sum()
    assert overlap+1e-12 >= sqrt(B)
    dim = len(r)
    def endpoints(J):
        return J.reshape(dim**2, dim**2)
    origin = cycles(weights(n))
    read = cycles(sing(endpoints(law)))
    earlier = cycles(weights(m))
    np.testing.assert_allclose(cycles(sing(endpoints(left))), earlier, atol=3e-13)
    np.testing.assert_allclose(cycles(sing(endpoints(right))), earlier, atol=3e-13)
    assert np.all(read <= origin+2e-12)
    assert np.max(abs(read-earlier)) <= 2*sqrt(2*max(0,1-sqrt(B)))+2e-12
    # Local channels that merge labels on each of the two sides.
    idx = np.arange(dim**2)
    agg = np.eye(dim)[(idx//dim+idx%dim)%dim]
    reduced = cycles(sing(agg.T@endpoints(law)@agg))
    assert np.all(read <= reduced+2e-12)
    # Two pairs, four histories. Check the swap without using singular values.
    h = np.sqrt(endpoints(law))
    assert abs(np.sum((h@h.T)**2)-read[0]**2) < 2e-12
    affinity = np.sqrt(law*ref).sum()
    assert read[-1]+1e-12 >= affinity**2 >= 1/(Ln*Lm**2)-1e-12
    return {"n":n, "width":w, "purity":round(origin[0]**2, 12),
            "band_swap":round(read[0]**2, 12), "vacuum":round(origin[-1], 12),
            "band_best_product_squared":round(read[-1], 12),
            "gap_trace_ratio":round(B, 12)}


def fixtures():
    # SU(2) one magnetic ring in the class basis, finite quadrature.
    dim, beta = 10, 8.
    i = np.arange(1, dim+1)
    theta = np.pi*i/(dim+1)
    table = np.sqrt(2/(dim+1))*np.sin(np.outer(theta, i))
    half = np.exp(.35*np.cos(theta)/2)
    ring = (half[:,None]*table*(ive(i, beta)/ive(1, beta))**4)@(table.T*half)
    assert np.min(ring) > 0
    labels = np.arange(16)
    spins = 1-2*((labels[:,None]>>np.arange(4))&1)
    z = np.column_stack([spins[:,0], spins[:,1:]*np.exp(.12*spins[:,:1])])
    t = np.exp(.4*(z@z.T))
    center = np.mean([np.eye(16)[labels^(u<<1)] for u in range(8)], axis=0)
    return {"class_ring": [bands(ring, np.eye(dim), n, w) for n,w in [(8,1),(16,2),(32,3)]],
            "projected": [bands(t,center,n,w) for n,w in [(6,1),(10,2),(12,3)]]}


def reconstruction():
    # The first coordinate is the retained wall, the second is refreshed.
    # A tiny persistence is added to the refreshed coordinate.
    n = 16
    ans = []
    for r in (F(1, 3), F(9, 10)):
        for v in (F(0), F(1, 8), F(1, 2)):
            wall = [F(1), r**n]
            full = [x*y for x in wall for y in (1, v**n)]
            def normalized(w):
                return np.array([float(x/sum(w)) for x in w])
            true = normalized(full)
            direct = normalized(wall)
            # Reconstruct a pair of independent uniform hidden signs.
            corr = 2*v**(n//2)/(1+v**n)
            tv = corr/2
            assert np.all(cycles(direct)-cycles(true) <= 2*sqrt(2*float(tv))+1e-14)
            ans.append(dict(wall=str(r), hidden=str(v), tv=str(tv)))
    return ans


def sorted_check():
    # Exact counts on all partitions of 12 with <=5 parts, including zeros.
    laws = [list(reversed(y)) for y in combinations_with_replacement(range(13), 5)
            if sum(y)==12]
    count = 0
    for a in laws:
        for b in laws:
            dist = sum((x-y)**2 for x,y in zip(a,b))
            # Wasserstein distance of the size-biased node measures, in units 1/144.
            cost = sum(abs(sum(x for x in a if x>t)-sum(x for x in b if x>t))
                       for t in range(12))
            assert dist <= 3*cost
            if all(sum(a[:i]) >= sum(b[:i]) for i in range(6)):
                assert dist <= sum(x*x for x in a)-sum(y*y for y in b)
            count += 1
    return count


def posterior():
    # No information until one right parity is disclosed after both left ones.
    from itertools import product
    paths = {}
    for x, y, u, v in product(range(4), repeat=4):
        def mass(i, j):
            return F(4+3*(-1)**((i^j).bit_count()), 64)
        path = tuple((k>>s)&1 for s in (0, 1) for k in (x,u,y,v))
        paths[path] = mass(x,y)*mass(u,v), mass(x,v)*mass(u,y)
    assert sum(p for p,q in paths.values()) == sum(q for p,q in paths.values()) == 1
    old, last = {():F(0)}, F(1)
    previous = {():(F(1),F(1))}
    loss = []
    for i in range(1,9):
        cells = {}
        for key,(p,q) in paths.items():
            a,b = cells.get(key[:i],(F(0),F(0)))
            cells[key[:i]] = a+p,b+q
        new = {key:(p-q)/(p+q) for key,(p,q) in cells.items()}
        b = sum(2*p*q/(p+q) for p,q in cells.values())
        inc = sum((p+q)*(new[key]-old[key[:-1]])**2/2 for key,(p,q) in cells.items())
        assert last-b == inc
        conditional = F(0)
        for key,(p,q) in previous.items():
            t = p/(p+q)
            pairs = [(cells[key+(bit,)][0]/p, cells[key+(bit,)][1]/q) for bit in (0,1)]
            keep = sum(f*g/(t*f+(1-t)*g) for f,g in pairs)
            af = sum(sqrt(f*g) for f,g in pairs)
            odds = [f/g for f,g in pairs]
            ratio = sqrt(max(odds)/min(odds))
            assert keep+1e-12 >= af**2 >= 4*ratio/(1+ratio)**2-1e-12
            conditional += 2*p*q/(p+q)*keep
        assert conditional == b
        previous = cells
        loss.append(str(inc/last))
        old,last = new,b
    aff = sum(sqrt(p*q) for p,q in paths.values())
    assert last <= aff+1e-13 and aff**2 <= last+1e-13
    assert last < 1 and loss[:6] == ["0"]*6 and loss[6] != "0"
    return dict(relative_losses=loss, overlap=str(last), swap=round(aff, 10))


def obstruction():
    # D=2^n independent signs of eigenvalue 1/2, computed without allocating states.
    out = []
    for n,w in [(32,2),(64,4),(128,6),(256,8)]:
        D = 2**n
        g = n//2-w
        r = F(1, 2)
        u = (1+r**(2*n))/(1+r**n)**2
        corr = (r**g+r**(n-g))/(1+r**n)
        pair = 1-corr**2/2
        assert D*(1-pair) >= F(4**w, 8)
        assert D*(1-u) < 2
        out.append({"n": n, "width":w, "purity_loss_rate":round(float(D*(1-u)), 9),
                    "closest_pair_exponent_lower":str(D*(1-pair))})
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--raw",action="store_true",help="also rehash 72 original archives")
    args=p.parse_args()
    result = dict(stage265=budget(args.raw), tests=fixtures(), reconstruction=reconstruction(),
                  sorted_pairs=sorted_check(), same_circle=obstruction(), posterior=posterior())
    print(json.dumps(result, ensure_ascii=False, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
