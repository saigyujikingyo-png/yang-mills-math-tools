"""Finite exact checks for the independent return audit. Standard library only."""
from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import prod
from pathlib import Path
from random import Random

HERE = Path(__file__).resolve().parent
YM = {
    "RG/PathActions.lean": ("ee960e9ac23b6aa3b1326d7cfe9beb7aa38921f2531401d63d7e920644448805", "def kept", "def clipped"),
    "Lattice/Site.lean": ("daf78e4bd02a72954fba53a309d4ae9f636cddfa5505a0ab71e3177a2007e58c", "def separation"),
    "FullVolume/Ray/Veer.lean": ("414731fbf51aa57558e5a9522c2dde38bf6ee4c7a3e5dddcfedc777a76e68e27", "structure Fold", "funds", "covers"),
    "FullVolume/Sym/Chill.lean": ("8ab07902f42817eaf176867b22d90b25b9199325ec88b5ab7070f6f6991c63b6", "structure SectorOn", "lineE", "lineK"),
    "FullVolume/Table/Atlas.lean": ("c10ec31edfef6f9f0915f44137b67cf186aedec4cfba274b76397ac2384f061c", "abbrev normedWidth", "def fromLambda", "lemma priced"),
    "FullVolume/Table/Vola.lean": ("b1e0a9fbfbbe90ab4673c39176c5c5489d858ddce29de2c99c5afa73f33ac7de", "lemma stamped", "def teacher"),
    "FullVolume/Table/Mirth.lean": ("e9aab88714e76e0ce6a65ef84baa0d492dbd3dd01b8b6eb9814c90ac04d95239", "lemma tours", "Pass.priced"),
    "FullVolume/Table/Aces.lean": ("805b3c218c521302d8b144faba37b174889ddb0bacdba58410b92006933f7436", "lemma espy", "lemma income"),
    "FullVolume/Table/Whiz.lean": ("3bda808afbe6174f05c1dd92208129613be5f7a6c6a56a2f1ef71557bc5e3caa", "lemma instruct", "Tent.columns"),
    "FullVolume/Gain/Motion.lean": ("28b933c4b9eef2a5f7cdf2df7406281d68451967db20dfe79107ebc111b17acc", "lemma bootP"),
    "FullVolume/Gain/Rate.lean": ("2ff7156aa747260ae66388058c384f81d589867600f882bc582158fc91ad560e", "lemma incomeP", "lemma roundTrip", "lemma exitP"),
}
SOURCES = {
    "physical-bend104/FOLD.md": "51c1273c89f3b3436b50685f15b985a02165845d96a775e4874c6ad2946a03bc",
    "physical-bend104/RETURN.md": "bf897a9158c93f543551941110a9e5c6c29e624fc0dc609f839a3702323bb2f4",
    "physical-curvature104/README.md": "e1e101b8025d23804f5a8cd80d6c48350a5bc7fecefa46e073cc22b78d3e6d55",
    "physical-firstaudit104/README.md": "fb6a1f964a27ca5bc8cf357b8bb530215192103d44f3ff1b1d4ce00d77ffc364",
}


def sources(root):
    for name, expected in SOURCES.items():
        path = HERE.parent / name
        digest = sha256(path.read_bytes()).hexdigest() if path.exists() else "missing"
        # Other handoff folders can be updated independently.
        print(name, "match" if digest == expected else "version changed", digest)
    if root:
        for name, (fingerprint, *tokens) in YM.items():
            content = (root / name).read_bytes()
            assert sha256(content).hexdigest() == fingerprint, name
            assert all(t.encode() in content for t in tokens), name
        print("YM texts and fingerprints", len(YM))


def ring():
    rng = Random(104)
    total = nontrivial = 0
    for k in (2, 3, 4):
        for scale in (1, 10**4):
            for _ in range(64):
                a = [scale - 1 + rng.randrange(4) for _ in range(4)]
                b = [scale - 1 + rng.randrange(4) for _ in range(4)]
                configs = list(product(range(2), repeat=2*k))
                weights = [prod(a[2*w[i]+w[i+1]]*b[2*w[i+1]+w[(i+2) % (2*k)]]
                                for i in range(0, 2*k, 2)) for w in configs]
                mass = sum(weights)
                if not mass:
                    continue
                marg = [[sum(v for w, v in zip(configs, weights) if w[i] == bit)
                         for bit in range(2)] for i in (0, 1)]
                one = sum(a[2*x+y]*b[2*y+x] for x, y in product(range(2), repeat=2))
                err_num = sum(abs(v*mass**(2*k-1)-prod(marg[i % 2][bit] for i, bit in enumerate(w)))
                              for w, v in zip(configs, weights))
                rhs = mass**(2*k)-(16*k+1)*err_num
                assert one**k*mass**(2*k-1) >= rhs
                total += 1
                nontrivial += rhs > 0 and one**k < mass
    assert nontrivial
    print("ring examples, positive lower bound with S^k < L", total, nontrivial)


def trans(a):
    return list(zip(*a))


def mul(a, b):
    return [[sum(x*y for x, y in zip(r, c)) for c in trans(b)] for r in a]


def gram(a):
    return mul(trans(a), a)


def det(a):
    if not a:
        return F(1)
    return sum((-1)**i*x*det([r[:i]+r[i+1:] for r in a[1:]])
               for i, x in enumerate(a[0]))


def matrix():
    # Six face coordinates, three transverse ones. Removing a row can
    # introduce a nonzero mixed term even when the old covariance is exact.
    rows = [[F(x) for x in r] for r in ((1, 0, 1), (0, 1, 1), (1, 1, 0),
                                          (2, -1, 0), (1, 2, -2), (-1, 0, 3))]
    identity = [[F(i == j) for j in range(6)] for i in range(6)]
    extra = [[F(z) for z in r] for r in ((1, 0, -1, 1, 1, 1), (0, 1, 1, -1, 2, -1))]
    m = gram(identity + extra)
    k = mul(trans(rows), mul(m, rows))
    # M <= c I by the Hilbert-Schmidt bound. Downgrade h directions
    # from coefficient 1 to 1/16 and drop one additional row.
    c = 1 + sum(x*x for r in extra for x in r)
    for h in (0, 1, 2):
        for bad in combinations(range(6), h):
            weak = [[x / (4 if i in bad else 1) for x in r] for i, r in enumerate(identity)]
            mf = gram(weak + extra[:1])
            kf = mul(trans(rows), mul(mf, rows))
            dk = [[x-y for x, y in zip(a, b)] for a, b in zip(k, kf)]
            if h+1 < 3:
                for ii, jj in product(combinations(range(3), h+2), repeat=2):
                    assert det([[dk[i][j] for j in jj] for i in ii]) == 0
            assert 0 < det(kf) <= det(k) <= (16*c)**(h+1)*det(kf)
    v = [[F(1)], [F(-1)]]
    bend = [[F(1)], [F(1)]]
    assert mul(trans(v), bend) == [[0]]
    assert mul(trans(v), mul([[F(1), F(0)], [F(0), F(1, 4)]], bend)) == [[F(3, 4)]]
    for bound in (1, 2, 3, 16, 64):
        for j in range(1, bound+1):
            assert j >= F(j, 4) + F(1, 4) + F(j*j, 2*bound)
    print("rank cost and lost orthogonality checked")


def five():
    def rat(z, coeffs, power):
        a, b, c, star, d = coeffs
        if power == 1:
            return d*(z+a), z+star
        return d*(z+a)*(z+b), (z+c)**2

    def err(z):
        u, v = rat(z, c0, power)
        x, y = rat(z, c1, power)
        return u*y - x*v

    def lagrange(z, nodes):
        return sum(err(x)*prod((z-y)/(x-y) for y in nodes if x != y) for x in nodes)

    c0 = tuple(map(F, (1, 2, 3, 4, 5)))
    c1 = tuple(map(F, (-2, 7, 9, 8, 2)))
    for power in (1, 2):
        for ell in (16, 100, 10**4):
            nodes = [F(r*ell*ell, 4) + F(1, 7) for r in range(1, 6)]
            z = F(ell, 4) + F(1, 7)
            assert err(z) == lagrange(z, nodes)
            if power == 2:
                assert err(z) != lagrange(z, nodes[:4])
            a, b, c, star, _ = c0
            t = (z+a)/(z+star)
            assert ((z+a)*(z+b)/(z+c)**2 ==
                    t*(1+(b-star)/(a-star)*(t-1))/(1+(c-star)/(a-star)*(t-1))**2)
    print("five nodes recover the rational difference, four can fail")


def widths():
    assert F(17, 20)-F(2, 256) > F(33, 40)
    assert F(23, 20)+F(2, 256) < F(47, 40)
    assert F(33, 40)-F(6, 256) >= F(3, 4)
    assert F(47, 40)+F(6, 256) <= F(4, 3)
    assert F(12, 256)/F(3, 4) < 1
    assert F(3, 4)**2 >= F(1, 2) and F(4, 3)**2 <= 2
    assert 4*F(1, 32)-F(1, 10) == F(1, 40)
    for nu, first, second, gap in ((F(1, 32), 3, 19, F(1, 160)),
                                    (F(3, 256), 8, 51, F(3, 1280))):
        assert F(1, 10)-first*nu == F(1, 160)
        assert F(1, 10)-(first+1)*nu < 0
        assert F(3, 5)-second*nu == gap
        assert F(3, 5)-(second+1)*nu < 0
        for k in range(1, second+1):
            # Dynamic programming over all derivative compositions.
            weights = [F(0)]
            for r in range(1, k+1):
                weights.append(max(weights[r-i] + max(F(0), i*nu-F(1, 10))
                                   for i in range(1, r+1)))
            assert weights[-1] == max(0, k*nu-F(1, 10))
            assert F(1, 2)-weights[-1] == min(F(1, 2), F(3, 5)-k*nu)
            assert F(11, 10)-k*nu > F(1, 2)-weights[-1]
        print("width, individual orders, residual orders, margin", nu, first, second, gap)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--ym", type=Path)
    sources(parser.parse_args().ym)
    widths()
    ring()
    matrix()
    five()
    print("PASS")
