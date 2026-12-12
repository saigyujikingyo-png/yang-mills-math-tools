"""Independent checks for the end bridges, timing and scalar action."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import re
from fractions import Fraction as F
from math import factorial

import numpy as np


SOURCE = {
    "YM/Lattice/Scale.lean":
        "d395395835175af3aa44016340d78419345d5c92fcda42a1f6be7c8d11efd6b1",
    "YM/Wilson/Law.lean":
        "8ed074914398a6fe8202cd4bf6ed72e1d8d5263375269c67dc7da1df91bd365c",
    "YM/Gauge/MatrixGroup.lean":
        "6f711c96a30764ead7e4ceced4fd76a18c3ee307879945699b5059f3361a59d8",
}
ROOT = Path(__file__).resolve().parent


def check_text(standalone):
    numbers = []
    targets = set()
    for name in sorted(ROOT.glob("*.md")):
        text = name.read_text()
        numbers += [int(s) for s in re.findall(r"\\tag\{([0-9]+)\}", text)]
        for lhs, rhs in ((r"\(", r"\)"), (r"\[", r"\]"), ("{", "}"),
                         (r"\begin{split}", r"\end{split}")):
            assert text.count(lhs) == text.count(rhs), (name, lhs, rhs)
        for ref in re.findall(r"\[[^\]\n]+\]\(([^()\n]+)\)", text):
            if ref.startswith(("https://", "http://")):
                continue
            if standalone and ref.startswith("../"):
                continue
            target = ROOT / ref.split("#")[0]
            assert target.is_file(), (name, target)
            targets.add(target)
    assert sorted(numbers) == list(range(1274, 1299)), sorted(numbers)
    print("equations", len(numbers), "local links", len(targets))


def gaussian():
    rng = np.random.default_rng(1278)
    curl = rng.normal(size=(11, 19))/4
    q = curl.T@curl + 0.012**2*np.eye(19)
    eig, basis = np.linalg.eigh(q)
    omega = 2*np.arcsinh(np.sqrt(eig)/2)
    g = (basis*np.sinh(omega))@basis.T
    identity = np.eye(len(q))
    r = np.linalg.inv(identity + q/2 + g)
    cov = np.linalg.inv(2*g)
    assert np.linalg.norm(g - (identity + q/2 - r)) < 1e-11
    assert np.linalg.norm(cov - r@cov@r.T - r) < 1e-9
    assert np.linalg.eigvalsh(2*cov@(identity-r)).max() <= 1 + 1e-11
    assert np.linalg.eigvalsh(curl@cov@curl.T).max() <= 1 + 1e-11
    assert abs(np.linalg.slogdet(r)[1] + omega.sum()) < 1e-10
    rho = F(9, 20)
    assert 3*rho/2 - F(2, 3) == F(1, 120)
    assert min(3*F(1, 2)/2, F(7, 10)) == F(7, 10)

    # Quaternionic Wilson face, U_e=exp(s p_e), right tangent w_e.
    # The first mixed coefficient in the norm need not vanish pointwise.
    p, w = rng.normal(size=(2, 4, 3))
    signs = np.array([1, 1, -1, -1])
    frames = np.array([[1, 1, 1], [1, -1, -1],
                       [-1, 1, -1], [-1, -1, 1]])
    def cross(w):
        c0 = signs@w
        c1 = np.cross(p, w).T@signs
        for i in range(4):
            for j in range(i+1, 4):
                c1 += signs[i]*signs[j]*(np.cross(p[i], w[j])
                                         + np.cross(w[i], p[j]))
        return c0@c1
    vals = [cross(w*f) for f in frames]
    assert abs(vals[0]) > 0.01 and abs(sum(vals)) < 1e-12
    print("stationary kernel and colour cancellation", round(vals[0], 6))


def quadrature(k):
    t, wt = np.polynomial.legendre.leggauss(k)
    return (1+t)/2, wt/2


def axial(n, b, c):
    # Raw finite spectra.  Subtract frequencies by the half-angle
    # identity to retain the second order correction near s=0.
    p, q, r = (np.arange(k)*(2*np.pi/k) for k in (n, b, c))
    base = (4*np.sin(q[:, None]/2)**2 + 4*np.sin(r/2)**2).ravel()
    p = p[:, None]
    v = base + 4*np.sin(p/2)**2
    def potential(s):
        d = 2*np.pi*s/n
        u = base + 4*np.sin((p+d)/2)**2
        diff = 4*np.sin(p+d/2)*np.sin(d/2)
        return 4*np.arcsinh(diff/(np.sqrt(u*(v+4))+np.sqrt(v*(u+4)))).sum()
    return potential


def integrals(shape, order=80, check_action=False):
    t, weights = quadrature(order)
    n, b, c = shape
    ell = np.pi*np.sqrt(n*b*c)/n
    w = axial(*shape)
    s = t*t/2
    measure = 2*ell*weights*t
    val = np.array([w(x) for x in s])
    ref = 4*np.pi*s*(1-s)/n
    assert np.min(val - ref) > -2e-15
    time = measure@(2*val)**(-0.5)
    action = measure@np.sqrt(2*val)
    if check_action:
        coeff = measure@((2*ref)**(-1.5)-(2*val)**(-1.5))/2
        assert coeff > 0
        def second(e):
            left, right = 0., .5
            for _ in range(64):
                mid = (left + right)/2
                if w(mid) > e:
                    right = mid
                else:
                    left = mid
            points = left + (0.5-left)*t*t
            ue = np.array([w(x)-e for x in points])
            shifted = (1-2*left)*(measure@np.sqrt(2*ue))
            return (shifted-action+e*time)/(e*e)
        rich = 2*second(.0005)-second(.001)
        assert abs(rich/coeff-1) < 1e-5, (coeff, rich)
        print("action e^2 term", coeff, "versus shifted quadrature", rich)
    return time


def timing():
    for shape in [(4, 5, 6), (8, 12, 12)]:
        t = integrals(shape, check_action=True)
        assert t < np.pi*np.sqrt(2*np.pi*shape[1]*shape[2])/4
    for n in [16, 32, 64]:
        corr = n*n*(integrals((n, 1, 1))/(np.pi*np.sqrt(2*np.pi)/4)-1)
    assert abs(corr + np.pi**2/96) < .0001
    print("axial mode correction", corr)
    for shape, sense in [((8, 12, 12), 1), ((4, 128, 128), -1)]:
        n, p, q = shape
        times = (integrals(shape), integrals((p, n, q)))
        assert sense*(times[0]-times[1]) > 0
        print("time ordering", shape, times)
    # Rigorous rational part of the first shape comparison.
    pi = F(314, 100)
    for x, den in [(4*pi/3, 60), (16*pi/15, 28)]:
        assert sum(x**k/factorial(k) for k in range(11)) > den
    assert 1+320/(3*pi*pi)*F(60, 59)**2*F(28, 27**2) < F(3, 2)


def continuum():
    # One octant with a radial coordinate along the maximal component.
    t, w = quadrature(64)
    def coefficient(n):
        x = t[:, None, None]
        s = np.pi*x/2
        square = (np.sin(s)**2 + np.sin(s*t)**2
                  + np.sin(s*t[:, None])**2)
        rad = n*np.arcsinh(np.sqrt(square))
        return 3*n**3/4*np.einsum("i,j,k,ijk", w, w, w, x*x/np.sinh(rad)**2)
    corr = np.array([n*n*(coefficient(n)-1/6) for n in (10, 20, 40)])
    extrap = (4*corr[-1]-corr[-2])/3
    target = 2*np.pi**2/45
    assert np.all(np.diff(corr) < 0)
    assert abs(extrap-target) < 0.0004, (corr, extrap, target)
    print("transverse integral correction", extrap, "versus", target)
def main():
    if not __debug__:
        raise SystemExit("run with assertions enabled")
    parser = ArgumentParser()
    parser.add_argument("--source-root", type=Path)
    parser.add_argument("--standalone", action="store_true")
    args = parser.parse_args()
    check_text(args.standalone)
    if args.source_root:
        for name,expected in SOURCE.items():
            actual = sha256((args.source_root/name).read_bytes()).hexdigest()
            assert actual==expected, (name,actual)
        print("checked OpenAI-YM source files",len(SOURCE))
    gaussian()
    timing()
    continuum()
    print("small-shape77 checks passed")


if __name__ == "__main__":
    main()
