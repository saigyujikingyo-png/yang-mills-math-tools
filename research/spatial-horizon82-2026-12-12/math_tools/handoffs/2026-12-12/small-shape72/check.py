"""Checks for small-shape72. Needs Python and NumPy, no network."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import re
import numpy as np
import certificate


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
    assert sorted(numbers) == list(range(1049, 1086)), sorted(numbers)
    print("equations", len(numbers), "local links", len(targets))


def grid(shape):
    return np.array(list(product(*(2*np.pi*np.fft.fftfreq(n) for n in shape))))[1:]


def omega(x):
    return 2*np.arcsinh(.5*np.sqrt(x))


def derivatives(shape):
    p = grid(shape)
    u = np.sum(4*np.sin(.5*p)**2, axis=1, keepdims=True)
    v = u*(u+4)
    t = u+2
    w1 = v**(-.5)
    w2 = -t*v**(-1.5)
    w3 = (2*t*t+4)*v**(-2.5)
    w4 = -6*t*(t*t+6)*v**(-3.5)
    a, b = 2*np.sin(p), 2*np.cos(p)
    D = -.5*np.sum(w1*b+w2*a*a, axis=0)
    A = np.sum(w4*a**4+6*w3*a*a*b+w2*(3*b*b-4*a*a)-w1*b, axis=0)/24
    B = np.zeros((3, 3))
    C = np.zeros_like(B)
    for i, j in combinations(range(3), 2):
        x, y = a[:, i]**2, a[:, j]**2
        z, t = b[:, i], b[:, j]
        B[i, j] = .25*np.sum(w4[:, 0]*x*y+w3[:, 0]*(x*t+y*z)+w2[:, 0]*z*t)
        C[i, j] = -np.sum(w4[:, 0]*x*y)/24
    return D, A, B, C


def nodes(upper):
    s, w = np.polynomial.legendre.leggauss(16)
    pieces = int(np.ceil(upper))
    x = (np.arange(pieces)[:, None]+.5*(s+1))*upper/pieces
    return x.ravel(), np.tile(w, pieces)*upper/pieces  # both signs included


def axis(shape):
    n, m, k = shape
    s, w = nodes(n*np.pi)
    q = lambda m: 4*np.sin(np.pi*np.arange(m)/m)**2
    u = np.add.outer(q(m), q(k)).ravel()[1:]
    R = n*omega(u[:, None]+4*np.sin(s/(2*n))**2)
    B = .5/np.sinh(R/2)**2
    z = np.sin(np.pi*np.arange(n)/n)
    return np.sum(z/(1+z*z)**1.5)/(2*n) - np.sum(B@w)/(4*np.pi)


def axis_checks():
    count = 0
    for shape in ((4, 4, 4), (15, 7, 8), (5, 12, 4), (4, 4, 16),
                  (4, 10, 25), (7, 12, 13), (8, 16, 16), (5, 5, 21)):
        D = derivatives(shape)[0]
        for i in range(3):
            n, j, k = order = shape[i:]+shape[:i]
            v = D[i]/n
            assert abs(axis(order)-v) < 2.e-11, (order, v, axis(order))
            if n >= max(j, k):
                assert v > .02
            if 3*n <= max(j, k):
                assert v < -.01
            if 2*n <= min(j, k):
                assert v < -.002
            count += 1
    print("direct sum and axis integral checks", count)


def shape_check():
    s, w = nodes(52.)
    u = 2*np.pi*np.arange(-11, 12)
    y = np.array(list(product(u, u)))
    y = y[np.any(y != 0, axis=1)]
    R = np.sqrt(np.sum(y*y, axis=1)[:, None]+s*s)
    B = .5/np.sinh(R/2)**2
    h = R**3 + (np.sum(y**4, axis=1)[:, None]+s**4)/R
    K = np.pi/12+np.sum((B/np.tanh(R/2)*h)@w)/(96*np.pi)
    D = .15052330629383864
    A, B = -.0007244423476435429, .006395043028028036
    diff = []
    coeff = []
    for n in (8, 16, 32, 64):
        d, a, b, c = derivatives((n,)*3)
        err = [abs(n*n*(D-d[0]/n)-K),
               abs(a[0]/n**3-A), abs(b[0, 1]/n**3-B)]
        diff.append(err)
        coeff.append(c[0, 1]/n**3)
    ratios = np.array(diff[-2])/diff[-1]
    slope = (coeff[-1]-coeff[-2])/np.log(2)
    target = 1/(48*np.pi**2)
    assert .27 < K < 1
    assert np.all((ratios > 3.6) & (ratios < 4.4)), ratios
    assert abs(slope/target-1) < .015, (slope, target)
    print("cube K", f"{K:.10f}", "error ratios", np.round(ratios, 5),
          "commutator log ratio", f"{slope/target:.6f}")


def matrix_check(c, compare_slope):
    # q_i = -i c_i.sigma/2, with ad(q_i) the real cross-product matrix.
    shape = (5, 6, 7)
    X = -1j*np.array([[[0, -z, y], [z, 0, -x], [-y, x, 0]] for x, y, z in c])
    p = grid(shape)
    unperturbed = omega(np.sum(4*np.sin(.5*p)**2, axis=1))[:, None]
    phase = np.exp(1j*p)

    def diff(scale):
        shifts = np.zeros((len(p), 3, 3), dtype=complex)
        for k, x in enumerate(X):
            eig, basis = np.linalg.eigh(x)
            R = (basis*np.exp(1j*scale*eig))@basis.conj().T
            shifts += phase[:, k, None, None]*R
        values = np.linalg.eigvalsh(6*np.eye(3)-shifts-shifts.conj().transpose(0, 2, 1))
        return np.sum(omega(values)-unperturbed)

    D, A, B, C = derivatives(shape)
    sq = X@X
    quad = -np.dot(D, np.trace(sq, axis1=1, axis2=2)).real
    pure = np.dot(A, np.trace(sq@sq, axis1=1, axis2=2)).real
    spin = mixed = 0.
    for i, j in combinations(range(3), 2):
        mixed += B[i, j]*np.trace(sq[i]@sq[j]).real
        spin += C[i, j]*np.linalg.norm(X[i]@X[j]-X[j]@X[i])**2
    errors = []
    for t in (.18, .09, .045, .0225):
        residual = (diff(t)-quad*t*t)/t**4 - (pure+mixed)
        assert abs(residual) > .5*spin > 0
        errors.append(abs(residual-spin))
        assert errors[-1] < 2*t*t
    ratios = np.array(errors[:-1])/errors[1:]
    if compare_slope:
        assert np.all((ratios > 3.7) & (ratios < 4.3)), (ratios, errors)
    print("noncommuting SU(2) correction", f"{spin:.9f}",
          "remainder ratios", np.round(ratios, 6))


def main():
    parser = ArgumentParser()
    parser.add_argument("--source-root", type=Path)
    parser.add_argument("--standalone", action="store_true")
    args = parser.parse_args()
    check_text(args.standalone)
    if args.source_root:
        for name, expected in SOURCE.items():
            actual = sha256((args.source_root/name).read_bytes()).hexdigest()
            assert actual == expected, (name, actual)
        print("checked OpenAI-YM source files", len(SOURCE))
    certificate.check()
    axis_checks()
    shape_check()
    matrix_check(np.array([[1., .1, .04], [-.3, .97, .04], [.27, -.4, -.8]]), False)
    matrix_check(np.array([[1., .2, .1], [.1, .41, .1], [-.1, .2, .2]]), True)
    print("small-shape72 checks passed")


if __name__ == "__main__":
    main()
