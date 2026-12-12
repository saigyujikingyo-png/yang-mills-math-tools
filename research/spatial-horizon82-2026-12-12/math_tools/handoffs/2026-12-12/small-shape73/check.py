"""Independent checks of the discrete oscillator, magnetic sum, and cluster coefficients."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import re
import numpy as np
import magnetic
import runproof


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
    assert sorted(numbers) == list(range(1086, 1143)), sorted(numbers)
    print("equations", len(numbers), "local links", len(targets))


def oscillator(s, v, m):
    # Independent sampled kernels, including the midpoint rather than
    # averaging the endpoint covariances. No explicit return formula is used.
    z = np.linspace(-14., 14., 401)
    dz = z[1]-z[0]
    diff = (z[:, None]-z)**2
    def conv(c):
        return np.exp(-diff/(2*c))*dz/np.sqrt(2*np.pi*c)
    def data(q):
        cov = 1+m*q*q
        hess = s+v*q
        omega = 2*np.arcsinh(.5*np.sqrt(cov*hess))
        b = np.sinh(omega)/cov
        psi = np.sqrt(dz)*(b/np.pi)**.25*np.exp(-.5*b*z*z)
        M = np.exp(-.25*hess*z*z+.25*omega)
        return cov, psi, M
    def cross(q, r):
        _, _, M = data(q)
        _, psi, N = data(r)
        return M*(conv(1+m*((q+r)/2)**2)@(N*psi))
    def half(q):
        cov, psi, M = data(q)
        return conv(cov/2)@(M*psi)
    def values(e):
        w = (cross(0,e)-cross(0,-e))/(2*e)
        dpsi = (data(e)[1]-data(-e)[1])/(2*e)
        dphi = (half(e)-half(-e))/(2*e)
        cost = 2*(1-data(-e/2)[1]@cross(-e/2,e/2))/e**2
        return np.r_[cost, dpsi@dpsi, dphi@dphi, w]
    result = (4*values(.001)-values(.002))/3
    w = result[3:]
    omega = 2*np.arcsinh(.5*np.sqrt(s))
    gamma_psi = (v*(2+s)/(s*(4+s)))**2/8
    gamma = (2*v/(s*(4+s)))**2/8
    target = np.array([gamma-m*np.tanh(omega/2)/4, gamma_psi, gamma])
    assert np.max(np.abs(result[:3]-target)) < 1.e-7, (s,result[:3],target)
    _, psi, M = data(0.)
    B = M[:,None]*conv(1)*M
    assert np.linalg.norm(B@psi-psi)<2.e-13
    assert abs(psi@w) < 2.e-10
    assert np.linalg.norm(B@w-np.exp(-2*omega)*w) < 1.e-10
    assert abs(w@w-gamma*np.exp(-2*omega)) < 2.e-10
    observed = w@np.linalg.solve(np.eye(z.size)-B+np.outer(psi,psi), w)
    assert abs(observed-gamma/np.expm1(2*omega)) < 2.e-10
    print("oscillator", s, "overlap curvature", f"{result[0]:.9g}",
          "reduced return", f"{observed:.9g}")


def cluster():
    # An interior degenerate cluster with two different possible splittings.
    rng = np.random.default_rng(734)
    n = 9
    levels = np.array([-1.4, -.6, .8, .8, .8, 1.6, 2.1, 2.3, 3.5])
    H = np.diag(levels)
    E = .8
    P = np.eye(n)[:,2:5]
    R = np.diag([1/(e-E) if e != E else 0 for e in levels])
    V,T,U = [a+a.T for a in rng.normal(size=(3,n,n))*.22]
    for tied in [False, True]:
        if tied:
            V[2:5,2:5] = .22*np.eye(3)
        C = P.T@V@P
        D = P.T@(T-V@R@V)@P
        G = P.T@V@R@R@V@P
        F = (P.T@(U-V@R@T-T@R@V+V@R@V@R@V)@P
             -.5*(G@C+C@G))
        errors = []
        for h in (.04,.02,.01,.005):
            true = np.linalg.eigvalsh(H+h*V+h**2*T+h**3*U)[2:5]
            pred = E+np.linalg.eigvalsh(h*C+h*h*D+h**3*F)
            errors.append(np.max(np.abs(true-pred)))
        ratios = np.array(errors[:-1])/errors[1:]
        assert np.all((ratios > 11)&(ratios < 21)), ratios
        print("cluster", "tied" if tied else "split", "error ratios", np.round(ratios,5))


def kinetic():
    # Divide by the volume and C_Ad and isolate the logarithmic term.
    def value(n):
        p = 2*np.pi*np.arange(n//2+1)/n
        a = 4*np.sin(.5*p)**2
        w = np.full(len(a), 2./n)
        w[[0,-1]] = 1./n
        tw = np.multiply.outer(w,w)
        def f(x):
            return x*(1-x/4)
        val = 0.
        for idx,x in enumerate(a):
            ell = x+np.add.outer(a,a)
            sig = f(x)+np.add.outer(f(a),f(a))
            if idx == 0:
                ell[0,0] = 1.
            t = np.sqrt(ell/(4+ell))
            m = (-1/12+3/ell-sig/ell**2)/3
            gamma = (4/3)*sig/(ell*(ell+4))**2
            full = (.5/t+.5*t)*(.5*m-gamma)
            if idx == 0:
                full[0,0] = 0.
            val += w[idx]*np.sum(tw*full)
        return val
    seq = np.array([value(n) for n in (16,32,64,128)])
    slopes = np.diff(seq)/np.log(2)
    target = 1/(8*np.pi**2)
    error = np.abs(slopes-target)
    assert error[-1] < 5.e-5, slopes
    assert np.all(error[1:] < .35*error[:-1]), slopes
    print("kinetic log slopes divided by C_Ad", np.round(slopes,9), "target", target)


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
    for case in ((.2,.38,.1), (1.3,.75,.8), (6.4,-.61,.05)):
        oscillator(*case)
    cluster()
    kinetic()
    magnetic.check()
    runproof.check()
    print("small-shape73 checks passed")


if __name__ == "__main__":
    main()
