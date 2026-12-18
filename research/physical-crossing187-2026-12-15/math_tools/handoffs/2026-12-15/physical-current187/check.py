"""Deterministic DCR checks. No sampling, external inputs, or cache writes."""
import argparse
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import importlib.util
import math
import os
import re
import subprocess

for key in ("MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
from scipy.special import ive

HERE = Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location("pulse186", HERE.parent/"physical-pulse186/check.py")
old = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(old)
close, le = old.close, old.le


def verify_text():
    txt = (HERE/"README.md").read_text()
    assert list(map(int, re.findall(r"\\tag\{DCR(\d+)\}", txt))) == list(range(1, 52))
    for a, b in [(r"\(", r"\)"), (r"\[", r"\]")]:
        assert txt.count(a) == txt.count(b)
        for segment in re.findall(re.escape(a)+"(.*?)"+re.escape(b), txt, re.S):
            assert segment.count("{") == segment.count("}"), segment
    for name in set(re.findall(r"\\begin\{(\w+)\}", txt)):
        assert txt.count(r"\begin{"+name+"}") == txt.count(r"\end{"+name+"}")
    assert not re.search(r"[\x00-\x09\x0b-\x1f]|(?<!\\)\\$", txt, re.M)
    links = re.findall(r"\]\(([^ )#]+)\)", txt)
    for link in links:
        assert (HERE/link).is_file(), link
    print("DCR1–51   balanced equations and", len(links), "local links")


def lean():
    core = HERE.parents[3]/"VerifiedCore"
    version = (core/"lean-toolchain").read_text().strip()
    assert version == "leanprover/lean4:v4.32.0"
    libs = sorted((core/".lake/packages").glob("*/.lake/build/lib/lean"))
    assert libs
    src = HERE/"Audit.lean"
    content = src.read_text()
    names = re.findall(r"^theorem (\w+)", content, re.M)
    assert len(names) == len(set(names)) == 47
    assert not re.search(r"\b(?:axiom|sorry|admit|sorryAx|unsafe|set_option)\b", content)
    p = subprocess.run(["elan", "run", version, "lean", "-j2", "-DwarningAsError=true", str(src)],
                       cwd=HERE, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if p.returncode:
        print(p.stdout)
        p.check_returncode()
    results = re.findall(r"'Current187\.(\w+)' depends on axioms: \[([^\]]+)\]", p.stdout)
    results += [(x, "") for x in re.findall(r"'Current187\.(\w+)' does not depend on any axioms", p.stdout)]
    assert sorted(names) == sorted(x for x, _ in results)
    for x, deps in results:
        assert not deps or set(deps.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}, x
    print("Lean       47 theorems on 4.32.0, standard axioms only")


def bessel():
    # The power series/continued fraction and Haar integral are separate checks.
    grid, weights = np.polynomial.legendre.leggauss(200)
    theta = np.pi*(grid+1)/2
    n = np.arange(1, 97)
    count = 0
    for beta, eps in product((1., 2.5, 5., 10., 40., 200., 800.), (0., .003, .04, .125, .2, -.19)):
        z = beta*(1-1j*eps)
        ratio = 0j
        fractions = []
        for j in range(1400, 0, -1):
            ratio = 1/(2*(j+1)/z+ratio)
            if j <= n[-1]:
                fractions.append(ratio)
        r = np.array(fractions[::-1])
        ref = ive(n+1, z)/ive(n, z)
        close("continued fractions", r, ref)
        le(np.abs(np.angle(r)), np.abs(np.angle(z)))
        le(abs(1-r), np.minimum(1., np.sqrt(2)*(2*n+1)/abs(z)))
        rb = ive(n+1, beta)/ive(n, beta)
        le(np.arcsinh((2*n+1)/(2*beta)), -np.log(rb))
        le(np.abs(np.log(abs(r))-np.log(rb)), 6*eps**2*np.minimum(1, (n+1)/beta))
        f = 2*ive(n, z)*np.exp(-1j*z.imag)/z
        fb = 2*ive(n, beta)/beta
        # A conservative coefficient in these finite tests only.
        le(np.log(abs(f)/fb[0]), (1-8*eps**2)*np.log(fb/fb[0]))
        integral = (np.sin(n[:12, None]*theta) @
                    (np.exp(-z*(1-np.cos(theta)))*np.sin(theta)*weights))/n[:12]
        close("Haar character integral", integral, f[:12])
        count += len(n)
    # Fixed n-independent modulus comparison already fails at finite order.
    assert abs(ive(96, 5-.95j))/ive(96, 5.) > 4
    print("DCR4–9    ", count, "ratios, 504 Haar integrals, high-spin countercheck")


def orthogonal(n, t):
    i = np.arange(n*n, dtype=float).reshape(n, n)
    return np.linalg.qr(np.sin(.42*i**1.17+t)+np.cos(.59*i+t))[0]


def exterior(T, k):
    ix = np.array(list(combinations(range(len(T)), k)))
    return np.linalg.det(T[ix[:, None, :, None], ix[None, :, None, :]])


def minors():
    n = 6
    checks = 0
    for run in range(12):
        O = orthogonal(n, .7*run)
        A = np.diag(.2+.7*np.cos(.7*np.arange(n)+.6*run)**2)
        D = np.exp(-np.arange(n)/3)
        T = A@((O*D)@O.T)@A
        eig = np.linalg.eigvalsh(T)[::-1]
        alpha = .58+.03*run
        B = np.eye(n)
        for t in range(4):
            z = np.exp(1j*np.sin(.87*np.arange(n)+t))
            J = np.exp(.1j*t+1j*np.arange(n))/(1+np.arange(n)/50)
            step = (z[:, None]*A)@((O*(D**alpha*J))@O.T)@(A*z)
            B = B@step
            sig = np.linalg.svd(B, compute_uv=False)
            le(np.cumsum(np.log(sig)), (t+1)*alpha*np.cumsum(np.log(eig)))
            for p in (.2, 1., 2., 4.):
                le(np.sum(sig**(2*p)), np.sum(eig**(2*p*alpha*(t+1))))
            for k in range(1, n+1):
                close("compound spectral norm", np.linalg.norm(exterior(B, k), 2), sig[:k].prod())
                checks += 1
    # Keep both electric parities of a true two-point convolution.
    swap = np.array([[0., 1.], [1., 0.]])
    J = np.diag([1., -1.])
    w = np.array([1., -1.])/np.sqrt(2)
    for r in (.2, .5, .9):
        T = (1-r)*np.eye(2)+r*np.ones((2, 2))/2
        B = J@T@J
        close("commutes with exchange", swap@B, B@swap)
        close("absolute kernel", abs(B), T)
        for L in (8, 16, 32, 64):
            close("false domination", w@np.linalg.matrix_power(B, L)@w, 1.)
            close("small sector", w@np.linalg.matrix_power(T, L)@w, (1-r)**L)
    print("DCR10–14  ", checks, "exterior products and 12 parity counterexamples")


def normalize(A):
    return A/A.sum(axis=-1, keepdims=True)


def projection():
    # Endpoint index is a full discrete group orbit. Each bridge sum below
    # is formed before the conditional phase is divided by the real kernel.
    checks = 0
    for n in (2, 4, 8, 16):
        idx = np.arange(3*n*11).reshape(3, n, 11)
        weight = (.8+np.sin(1.17*idx))**2/(2+np.arange(n)[None, :, None]**2)
        real = weight.sum(axis=2)
        Z = np.sum(real**2)
        costs = np.cos(.97*idx)+.28*idx
        def phase(s):
            return np.sum(weight*np.exp(1j*s*costs), axis=2)
        def avg(a):
            return a.mean(axis=1, keepdims=True)+np.zeros_like(a)
        for s, t in product((0., -.02, .1, .3, 2.), (0., .05, .21, 1., 3.)):
            a, d = phase(s/2), phase(t)
            ap, dp, bp = map(avg, (a, d, real))
            pp = normalize(weight)
            joint = np.exp(1j*(s/2*(costs[..., :, None, None]+costs[..., None, :, None])
                               + t*costs[..., None, None, :]))
            exact = np.einsum("ij,ijk,ijl,ijm,ijklm->", real**2, pp, pp, pp, joint)
            close("same endpoints", exact/Z, np.sum(a*a*d/real)/Z)
            grad = ((2*ap*dp*(a-ap)+ap**2*(d-dp))/bp
                    -ap**2*dp*(real-bp)/bp**2)
            close("linear cancellation", grad.sum()/Z, 0.)
            err = np.abs(a*a*d/real-ap*ap*dp/bp-grad)
            fee = abs(a-ap)**2+abs(d-dp)**2+(real-bp)**2
            le(err, 4*fee)
            ref = np.sum(ap*ap*dp/bp)
            le(abs(exact-ref), 4*fee.sum())
            le(abs(exact/Z-ref/(bp*bp).sum()), 4*fee.sum()/Z+1-(bp*bp).sum()/Z)
            checks += 1
    for M in (8, 16, 32):
        p = normalize((.5+np.sin(np.arange(M))**2).reshape(-1, 2).sum(axis=1))
        le(np.sum(p*p)/2, .5)
    print("DCR15–24  ", checks, "three-arm sums and first-order cancellations")


def rank_and_table():
    count = 0
    for M in (16, 128, 1024, 8192):
        logm = math.log(M)
        # A synthetic tail chosen with the exponent -log(i)^(4/3).
        k = np.arange(1, 8*M+1)
        tail = -4-2*np.log(1+k)**(4/3)
        rates = np.r_[np.zeros(M), tail]
        mean = np.cumsum(rates)/np.arange(1, 1+len(rates))
        for u in range(math.ceil(2*M**.25), 7*M, max(1, M//40)):
            le(mean[M+u-1], -.05*u/(M+u)*logm**(1/3)*math.log(u))
            count += 1
        for d in (1., 2., 4.):
            A = rates < -d*logm
            le(np.exp(rates[A]/2).sum(), M**(-d/4)*np.exp(rates[A]/4).sum())
    cases = 0
    # Finite Fourier inversion in the Y-coordinate, with exact P(x,W).
    for L in (15, 39, 101):
        N = 9
        ix = np.arange(N**2*L).reshape(N, N, L)+1.
        weights = (np.cos(ix**1.4*.3)+1.04)**2/(1+ix/100.)
        B = weights.sum(axis=2)
        PW = B**2/(B**2).sum()
        arm = normalize(weights)
        # x = (U1+U2)/2 on a half-integer grid.
        pair = np.zeros((N, N, 2*L-1))
        for i, j in product(range(N), repeat=2):
            pair[i, j] = np.convolve(arm[i, j], arm[i, j])
        PXW = pair*PW[:, :, None]
        P = PXW.sum(axis=(0, 1))
        WP = PXW/P
        f = np.einsum("ijx,ijy->xy", WP, arm)
        freq = np.fft.rfft(weights, axis=2)
        orig = freq/B[:, :, None]
        for rank in (1, 3, 6, 9):
            for cut in (2, L//4, L//2):
                ft = np.zeros_like(freq)
                for t in range(cut+1):
                    u, s, v = np.linalg.svd(freq[:, :, t])
                    ft[:, :, t] = (u[:, :rank]*s[:rank])@v[:rank]
                A = np.maximum(abs(ft[:, :, :1]), abs(ft))
                ratio = np.divide(ft, A, out=np.zeros_like(ft), where=A != 0.)
                ratio[:, :, cut+1:] = 0.
                delta = abs(B[:, :, None]*(orig-ratio))[:, :, :cut+1]
                diff = abs(freq-ft)
                le(delta, (2*diff+diff[:, :, :1])[:, :, :cut+1])
                proj = np.einsum("ijx,ijt->xt", WP, ratio)
                raw = np.fft.irfft(proj, n=L)
                g = raw.clip(min=0)
                e = np.sum(P[:, None]*(g-f)**2)
                upper = np.sum(PW[:, :, None]*np.fft.irfft(orig-ratio, n=L)**2)
                le(e, upper)
                for M in (2, 7, 31):
                    def metric(u):
                        d = P@u
                        return (P[:, None]*(u*d)/(u+d+1/M)).sum()
                    le(abs(metric(f)-metric(g)), 2*np.sqrt(M*e)+4*M*e)
                    if rank == N and cut == L//2:
                        close("uncut arm inversion", g, f)
                    cases += 1
    print("DCR25–34  ", count, "tail budgets,", cases, "conditional inversions")


def face_curl(h):
    return {(i, j): h[..., i] ^ np.roll(h[..., j], -1, axis=i)
            ^ np.roll(h[..., i], -1, axis=j) ^ h[..., j]
            for i, j in combinations(range(4), 2)}


def closed(d):
    for i, j, k in combinations(range(4), 3):
        x = d[i, j] ^ np.roll(d[i, j], -1, axis=k)
        x ^= d[i, k] ^ np.roll(d[i, k], -1, axis=j)
        x ^= d[j, k] ^ np.roll(d[j, k], -1, axis=i)
        assert not np.any(x)


def tube():
    L = 8
    t = np.arange(L**4*16).reshape((L,)*4+(4, 4))+1.
    u = old.su2(np.cos(t*.073)+np.sin(t**1.19/.91))
    face = old.plaquettes(u)
    h = (np.sin(np.arange(L**4*4)*2.31) > 0).reshape((L,)*4+(4,))
    other = old.plaquettes(u*(1.-2*h[..., None, None]))
    dh = face_curl(h)
    closed(dh)
    for ij in dh:
        close("relative face signs", 1-other[ij], (1-2*dh[ij])*(1-face[ij]))
    n = 0
    for axis in range(4):
        others = [i for i in range(4) if i != axis]
        for g in product((0, 1), repeat=3):
            b = {ij: x.copy() for ij, x in dh.items()}
            for i, bit in zip(others, g):
                sl = [slice(None)]*4
                sl[axis], sl[i] = 3, 4
                b[tuple(sorted((axis, i)))][tuple(sl)] ^= bool(bit)
            closed(b)
            for i, bit in zip(others, g):
                tile = b[tuple(sorted((axis, i)))]
                parity = np.sum(tile, axis=(axis, i)) % 2
                assert np.all(parity == bit)
                for w in range(1, L):
                    assert np.sum(tile, axis=(axis, i))[:w, :w].sum() >= w*w*bit
                for cut in range(L):
                    d = dh[tuple(sorted((axis, i)))]
                    line = h[..., i]
                    par = np.roll(d, -cut, axis=axis).take(range(L//2), axis=axis).sum(axis=(axis, i)) % 2
                    ends = np.roll(line, -cut, axis=axis).take((0, L//2), axis=axis).sum(axis=(axis, i)) % 2
                    assert np.array_equal(par, ends)
                n += 1
    # Exact local optimization for a tiny tube made of 2x2 parallel disks.
    # Check all competing closed bits in a T² x [0,1] x [0,1] cell complex
    # with one vertex along each periodic coordinate. Transverse face is free.
    # Horizontal mixed bits are closed on a square for each periodic axis.
    loops = [v for v in product((0, 1), repeat=4) if sum(v)%2 == 0]
    words = np.array([([a]*4+list(b)+list(c)+[d]) for a, b, c, d in
                      product((0, 1), loops, loops, (0, 1))])
    assert len(words) == 256
    witnesses = 0
    for k in range(256):
        coeff = np.cos(np.arange(13)*.34+k*1.33)
        losses = (1-(1-2*words)*coeff).sum(axis=1)
        chosen = words[np.argmin(losses)]
        b = words[k]
        if b[0] != chosen[0]:
            D = np.flatnonzero((b ^ chosen)[:4])
            assert len(D) == 4
            le(4., np.sum(1-(1-2*b[D])*coeff[D]))
            witnesses += 1
    assert witnesses
    print("DCR35–42  ", n, "plane families, 256 exact tube searches,", witnesses, "wrong-bit witnesses")


def lift_pairs():
    # Signed center-pair weights with separated six-face stars, using
    # rational values so all cancellations are checked exactly.
    L = 8
    z = np.zeros((L,)*4+(4,), dtype=bool)
    stars = []
    for i in range(4):
        h = z.copy()
        h[(2*i, 2*i, 2*i, 2*i, i)] = True
        b = face_curl(h)
        closed(b)
        stars.append(np.concatenate([x.flatten() for x in b.values()]))
    stars = np.array(stars, dtype=int)
    assert np.all(stars.sum(axis=1) == 6) and np.max(stars.sum(axis=0)) == 1
    vals = [F(2, 3), F(3, 7), F(1, 4), F(5, 6)]
    states = list(product((0, 1), repeat=4))
    def weight(a):
        return math.prod(v if i else 1-v for i, v in zip(a, vals))
    def total(a):
        return sum((i+1)*v for i, v in enumerate(a))
    m = sum(weight(a)*total(a) for a in states)
    var = sum(weight(a)*(total(a)-m)**2 for a in states)
    assert sum(weight(a) for a in states) == 1
    pair = diagonal = 0
    for a, b in product(states, repeat=2):
        p = weight(a)*weight(b)
        pair += p*(total(a)-total(b))**2
        diagonal += p*sum((i+1)**2*(x-y)**2 for i, (x, y) in enumerate(zip(a, b)))
        for i in range(4):
            c, d = list(a), list(b)
            c[i], d[i] = d[i], c[i]
            assert weight(c)*weight(d) == p
    assert 2*var == pair == diagonal
    # The first five affine Boolean columns in the DPL example.
    C = np.eye(5, dtype=int)
    C[0] = 1
    H = np.eye(5, dtype=int)
    H[0, 1:] = -1
    assert np.array_equal(C@H, np.eye(5))
    for q in product((0, 1), repeat=5):
        assert np.array_equal(H@((C@q)%2)%2, np.array(q))
    assert F(2)-9*11/(3*F(22, 7)**2) < -1
    print("DCR43–50   256 lift pairs, exact cancellation and five affine columns")


def reconstruction():
    # The finite conditional-mean identity uses the two FULL observation
    # laws, with a shared coarser observation. Check it in exact arithmetic.
    total = 0
    for n in (2, 4, 8):
        for k in range(1, 22):
            marg = [F(k+j+1) for j in range(n)]
            marg = [x/sum(marg) for x in marg]
            cond = [[F(j+1, k+2*j+2), F(k+j+1, k+2*j+2)] for j in range(n)]
            zz = [[F((-1)**(j+a), k+j+a+1) for a in range(2)] for j in range(n)]
            m = [sum(q*x for q, x in zip(row, val)) for row, val in zip(cond, zz)]
            u = sum(x*y for x, y in zip(marg, m))
            lhs = 2*sum(p*(x-u)**2 for p, x in zip(marg, m))
            rhs = sum(marg[i]*marg[j]*cond[i][a]*cond[j][b]*(m[i]-m[j])*
                      (zz[i][a]-zz[j][b])
                      for i, j, a, b in product(range(n), range(n), range(2), range(2)))
            assert lhs == rhs
            total += 1
    # Exact polynomial identity from the mixed partial derivative of j.
    for a, b, m in product(range(11), range(11), range(1, 10)):
        t = F(1, m)
        d = a+b+t
        mix = ((2*b+t)*d-2*b*(b+t))/d**3
        assert mix == (2*a*b+(a+b)*t+t*t)/d**3
        assert 0 <= mix <= m
        assert b*(b+t)/d**2 <= b/(b+t)
    # Two disjoint uniform components make the second difference a
    # signed convolution of two first differences.
    for n, k in product((8, 16, 32, 64), (1, 2, 4, 8)):
        a = np.pad(np.ones(n)/n, (k, k))
        d = np.roll(a, k)-a
        b = np.convolve(a, a)
        second = np.roll(b, 2*k)-2*np.roll(b, k)+b
        close("double difference", second, np.convolve(d, d))
        le(abs(second).sum(), (2*k/n)**2)
    print("DCR33,47–49", total, "conditional identities, 1089 Hessians, 16 double differences")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--lean", action="store_true")
    args = p.parse_args()
    verify_text()
    bessel()
    minors()
    projection()
    rank_and_table()
    tube()
    lift_pairs()
    reconstruction()
    old.controls()
    print("Largest normalized numerical residual", max(old.ERROR.values()))
    if args.lean:
        lean()


if __name__ == "__main__":
    main()
