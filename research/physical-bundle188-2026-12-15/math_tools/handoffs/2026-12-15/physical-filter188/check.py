"""DFL scalar and deterministic finite checks, no sampling or persistent outputs."""
import argparse
from fractions import Fraction as F
import importlib.util
from itertools import combinations, product
from math import pi
import os
from pathlib import Path
import re
import subprocess

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
from scipy.special import ive

HERE = Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location("pulse186", HERE.parent/"physical-pulse186/check.py")
pulse = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(pulse)
close, le, star = pulse.close, pulse.le, pulse.star
mpow = np.linalg.matrix_power


def verify_text():
    txt = (HERE/"README.md").read_text()
    nums = list(map(int, re.findall(r"\\tag\{DFL(\d+)\}", txt)))
    assert nums == list(range(1, 60)), nums
    assert txt.count("~~~") % 2 == 0
    assert not re.search(r"[\x00-\x09\x0b-\x1f]|(?<!\\)\\$", txt, re.M)
    for a, b in [(r"\(", r"\)"), (r"\[", r"\]")]:
        assert txt.count(a) == txt.count(b)
        for block in re.findall(re.escape(a)+"(.*?)"+re.escape(b), txt, re.S):
            assert block.count("{") == block.count("}"), block
    for name in set(re.findall(r"\\begin\{(\w+)\}", txt)):
        assert txt.count(r"\begin{"+name+"}") == txt.count(r"\end{"+name+"}")
    links = re.findall(r"\]\(([^ )#]+)\)", txt)
    for link in links:
        assert (HERE/link).is_file(), link
    print(f"DFL1–59   equations and {len(links)} local links")


def lean():
    core = HERE.parents[3]/"VerifiedCore"
    version = (core/"lean-toolchain").read_text().strip()
    assert version == "leanprover/lean4:v4.32.0"
    libs = sorted((core/".lake/packages").glob("*/.lake/build/lib/lean"))
    assert libs
    src = HERE/"Audit.lean"
    content = src.read_text()
    names = re.findall(r"^theorem (\w+)", content, re.M)
    assert len(names) == len(set(names)) == 76
    assert not re.search(r"\b(?:axiom|sorry|admit|sorryAx|unsafe|set_option)\b", content)
    p = subprocess.run(["elan", "run", version, "lean", "-j2", "-DwarningAsError=true", str(src)],
                       cwd=HERE, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if p.returncode:
        print(p.stdout)
        p.check_returncode()
    results = re.findall(r"'Filter188\.(\w+)' depends on axioms: \[([^\]]+)\]", p.stdout)
    results += [(x, "") for x in re.findall(r"'Filter188\.(\w+)' does not depend on any axioms", p.stdout)]
    assert sorted(names) == sorted(x for x, _ in results), p.stdout
    for x, deps in results:
        assert not deps or set(deps.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}, x
    print(f"Lean       {len(names)} theorems on 4.32.0, standard axioms only")


def geometry():
    # Deterministic group element field, not a draw from the Wilson law.
    L, beta = 8, 4.25
    t = np.arange(16*L**4).reshape((L,)*4+(4, 4))+1.
    u = pulse.su2(np.cos(.13*t**1.2)+np.sin(t*.99))
    f = pulse.plaquettes(u)
    x = sum(f.values())*(beta/L**2)
    cells = np.arange(L)//4
    grid = np.array(np.meshgrid(*([cells]*4), indexing="ij"))
    pieces = [x[(grid == np.array(a)[:, None, None, None, None]).all(0)].sum()
              for a in product(range(2), repeat=4)]
    close("all sixteen basepoint blocks", sum(pieces), x.sum())
    n = 0
    for d in range(4):
        # Alter all links crossing a fixed spatial center cut for every time.
        h = (d+1) % 4
        v = u.copy()
        sl = [slice(None)]*4+[h]
        sl[h] = L-1
        v[tuple(sl)] *= -1
        fv = pulse.plaquettes(v)
        for p in f:
            close("flat center preserves each true face", f[p], fv[p])
        other = tuple(i for i in range(4) if i != d)
        magnetic = sum(z for p, z in f.items() if d not in p)
        electric = sum(z for p, z in f.items() if d in p)
        for a in product((0, 1, 2), repeat=3):
            mask = np.ones((L,)*4, dtype=bool)
            for j, flag in zip(other, a):
                if flag != 2:
                    mask &= grid[j] == flag
            mag = (magnetic*mask).sum(axis=other)*beta/L**2
            el = (electric*mask).sum(axis=other)*beta/L**2
            oriented = (x*mask).sum(axis=other)
            half = el+(mag+np.roll(mag, -1))/2
            close("all initial magnetic", oriented, mag+el)
            close("full period invariant", oriented.sum(), half.sum())
            for start in range(L):
                steps = (start+np.arange(L//2)) % L
                close("exact end correction", (oriented-half)[steps].sum(),
                      (mag[start]-mag[(start+L//2) % L])/2)
                n += 1
        # A single selected temporal edge has exactly six affected positive faces.
        site = (2, 2, 2, 2)
        v = u.copy()
        v[site+(d,)] = pulse.su2(np.array([1., 2., 3., 4.]))
        fv = pulse.plaquettes(v)
        changed = [(pair, tuple(z)) for pair in f for z in np.argwhere(abs(fv[pair]-f[pair])>1e-10)]
        assert len(changed) == 6
        assert all(d in pair and max(z) < 4 for pair, z in changed)
    print(f"DFL2–6    8^4 SU(2) field, 16 tiles, {n} oriented cuts, center and six-face checks")


def hs(a):
    return float(np.vdot(a, a).real)


def psd(a):
    close("Hermitian", a, star(a))
    le(0., np.linalg.eigvalsh(a), 3.e-9)


def bessel_matrices():
    # Finite sine-transform compressions with the actual SU(2) electric multipliers.
    # Only the stated inequalities on these matrices are being tested.
    checks = ledgers = 0
    nonnormal = 0
    for n, beta, eps in product((12, 16, 20), (1., 2.5, 5., 8.), (.003, .015, .04, -.09)):
        idx = np.arange(1, n+1)
        Q = np.sqrt(2/(n+1))*np.sin(np.pi*np.outer(idx, idx)/(n+1))
        close("sine transform", Q@Q.T, np.eye(n))
        D = ive(idx, beta)/ive(1, beta)
        z = beta*(1-1j*eps)
        Dz = ive(idx, z)*np.exp(-1j*z.imag)*beta/(ive(1, beta)*z)
        th = 1-8*eps**2
        le(abs(Dz), D**th)
        a = np.exp(-beta*(1-np.cos(np.pi*idx/(n+1)))/4)
        v = np.exp(1j*beta*eps*(1-np.cos(np.pi*idx/(n+1)))/2)
        raw = a[:, None]*((Q*D)@Q.T)*a[None, :]
        q0 = np.linalg.eigvalsh(raw)[-1]
        W = raw/q0
        C = v[:, None]*a[:, None]*((Q*Dz)@Q.T)*a[None, :]/q0
        T = (D**(th/2))[:, None]*Q.T*a[None, :]/np.sqrt(q0)
        J = np.diag(Dz/D**th)
        close("orientation", C, v[:, None]*(T.T@J@T))
        I = np.eye(n)
        loss = I-W
        cost = q0**(-2*(1-th))-1
        psd(I-star(C)@C)
        psd(I-star(C)@C+cost*I-th*loss)
        psd(I-C@star(C)+cost*I-th*C@loss@star(C))
        if hs(C@star(C)-star(C)@C)>1.e-14:
            nonnormal += 1
        L = 64
        roots, vec = np.linalg.eigh(W)
        H = 4.
        fast = vec[:, roots<=np.exp(-H/L)]
        E = fast@star(fast)
        psd(loss-E*H/(2*L))
        # Restore the original two symmetric magnetic endpoint phases exactly.
        half = np.diag(np.exp(1j*beta*eps*(1-np.cos(np.pi*idx/(n+1)))/4))
        symmetric = half@(star(np.diag(v))@C)@half
        close("symmetric transpose", symmetric, symmetric.T)
        restored = mpow(symmetric, L//2)
        oriented = mpow(C, L//2)
        close("half-circle conjugation", restored, star(half)@oriented@half)
        P = I-E
        Pt = star(half)@P@half
        close("real projector with endpoint phases",
              hs(restored-Pt@restored@Pt), hs(oriented-P@oriented@P))
        R = np.sin(np.outer(idx, idx)*.7)+1j*np.cos(idx[:, None]*.83+idx*.33)
        for B in (C, star(C)):
            Z = R.copy()
            ledger = 0.
            for j in range(1, L+1):
                Z = B@Z
                ledger += hs(E@Z)
                ledgers += 1
            le(H/(4*L)*ledger, (1+L*cost)*hs(R))
            end = hs(E@mpow(B, L//2))
            le(end, [hs(E@mpow(B, j)) for j in range(L//8, L//2+1)])
        checks += 1
    assert nonnormal == checks
    # Exact DFL54 obstruction despite kernel domination and center commutation.
    for r in (.01, .2, .75, .97):
        W = (1-r)*np.eye(2)+r/2
        J = np.diag([1., -1.])
        C = J@W@J
        u = np.array([1., -1.])/np.sqrt(2.)
        close("modulus", abs(C), W)
        close("spurious invariant in odd sector", star(C)@C@u, u)
        close("true odd loss", (np.eye(2)-W)@u, r*u)
    print(f"DFL5–11   {checks} nonnormal Bessel matrices, {ledgers} real-spectrum loss terms")


def endpoint_labels():
    # Keep orientation: K(x,y) and K(y,x) need not coincide.
    count = npath = 0
    for n, tau in product((2, 3, 4), (.12, .48, .87)):
        i, j = np.indices((n, n))
        W = (1-tau)*np.eye(n)+tau/n
        sym = (i+j+i*j+1) % 4
        marked = sym+((i+1) % 3)
        tag = (i+j+1) % n
        H = mpow(W, 4)
        M = pulse.marked_paths(W, marked, 4)
        close("real paths", M.sum(axis=2), H)
        paths = np.array(list(product(range(n), repeat=5)))
        prob = W[paths[:, :-1], paths[:, 1:]].prod(1)
        labels = tag[paths[:, 0], paths[:, -1]]
        total = marked[paths[:, :-1], paths[:, 1:]].sum(1)
        npath += len(paths)
        for t in (0., .005, .31, 1.2, -.4):
            C = W*np.exp(1j*t*marked)
            B = mpow(C, 4)
            close("path Fourier", M@np.exp(1j*t*np.arange(M.shape[2])), B)
            for a in range(n):
                K = B*(tag == a)
                R = H*(tag == a)
                p = hs(R)
                z = np.vdot(R, K)/p
                var = hs(K-z*R)/p
                # Joint characteristic of two opposite segments from all integer coefficients.
                V = M*(tag == a)[:, :, None]
                joint = np.einsum("abc,bad->cd", V, V)/p
                phase = np.exp(1j*t*np.arange(M.shape[2]))
                close("conditioned normalization", joint.sum(), 1.)
                close("conditioned mean", joint.sum(1)@phase, z)
                close("conditioned product", phase@joint@phase, np.trace(K@K)/p)
                le(abs(phase@joint@phase-z*z), var)
                for start in (1, 2):
                    internal = tag[paths[:, start], paths[:, start+1]] == a
                    crossed = np.logical_xor(labels == a, internal)
                    idx = (paths[:, 0], paths[:, -1])
                    error = np.zeros_like(W)
                    np.add.at(error, idx, prob*crossed)
                    target = mpow(C, start)@(C*(tag == a))@mpow(C, 3-start)
                    direct = np.zeros_like(C)
                    np.add.at(direct, idx, prob*internal*np.exp(1j*t*total))
                    close("one shifted tag", target, direct)
                    le(abs(K-target), error)
                    le(hs(error), np.sum(error*H))
                    count += 1
    print(f"DFL13–20  {npath} marked paths, {count} shifted tags and conditional covariance checks")


def local_table():
    # Identical one-box laws vs distinguishable translates, with a true 16-fold convolution.
    nodes, weights = np.polynomial.legendre.leggauss(32)
    mesh = np.concatenate([(nodes+2*j+1)/4 for j in (-2, -1, 0, 1)])
    quad = np.tile(weights/4, 4)*pulse.pulse_hat(mesh)/(2*pi)
    tests = supcount = 0
    for m, nu in product((2, 3, 5, 8), (.1, .5, 1.)):
        p = np.arange(1, m+1, dtype=float)
        p /= p.sum()
        x = np.arange(5)
        y = np.linspace(-15, 96, 85)
        table = []
        for i in range(m):
            row = 1+(x*3+i*i+2*x*i) % 7
            row = row/row.sum()
            coeff = np.array([1.])
            for _ in range(16):
                coeff = np.convolve(coeff, row)
            f = np.exp(1j*nu*mesh[:, None]*x)@row
            target = (nu*pulse.pulse(nu*(y[:, None]-np.arange(len(coeff)))))@coeff
            inv = np.exp(-1j*nu*y[:, None]*mesh)@(nu*quad*f**16)
            close("one window convolution", inv, target, 2.e-9)
            table.append(target)
            tests += len(y)
        d = np.array(table)
        def risk(v):
            z = p[:, None]*v
            total = z.sum(0)
            sq = np.divide((z*z).sum(0), total, out=np.zeros_like(total), where=total>0)
            err = total-z.max(0)
            le(err, total-sq)
            le(total-sq, 2*err)
            return err.sum()
        prev = risk(d)
        for cutoff in (0., .001, .005, .05, 1.):
            v = np.maximum(d-cutoff, 0.)
            val = risk(v)
            le(val, prev)
            le(risk(d)-val, p@(d-v).sum(1))
            prev = val
            approx = np.maximum(d+cutoff*np.cos(y)-cutoff, 0.)
            le(approx, d)
            supcount += 1
    # Exact finite row decomposition and crop inequality.
    exact = 0
    for a, b, c in product(range(10), repeat=3):
        d, u, e = F(a, 9), F(b, 9), F(c, 9)
        r = max(d-u-e, F(0))
        assert max(d-e, 0) <= u+r
        assert max(d-e, 0)+min(d, e) == d
        exact += 1
    print(f"DFL24–37  {tests} inversions, {supcount} posterior tests, {exact} exact crop checks")


def seam():
    # A center-symmetric finite transfer.  One arbitrary marked segment is not symmetric.
    n = 4
    i, j = np.indices((n, n))
    flip = np.eye(n)[np.arange(n)^1]
    odd = (np.eye(n)-flip)/2
    labels = ((i//2+j//2)+(i % 2 != j % 2)) % 2
    mark = (i//2+2*(j//2)+(i % 2 != j % 2)).astype(int)
    visits = np.array(list(product(range(n), repeat=5)))
    votes = labels[visits[:, :-1], visits[:, 1:]]
    tag = np.where(votes[:, 1] == votes[:, 0], votes[:, 0], votes[:, 2])
    # For binary votes the first repeated value appears by the third site.
    assert np.all((votes == tag[:, None]).sum(axis=1) >= 2)
    count = 0
    for tau, t in product((.04, .3, .69), (.0, .23, -.31, 1.8)):
        W = (1-tau)*np.eye(n)+tau/n
        C = W*np.exp(1j*t*mark)
        close("center commutes", flip@C, C@flip)
        paths = C[visits[:, :-1], visits[:, 1:]].prod(1)
        for a in range(2):
            U = np.zeros_like(C)
            np.add.at(U, (visits[:, 0], visits[:, -1]), paths*(tag == a))
            K = mpow(C, 2)@U
            close("center of restricted cell", K@flip, flip@K)
            # A non-invariant insertion depending on start, end and one bridge state.
            for shift in range(3):
                phase = np.exp(1j*.19*(shift+1)*(i+1)*(j+2))
                B = (C*phase)@C@U
                assert hs(flip@B-B@flip)>1.e-10
                delta = np.trace(B@mpow(K, 7)@flip)-np.trace(B@mpow(K, 7))
                proj = -2*np.trace(B@mpow(odd@K, 7))
                close("seven projected cells", delta, proj)
                le(abs(proj), 2*np.linalg.norm(B, 2)*hs(odd@K)**3.5)
                count += 1
    # Iterate the drift with exact rationals, including vanishing source.
    steps = 0
    for a, x, e in product((F(1, 8), F(1, 64), F(3, 5)),
                           (F(1, 10), F(1), F(4)), (F(0), F(1, 10), F(3, 8))):
        z = x
        for k in range(1, 33):
            z = (1-a)*z+8*a*e
            assert z-8*e == (1-a)**k*(x-8*e)
            assert z <= (1-a)**k*x+8*e
            steps += 1
    print(f"DFL38–49  {count} signed seam traces with nonsymmetric records, {steps} exact drift steps")


def tube_labels():
    # Ordinary mass one, seam uses the same denominator and can have smaller mass.
    # The ordinary positive part is tested on every subset. Lists depend on row and record.
    cases = 0
    for trial, cap in product(range(1, 17), (1, 2, 3)):
        i, y, z = np.indices((3, 2, 3))
        raw = 1+((i+2)*(y+trial+3)*(z+5)+4*i+trial*z) % 19
        p = raw/raw.sum()
        fixed = i != 2
        q0 = p*fixed*(.94+.04*np.cos(trial+z+y))
        q = q0+.31*p*(~fixed)
        le(q.sum(), 1.)
        E = (z+y+2*i+trial) % 3 < cap
        missed = p[~E].sum()
        drop = p[~fixed].sum()
        bound = cap*np.max(abs(q0-p*fixed), axis=2).sum()
        positive = (p-q).sum(axis=0)
        le(abs(positive).sum(), 2*(missed+drop+bound))
        for k in range(64):
            decision = np.array([(k >> h) & 1 for h in range(6)]).reshape(2, 3)
            le((positive*decision).sum(), missed+drop+bound)
            risk = (p*decision+q*(1-decision)).sum()
            close("common-denominator bit", risk, 1-(positive*(1-decision)).sum())
            le(1-abs(positive).sum(), risk)
            cases += 1
    print(f"DFL50–53  {cases} adaptive list and two-circle discrimination checks")


def residue_counterexample():
    nrows = bands = 0
    for p in (2, 3, 5, 7, 11, 17):
        n = p**3
        j = np.arange(n)
        u, v, w = j % p, (j//p) % p, j//p**2
        a = (w+u*v) % p
        assert np.all(np.bincount(a) == p*p)
        ratio = p*(np.arange(p)[:, None] == a)
        ft = np.fft.fft(ratio, axis=1)/n
        close("zero coefficients", ft[:, 0], 1.)
        close("multiples of p", ft[:, p::p], 0.)
        le(abs(ft[:, 1:]), 1/np.sqrt(p))
        # Work modulo n only to sum the residue constraint, keeping ordinary
        # individual phases with their integer carries.
        for c in (.17, .83, 2.2, 6.4):
            freq = np.cos(c+np.arange(16)*.51)/(1+np.arange(16))
            phase = np.exp(1j*freq[:, None]*j)
            for missing in (None, 0, 7):
                mat = phase.copy()
                if missing is not None:
                    mat[missing] = 1.
                chars = np.fft.fft(mat, axis=1)/n
                close("all Parseval columns", (abs(chars)**2).sum(1), 1.)
                num = np.fft.ifft(chars.prod(0))
                marg = ratio@num
                independent = np.prod(mat.mean(axis=1))
                le(abs(marg-independent), 1/np.sqrt(p))
                if missing is not None:
                    close("proper joint marginals", marg, independent)
                bands += p
        # A resonant test ensures nonzero difference at full order.
        mode = np.argmax(abs(ft[0, 1:]))+1
        mat = np.exp(-2j*pi*mode*j/n)
        chars = np.fft.fft(mat)/n
        joint = ratio@np.fft.ifft(chars**16)
        close("resonant direction", joint, ft[:, mode], 2.e-8)
        assert abs(joint[0]) > 1.e-5
        nrows += p
    print(f"DFL54–58  {nrows} exact digit classes, {bands} product phases and resonant checks")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    verify_text()
    geometry()
    bessel_matrices()
    endpoint_labels()
    local_table()
    seam()
    tube_labels()
    residue_counterexample()
    pulse.controls()
    if args.lean:
        lean()
    print("DFL        all finite checks passed")


if __name__ == "__main__":
    main()
