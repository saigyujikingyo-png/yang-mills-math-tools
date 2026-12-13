#!/usr/bin/env python3
"""Finite algebra and numerical checks for physical-block86. No field input."""
import argparse
import inspect
import hashlib
import math
import os
from collections import defaultdict
from fractions import Fraction as Fr
from itertools import product
from pathlib import Path

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
import scipy.integrate as it
import scipy.optimize as opt
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from scipy.interpolate import BSpline

base = Path(__file__).resolve().parent


def conjugate_gradient(matrix, vector, *, rtol, atol, **kwargs):
    name = 'rtol' if 'rtol' in inspect.signature(sla.cg).parameters else 'tol'
    return sla.cg(matrix, vector, **{name:rtol, 'atol':atol}, **kwargs)


def check_hashes(source):
    if source:
        root = Path(source)
        if (root / "YM").is_dir():
            root /= "YM"
        manifest = root.parent / "SOURCES.sha256"
        entries = set(manifest.read_text().splitlines()) if manifest.is_file() else None
        for i, line in enumerate((base / "sources.sha256").read_text().splitlines(), 1):
            digest, name = line.split("  ", 1)
            got = hashlib.sha256((root/name).read_bytes()).hexdigest()
            assert digest == got, name
            if entries is not None:
                assert digest + "  YM/" + name in entries, name
        print("Lean SHA256", i, "verified", "and original manifest matched" if entries else "")


def marginal(p, indices):
    out = defaultdict(Fr)
    for key, x in p.items():
        out[tuple(key[j] for j in indices)] += x
    return dict(out)


def entropy(p, indices):
    return -math.fsum(float(x)*math.log(float(x))
                      for x in marginal(p, indices).values() if x)


def cmi(p, a, b, c=()):
    return (entropy(p, a+c) + entropy(p, b+c)
            - entropy(p, c) - entropy(p, a+b+c))


def expect(p, f):
    return sum((x*f(*key) for key, x in p.items()), Fr())


def push_swap(p, i, j):
    res = {}
    for key, x in p.items():
        k = list(key)
        k[i], k[j] = k[j], k[i]
        res[tuple(k)] = x
    return res


def h2(p, q):
    assert set(p) == set(q)
    return math.fsum((math.sqrt(float(p[k]))-math.sqrt(float(q[k])))**2 for k in p)


def replace_conditional(p, i, j):
    rest = tuple(v for v in range(len(next(iter(p)))) if v != i)
    a, b, c = marginal(p, rest), marginal(p, (i, j)), marginal(p, (j,))
    return {k: a[tuple(k[v] for v in rest)]*b[k[i], k[j]]/c[k[j],] for k in p}


def swap_cycle(q):
    # K = (1/5) [[4+r,2(1-r)],[2(1-r),1+4r]], eigenvalues 1,r.
    # Two different past endpoints and a noisy flag are retained before marginalization.
    z = Fr(2*q-1, 2*q)
    R, w, s, u = 24*q, q, 3*q, 5*q
    powers = [z**i for i in range(R+1)]
    mat = [((4+r)/5, 2*(1-r)/5, (1+4*r)/5) for r in powers]

    def K(t, j, k):
        return mat[t][j+k]

    def flag(a, b, x):
        r = Fr(1+2*a+3*b, 7)
        return r if x else 1-r

    def F(t):
        return sum(K(w, a, b)*flag(a, b, x)*K(t, b, i)*K(R-w-t, i, a)
                   *((2*x-1)*(2*i-1)+Fr(x+1, 7))
                   for a, b, x, i in product(range(2), repeat=4))/(1+powers[R])

    def second(t):
        return sum(K(w, a, b)*flag(a, b, x)*K(t, b, i)*K(R-w-t, i, a)
                   *((2*x-1)*(2*i-1)+Fr(x+1, 7))**2
                   for a, b, x, i in product(range(2), repeat=4))/(1+powers[R])

    def S(l, v, t, x, y, z):
        n = sum(K(t-l, y, i)*(2*i-1)*K(v-t, i, z) for i in (0, 1))
        return (2*x-1)*n/K(v-l, y, z)+Fr(x+1, 7)

    loss_l = loss_v = Fr()
    h_both = sqrt_cost = 0.
    signal = F(u)-F(u+1)
    for l in range(s, s+q):
        for v in range(R//2, R//2+q):
            raw = {}
            for a, b, x, y, y1, t, t1 in product(range(2), repeat=7):
                raw[a, b, x, y, y1, t, t1] = (
                    K(w, a, b)*flag(a, b, x)*K(l, b, y)*K(1, y, y1)
                    * K(v-l-1, y1, t)*K(1, t, t1)*K(R-w-v-1, t1, a)
                    / (1+powers[R]))
            assert sum(raw.values()) == 1
            p = marginal(raw, (2, 3, 4, 5, 6))
            x, y, y1, t, t1 = ((i,) for i in range(5))
            # Verify the exact conditional independences underlying the four Hellinger costs.
            assert abs(cmi(p, y, t, x+y1+t1)) < 2e-13
            assert abs(cmi(p, y1, x+t1, y+t)) < 2e-13
            assert abs(cmi(p, t, x+y, y1+t1)) < 2e-13
            assert abs(cmi(p, t1, y1, t+x+y)) < 2e-13
            assert abs(cmi(p, y, x+t1, y1) - cmi(p, x+t1, y)
                       + cmi(p, x+t1, y1) - cmi(p, y1, t1, y)) < 2e-13
            for i, j, left, right in ((1, 2, x+t1, t), (3, 4, y1, x+y)):
                p1, p2 = replace_conditional(p, i, j), replace_conditional(p, j, i)
                p2s = push_swap(p2, i, j)
                assert h2(p, p1) <= cmi(p, (i,), left, (j,))+1e-12
                assert h2(p, p2) <= cmi(p, (j,), right, (i,))+1e-12
                assert h2(p, push_swap(p, i, j)) <= (
                    3*(h2(p, p1)+h2(p1, p2s)+h2(p, p2))+1e-12)
                sqrt_cost += h2(p1, p2s)
            # Check the two long-kernel products of B20 after eliminating the common kernel.
            p1 = replace_conditional(raw, 3, 4)
            p2s = push_swap(replace_conditional(raw, 4, 3), 3, 4)
            for k in raw:
                a, b, x0, i, j, k0, k1 = k
                assert p1[k]*K(l, b, j)*K(v-l, j, k0) == (
                    p2s[k]*K(l+1, b, j)*K(v-l-1, j, k0))
            def delta(x0, i, j, k, k1):
                return S(l, v, u, x0, i, k)-S(l, v, u, x0, j, k1)
            assert expect(p, delta) == signal
            both = push_swap(push_swap(p, 1, 2), 3, 4)
            h_both += h2(p, both)
            assert float(signal)**2 <= h2(p, both)*float(
                expect(p, lambda *key:delta(*key)**2))+1e-15
            loss_l += expect(p, lambda x0,i,j,k,k1:
                      (S(l,v,u,x0,i,k)-S(l+1,v,u,x0,j,k))**2)
            loss_v += expect(p, lambda x0,i,j,k,k1:
                      (S(l+1,v,u,x0,j,k)-S(l+1,v+1,u,x0,j,k1))**2)
    assert max(loss_l, loss_v) <= q*second(u)
    assert signal > 0
    return float(signal*q), h_both/q, sqrt_cost, float((loss_l+loss_v)/(q*second(u)))


def algebra():
    for q in (1, 2, 4, 8):
        vals = swap_cycle(q)
        print(f"B19-22  q={q}  derivative={vals[0]:.10g}  mean_H2={vals[1]:.10g}"
              f"  sum_middle={vals[2]:.10g}  relative_martingale={vals[3]:.10g}")
    tested = 0
    for i, j in product(range(17), range(17)):
        x, z = Fr(i-8, 16), Fr(j, 16)
        num = 2*x**2-1-z*x
        den = 1-2*z*x+z*z
        hpp = 4/den+4*z*(4*x-z)/den**2+8*z*z*num/den**3
        assert hpp == 4*(1-z*z)/den**3
        tested += 1
    print("B36  rational kernel identities", tested)


def local_lp():
    # Q has 3 cells. Two-sided binary Markov bridge with a single interior cell.
    seq = list(product(range(2), repeat=3))
    def kernel(alpha, x):
        p = lambda i, j: alpha if i == j else 1-alpha
        joint = p(x[0], 1)*p(1, x[2])
        return joint/(joint+p(x[0], 0)*p(0, x[2]))
    for alpha in (.6, .75, .95):
        def prior(x):
            return .5*math.prod(alpha if i == j else 1-alpha for i, j in zip(x, x[1:]))
        pairs = list(product(seq, repeat=2))
        A, rhs = [], []
        for k in (0, 1):
            for x in seq:
                A.append([int(q[k] == x) for q in pairs])
                rhs.append(prior(x))
        for a, b in product(list(product(range(2), repeat=2)), repeat=2):
            A.append([int(x[:2] == a and y[:2] == b)-int(x[1:] == a and y[1:] == b)
                      for x, y in pairs])
            rhs.append(0.)
        theta = 2*abs(kernel(alpha, seq[0])-.5)
        def value(t):
            c = [t*int(x[1] != y[1])-abs(kernel(alpha, x)-kernel(alpha, y)) for x, y in pairs]
            res = opt.linprog(c, A_eq=A, b_eq=rhs, bounds=(0., None), method="highs")
            assert res.success
            return -res.fun
        assert abs(value(theta)) < 1e-10 and value(0) > 0
        print(f"B43  binary line  alpha={alpha:g}  theta={theta:.9g}"
              f"  excess(0)={value(0):.9g}  excess(theta)={value(theta):.2g}")


def sparse_patches():
    shifts = [np.array(x, dtype=int) for x in product((-1, 0, 1), repeat=4)
              if sum(i*i for i in x) == 1 or (sum(i*i for i in x) == 2 and sum(x) == 0)]
    assert len(shifts) == 20 and sum(int(x @ x) for x in shifts) == 32
    for L in (1, 2, 3, 4, 6, 8, 12, 16):
        shape = (L,)*4
        coords = np.indices(shape).reshape(4, -1).T
        n = len(coords)
        rows, cols = [], []
        for h in shifts:
            y = coords+h
            ids = np.flatnonzero(((0 <= y) & (y < L)).all(axis=1))
            rows.extend(ids)
            cols.extend(np.ravel_multi_index(y[ids].T, shape))
        M = 20*sp.eye(n, format="csr")-sp.coo_matrix((np.ones(len(rows)), (rows, cols)),
                                                      shape=(n,n)).tocsr()
        ones = np.ones(n)
        f, status = conjugate_gradient(M, ones, atol=1e-12, rtol=1e-12)
        assert status == 0 and min(f) > 0
        residual = max(abs(M @ f - 1))
        # The maximum principle gives f/(1+eps) <= M^(-1) 1 <= f/(1-eps).
        assert residual < 1e-9
        scale = 10**10
        rounded = np.rint(f*scale).astype(np.int64)
        assert max(abs(rounded)) < 10**12
        residual_int = int(max(abs(M.astype(np.int64) @ rounded - scale)))
        low = Fr(n*(scale-residual_int), int(sum(rounded)))
        high = Fr(n*(scale+residual_int), int(sum(rounded)))
        assert 0 < low <= high and (high-low)/low < Fr(1,10**7)
        if L == 16:
            assert Fr(82865535,10**8) < low and high < Fr(82865536,10**8)
        critical = n/sum(f)
        c = np.prod(np.sin((coords+1)*np.pi/(L+1)), axis=1)
        exact = ((c @ (M @ c))*n)/(sum(c)**2)
        assert critical <= exact+1e-9
        mu = (2/math.tan(math.pi/(2*(L+1)))**2/(L*(L+1)))**4
        qsin = (8*(1-math.cos(math.pi/(L+1)))+12*math.sin(math.pi/(L+1))**2)/mu
        assert abs(qsin - exact) < 1e-9
        print(f"B52-53  L={L:<2} n={n:<6}  torsion={critical:.10g}  sine={exact:.10g}"
              f"  residual={residual:.2e}  rational_enclosure=[{low},{high}]")
    beta = Fr(1, 256)
    gamma = 1-8*12*beta/(1-12*beta)-12*4*beta/(1-4*beta)
    assert gamma > 0
    print("B51  Wilson one-step, beta=1/256  gamma >=", gamma,
          "  B55 >=", f"{math.acosh(1+2*float(gamma)/20**2)/42:.10g}")


def parabolic():
    for w, L in ((1,16),(1,64),(1,128),(2,128),(2,256),(2,512),(3,1024)):
        v = 2*w-1
        D = v**4+8*v**3+12*v**2-1
        f = [i*(L+1-i) for i in range(1,L+1)]
        total = sum(x*x for x in f)
        assert total == ((L+1)**5-L-1)//30
        def autocorr(r):
            return Fr(sum(x*y for x,y in zip(f,f[abs(r):])), total)
        a = sum(autocorr(i) for i in range(-w+1,w))
        b = autocorr(w)
        ratio = Fr(sum(f)**2, L*total)**4
        cost = (D+1)-(a**4+8*b*a**3+12*b*b*a*a)
        threshold = cost/ratio
        gap = ratio/10 - cost
        delta = math.asinh(math.sqrt(float(gap))/D)/((D+1)*w) if gap > 0 else 0
        k = 10**8
        up = Fr((k*threshold).__ceil__(),k)
        print(f"B53  w={w} L={L} D={D} parabolic_threshold<={up}"
              f" ({float(up):.8f})  if_gamma=0.1 B55={delta:.8g}")
        if w == 2 and L == 512:
            assert gap > 0
            # arcosh(1+2x^2)=2 asinh(x), asinh(x)>=x/sqrt(1+x^2).
            lower2 = gap/((D*D+gap)*(D+1)**2*w**2)
            assert lower2 > Fr(1,10**16)
            fast2 = gap/((D*D+gap)*(w+2)**2*w**2)
            assert fast2 > Fr(8,10**6)**2 and threshold < Fr(9830922,10**8)
            print(f"B76  time-only coloring  exact_delta_squared_lower={fast2}"
                  f"  numeric_floor={math.sqrt(float(fast2)):.9g}")
            print(f"B55  w=2 L=512 exact Gamma_at_0.1={gap}  exact_delta_squared_lower={lower2}")


def check_small_heatbath():
    # Non-uniform conditional binary Ising integral represented in the weighted l^2 basis.
    # Exhaustive periodic cycle with 6 sites. Verify B50-54 and contraction algebra.
    n, ell, coupling = 6, 3, 0.17
    states = np.array(list(product((-1, 1), repeat=n)))
    prob = np.exp(coupling*(states*np.roll(states,1,axis=1)).sum(axis=1))
    prob /= prob.sum()
    eye = np.eye(len(states))
    E = []
    for x in range(n):
        rest = np.delete(states, x, axis=1)
        same = (rest[:,None,:] == rest[None,:,:]).all(axis=2)
        heat = same*np.sqrt(prob[:,None]*prob[None,:])/(same@prob)[:,None]
        assert np.max(abs(heat@heat-heat)) < 1e-13
        E.append(heat)
    Q = [eye-h for h in E]
    H = sum(Q)
    for x in range(n):
        for y in range(x):
            if (x-y)%n in (1, n-1):
                continue
            assert np.max(abs(Q[x]@Q[y]-Q[y]@Q[x])) < 1e-13
    gamma = min(z for z in np.linalg.eigvalsh(sum(Q[:ell])) if z > 1e-10)
    # A possibly loose angle upper bound, computed here by the two-site matrices themselves.
    c = max(0., 1-min(z for z in np.linalg.eigvalsh(Q[0]+Q[1]) if z>1e-10))
    f = np.array([.75, 1., .75])
    A = sum(sum(f[k]*Q[(z+k)%n] for k in range(ell)) @
            sum(f[k]*Q[(z+k)%n] for k in range(ell)) for z in range(n))
    penalty = c*(2*(f@f)-2*(f[:-1]@f[1:]))
    q0 = gamma*f.sum()**2/ell
    assert min(np.linalg.eigvalsh(A-q0*H)) > -1e-11
    assert min(np.linalg.eigvalsh((f@f)*(H@H)+penalty*H-A)) > -1e-11
    gap = (q0-penalty)/(f@f)
    actual = np.linalg.eigvalsh(H)[1]
    assert -1e-12 <= gap <= actual+1e-12
    A = eye.copy()
    for i in (0,2,4,1,3,5):
        A = E[i]@A
    theta = np.linalg.eigvalsh(A.T@A)[-2]
    assert theta <= 4/(4+gap)+1e-12
    layout = sum(E[k]@E[k+3] for k in range(3))/3
    rho = 1-(1-math.tanh(2*coupling))/3
    assert abs(np.linalg.eigvalsh(layout)[-2]-rho) < 1e-12
    print(f"B82  finite binary ring  predicted_rho={rho:.12g}"
          f"  true_second={np.linalg.eigvalsh(layout)[-2]:.12g}")
    print(f"B54-55  binary cycle  gamma={gamma:.9f}  angle={c:.9f}  certificate={gap:.9f}"
          f"  true_gap={actual:.9f}  sweep_second={theta:.9f}")


def ising_strip():
    # A finite circumferential strip tests the diagonal-path identity behind B62.
    bits = list(product((-1, 1), repeat=4))
    a = np.array(bits, dtype=float)
    intra = (a*np.roll(a, 1, axis=1)).sum(axis=1)
    K = np.exp(.23*(a@a.T+.5*intra[None,:]+.5*intra[:,None]))
    z, v = np.linalg.eigh(K)
    assert min(z) > 0
    h = abs(v[:,-1])
    pi = h*h
    P = K*h[None,:]/h[:,None]/z[-1]
    assert np.max(abs(pi @ P - pi)) < 1e-12
    infos = []
    for s in range(1, 13):
        ps = np.linalg.matrix_power(P, s)
        joint = pi[:,None]*ps
        infos.append(float((joint*np.log(ps/pi[None,:])).sum()/4))
        prices = []
        for i in range(4):
            terms = []
            for pref in product((-1,1), repeat=i):
                match = np.array([x[:i]==pref for x in bits])
                den = joint[match][:,match].sum()
                score = 0
                for sign in (-1,1):
                    subset = match & (a[:,i] == sign)
                    prob = pi[subset].sum()/pi[match].sum()
                    score += joint[subset][:,subset].sum()/den/prob
                terms.append(score)
            prices.append(max(terms))
        assert np.trace(ps) <= math.prod(prices) + 1e-11
        assert abs(np.sum(joint.diagonal()/pi)-np.trace(ps)) < 1e-10
    assert min(np.diff(infos, 2)) > -1e-10
    assert max(np.diff(infos)) < 1e-10
    print("B60-62  finite Ising strip  12 diagonal path and convexity checks",
          f"i(1)={infos[0]:.12g}", f"i(12)={infos[-1]:.12g}")


def single_pin():
    # The constant-source Helmholtz problem is diagonalized using the sine basis.
    for side in (3, 6, 12, 24):
        modes = np.arange(1,side+1)
        angles = np.pi*modes/(side+1)
        eig = 2*(1-np.cos(angles))
        weight = np.where(modes%2==1, 2/(side+1)/np.tan(angles/2)**2, 0.)
        lam = np.zeros((side,)*4)
        mass = np.ones_like(lam)
        for axis in range(4):
            shp = [1]*4
            shp[axis] = side
            lam += eig.reshape(shp)
            mass *= weight.reshape(shp)
        assert abs(mass.sum()/side**4-1) < 1e-12
        for muL in (0., .1, 1., 4.):
            m2 = (muL/side)**2
            delta = float((mass*m2/(lam+m2)).sum()/side**4)
            lower = m2/(4*eig[0]+m2)/(math.tan(angles[0]/2)*side)**4
            assert 0 <= lower <= delta+1e-13 and delta < 1.
            assert (delta==0.) == (muL==0.)
            print(f"B84  side={side:<2} muL={muL:g}  1-Theta={delta:.10g}"
                  f"  lower={lower:.10g}")


def free_field():
    radial = lambda r: -r*r*math.log(-math.expm1(-r))/(2*math.pi**2)
    val = it.quad(radial, 0, 45, epsabs=1e-13, epsrel=1e-13)[0]
    exact = math.pi**2/90
    assert abs(val-exact) < 1e-12
    print(f"B63  e(1) numeric={val:.14g}  exact={exact:.14g}")
    for t in (3, 10, 100, 10000, 1000000):
        rescaled = math.pi**2/1440 *t*(3*t*t+3*t+1)/(t+1)**3
        ratio = rescaled/(math.pi**2/480)
        assert 1-2/t <= ratio < 1.
        print(f"B72  s={t:<7} s^4*d(s)={rescaled:.12g}  limiting_ratio={ratio:.10g}")
    # The conditional signal in B67 on a finite discretization. Four-dimensional
    # torus, Laplacian plus R^-2. Posterior precision adds 1/sigma^2 in the shell.
    R, sigma2 = 15, .5
    n = R**4
    lap = sp.diags([2*np.ones(R),-np.ones(R-1),-np.ones(R-1),-1.,-1.],
                   [0,1,-1,R-1,1-R],shape=(R,R),format="csr")
    P = sp.eye(n,format="csr")/R**2
    for k in range(4):
        P += sp.kron(sp.eye(R**k),sp.kron(lap,sp.eye(R**(3-k))),format="csr")
    dist = abs(np.indices((R,)*4).reshape(4,-1)-R//2).max(axis=0)
    delta = np.array(dist == 0, dtype=float)
    last = 1.
    for l in range(1, 7):
        outer = dist > l
        ridge = sp.diags((~outer)*(dist != 0)/sigma2)
        cov = []
        for A in (P+ridge, P+ridge+sp.diags(outer.astype(float)*1e7)):
            x, status = conjugate_gradient(A, delta, atol=1e-15, rtol=1e-13, maxiter=5000)
            assert status == 0
            cov.append(delta@x+sigma2)
        # Use the exactly fixed exterior as well, without the ridge approximation.
        I = np.flatnonzero(~outer)
        y, status = conjugate_gradient((P+ridge).tocsr()[I][:,I], delta[I], atol=1e-15, rtol=1e-13)
        assert status == 0
        fixed = delta[I]@y+sigma2
        assert fixed <= cov[1]+5e-13 and abs(cov[1]-fixed)<1e-7
        info = math.log(cov[0]/fixed)/2
        assert 0 < info < last
        last = info
        print(f"B69  finite 4D Gaussian diagnostic  shell={l}  CMI={info:.10g}")
    for n in (2, 7, 13, 26):
        grid = np.linspace(-.5,.5,601)
        density = BSpline.basis_element(np.arange(n+1, dtype=float))((grid+1)*n/2)*n/2
        slope = np.max(abs(np.diff(np.log(density))/np.diff(grid)))
        assert slope <= 2*(n-1)+1e-10
        print(f"B65  coding n={n:<2} sampled log-slope={slope:.9g}  bound={2*(n-1)}")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--source-root", help="Pinned October checkout or its YM subdirectory.")
    args = p.parse_args()
    check_hashes(args.source_root)
    algebra()
    local_lp()
    sparse_patches()
    parabolic()
    check_small_heatbath()
    ising_strip()
    single_pin()
    free_field()
    print("ok: finite identities and diagnostics only. No continuum gap certified.")


if __name__ == "__main__":
    main()
