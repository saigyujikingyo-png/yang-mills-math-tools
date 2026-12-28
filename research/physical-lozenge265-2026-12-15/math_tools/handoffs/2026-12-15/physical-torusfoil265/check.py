"""Reproducible TFL checks. No Wilson samples, downloads or generated files."""
from fractions import Fraction as R
from itertools import product
from math import comb, factorial, gcd, prod
from pathlib import Path
import os
import re
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / "Audit.lean"
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end="")
    proc.check_returncode()
    results = re.findall(r"'TorusFoil265\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, "") for name in re.findall(
        r"'TorusFoil265\.(\w+)' does not depend on any axioms", proc.stdout))
    names = re.findall(r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE)
    assert len(results) == len(names) and len(names) >= 24
    assert sorted(name for name, _ in results) == sorted(names)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in results)
    print("Lean declarations checked", len(names))


def doubled_roots(d):
    """Row generators for 2 D_d^+, with one redundant generator."""
    eye = np.eye(d, dtype=object)
    return np.vstack([2*(eye[:-1]-eye[1:]), 2*(eye[-2]+eye[-1]), np.ones(d, dtype=object)])


def in_plus(v):
    """v holds doubled coordinates."""
    r = v[0] % 2
    return all(v % 2 == r) and sum((v-r)//2) % 2 == 0


def solve(a, b, upper):
    """Triangular exact back substitution. Each requested solution is integral."""
    v = np.zeros(len(b), dtype=object)
    rows = reversed(range(len(v))) if upper else range(len(v))
    for i in rows:
        v[i], rem = divmod(b[i] - a[i] @ v, a[i, i])
        assert rem == 0
    assert np.array_equal(a @ v, b)
    return v


def lattice():
    A = np.kron(np.eye(3, dtype=object), doubled_roots(8))
    D = doubled_roots(24)
    pairs = np.vstack([np.hstack([A, 0*A]), np.hstack([0*D, D])])
    # Simultaneous integer row reduction of (P,Q), using P-Q as pivot data.
    def pivot(i, j):
        return pairs[i, j] - pairs[i, 24+j]

    for i in range(24):
        for j in range(i+1, len(pairs)):
            while pivot(j, i):
                pairs[i] -= (pivot(i, i)//pivot(j, i))*pairs[j]
                pairs[[i, j]] = pairs[[j, i]]
        assert pivot(i, i)
        if pivot(i, i) < 0:
            pairs[i] *= -1
        for j in range(i):
            pairs[j] -= (pivot(j, i)//pivot(i, i))*pairs[i]
    assert np.array_equal(pairs[24:, :24], pairs[24:, 24:])
    P, Q = pairs[:24, :24], pairs[:24, 24:]
    W = P-Q                 # rows are twice a basis of Lambda
    C = W @ (P+Q).T         # C_ij = 8 e_i.f(e_j)
    assert not np.any(np.diag(C) % 8)
    assert not np.any((C+C.T) % 8)
    B = np.triu(C % 8, 1)
    B = B - B.T             # B_ij = 8 e_i.B e_j
    assert not np.any((C-B) % 8)
    assert not np.any(B+B.T)
    for w in np.vstack([A, D]):
        solve(W.T, w, False)
    for a, b in zip(P, Q):
        assert all(in_plus(block) for block in a.reshape(3,8)) and in_plus(b)
    # Four equivalent labels (w,l) <-> (p,q), exact integer arithmetic.
    rng = np.random.default_rng(265)
    gram = W@W.T
    for _ in range(240):
        u, l = rng.integers(-8, 9, size=(2,24)).astype(object)
        rhs = 8*l + (B+gram)@u
        assert not np.any(rhs % 2)
        p = solve(W, rhs//2, True)
        q = p-W.T@u
        assert all(in_plus(block) for block in p.reshape(3,8))
        assert in_plus(q)
        assert np.array_equal(solve(W.T, p-q, False), u)
        assert np.array_equal(W@(p+q)-B@u, 8*l)
        assert p@p-q@q == 8*(l@u)
    w = solve(W.T, np.array([1]*8+[0]*16, dtype=object), False)
    k = solve(W.T, 2*(np.eye(24,dtype=object)[0]+np.eye(24,dtype=object)[8]), False)
    assert (k@B@w) % 8 == 2     # 1/4. Reversing just the eigenvector leaves -1.
    assert max(abs(x) for x in B.flat) < 8
    print("TFL2-4 exact basis, covolume, labels, phase",
          R(prod(np.diag(W)), 2**24), 240, R((k@B@w) % 8, 8))
    return B.astype(np.int64)


def geometry(B):
    rng = np.random.default_rng(5265)
    count = 0
    faces = 0
    # 16 times the boundary area in integral basis coordinates.
    def chain(path):
        return sum(int(a@B@b) for a,b in zip(path, path[1:]))
    for n,M,h in product([2,3,6],[3,4,7,8],range(-9,10)):
        base = rng.integers(-3,4,(n,M,24))
        k,w = rng.integers(-4,5,(2,24))
        def at(t,j):
            m,i = divmod(t,n)
            q,r = divmod(j-m*h,M)
            return base[i,r]+m*k+q*w
        rows = np.array([[at(t,j) for j in range(M+1)] for t in range(n+1)])
        area = 0
        for lower, upper in zip(rows, rows[1:]):
            subtotal = 0
            for j in range(M):
                p,s,r,q = lower[j],upper[j],upper[j+1],lower[j+1]
                oriented = chain([p,s,r,q,p])
                assert oriented == (s-p)@B@(r-p)-(q-p)@B@(r-p)
                assert oriented == (r-s)@B@(q-s)-(p-s)@B@(q-s)
                assert chain([p,q,r,s,p]) == -oriented
                subtotal += oriented
                faces += 1
            shift = upper[0]-lower[0]
            assert subtotal == 2*(shift@B@w)+chain(upper-upper[0])-chain(lower-lower[0])
            area += subtotal
        assert area == 2*(k@B@w)
        assert chain(rows[-1]-rows[-1,0])-chain(rows[0]-rows[0,0]) == (
            -2*(at(0,-h)-at(0,0))@B@w)
        assert np.array_equal((rows[-1,:M]-rows[0,:M]).sum(axis=0),M*k-h*w)
        count += 1
    periods = 0
    for d,l,z in product(range(1,25), range(1,24), range(-24,25)):
        g = gcd(d-z,l)
        m,r = (d-z)//g,l//g
        a = pow(m,-1,r) if r>1 else 0
        b = (m*a-1)//r
        assert m*a-r*b == 1
        shift = a*(d+z)+b*l
        assert a*(d-z)-b*l == g and r*(d+z)+m*l == 2*r*d
        assert g*2*r*d == 2*d*l
        assert all(t%g == 0 and (x-t//g*shift)%(2*r*d) == 0
                   for t,x in [(d-z,d+z),(-l,l)])
        if not z:
            assert (2*r*d//g)%2 == 0
        periods += 1
    print("TFL5-10,25 exact toruses, faces, diagonal bases",count,faces,periods)


def kernels():
    # Relative phase of a row Fourier eigenfunction. The wrong sign is observable.
    xs, weights = np.polynomial.legendre.leggauss(96)
    z1,weights = (xs+1)/2,weights/2
    err = []
    wrong = []
    for M,z,m in product([3,7,19],[.07,.43,.91],[-1,1,2]):
        phase = m/4
        kernel = np.sqrt(M/2)*sum(np.exp(-np.pi*M*(z1-z+k)**2/2+2j*np.pi*phase*k)
                                  for k in range(-8,9))
        for l in [-1,0,1]:
            p = l+phase
            ref = np.exp(-2*np.pi*p*p/M)
            err.append(abs(weights@(kernel*np.exp(2j*np.pi*p*(z1-z)))-ref))
            if m == 1:
                wrong.append(abs(weights@(kernel*np.exp(-2j*np.pi*p*(z1-z)))-ref))
    assert max(err)<8e-14 and max(wrong)>.4
    print("TFL13 quadratures, maximum error, reversed sign error",len(err),max(err),max(wrong))
    # One real oscillator and its vacuum, including the vertex constant.
    grid = np.linspace(-11,11,14001)
    err = []
    for M,j,x in product([5,16,45],[1,2,4],[-.8,0.,.5]):
        omega = 2*np.sin(np.pi*j/M)
        gamma = 2*np.arcsinh(omega/2)
        kernel = np.exp(-np.pi*((x-grid)**2/2+omega**2*(x*x+grid**2)/4))/np.sqrt(2)
        vac = np.exp(-np.pi*np.sinh(gamma)*grid**2/2)
        ans = (grid[1]-grid[0])*(kernel@vac)
        err.append(abs(ans-np.exp(-gamma/2-np.pi*np.sinh(gamma)*x*x/2)))
    assert max(err)<2e-12
    # Vacuum correction after common area subtraction.
    I = weights @ np.arcsinh(np.sin(np.pi*z1))
    residual = []
    for M in [31,64,127,256]:
        part = np.arcsinh(np.sin(np.pi*np.arange(1,M)/M)).sum()
        residual.append(abs(M*(M*I-part)-np.pi/6))
    assert max(residual)<2e-4 and residual[-1]<4e-6
    print("TFL14-15 vacuum integrals and scaled endpoint residual",len(err),max(err),residual[-1])
    # Independent 2-dimensional skew Gaussian Poisson check.
    vec = np.array(list(product(range(-8,9),repeat=2)))
    err = []
    for x,y,m in product([0.,.33,.5],[.72,1.,1.4],[-1,0,1,3]):
        shift = (m/4)*np.column_stack([vec[:,1],-vec[:,0]])
        # Keep the original shift in both formulas so that w dot B*w is zero.
        w2 = (vec**2).sum(axis=1)
        gap = vec[None,:,:]-x*vec[:,None,:]
        direct = np.exp(-np.pi*(gap**2).sum(axis=2)/(2*y) + 2j*np.pi*(shift@vec.T))/(2*y)
        dual = np.exp(-2*np.pi*y*((vec[None,:,:]+shift[:,None,:])**2).sum(axis=2)
                      +2j*np.pi*x*(vec@vec.T))
        mass = np.exp(-np.pi*y*w2/2)
        err.append(abs(mass@(direct-dual).sum(axis=1)))
    assert max(err)<1e-12
    print("TFL16-17 Poisson checks, maximum error",len(err),max(err))


def gauges():
    rng = np.random.default_rng(1265)
    count = 0
    for N in [16,32,48,64]:
        for _ in range(80):
            a = rng.integers(0,4,size=N-1)
            labels = np.arange(1,N)
            weights = np.arange(N)*0
            weights[:-1] = a[::-1].cumsum()[::-1]
            rho2 = N-1-2*np.arange(N)
            # N^2 c_N, using centered coordinates and using the Cartan inverse.
            first = N*(weights@weights+weights@rho2)-weights.sum()**2
            gram = N*np.minimum.outer(labels,labels)-np.outer(labels,labels)
            second = a@gram@a + N*a@(labels*(N-labels))
            u = labels[:N//2]@a[:N//2]
            v = (N-labels[N//2:])@a[N//2:]
            assert first == second and 2*first >= N*N*(u+v)
            assert (a@labels-u+v)%N == 0
            count+=1
    partitions = [1]+[0]*120
    for i in range(1,len(partitions)):
        for j in range(i,len(partitions)):
            partitions[j] += partitions[j-i]
    for n in range(121):
        assert sum(partitions[k]*partitions[n-k] for k in range(n+1)) <= 4**n
    err = []
    for t,b in product([.1,.27,.39],np.arange(16)/16):
        q = complex(t*np.exp(2j*np.pi*b))
        by_partition = abs(sum(p*q**n for n,p in enumerate(partitions)))**2
        by_product = prod(abs(1-q**j)**-2 for j in range(1,121))
        err.append(abs(by_partition-by_product))
        assert prod((1+t**j)**-2 for j in range(1,121))-1e-13 <= by_product
        assert by_product <= prod((1-t**j)**-2 for j in range(1,121))+1e-13
    assert max(err)<3e-13
    print("TFL19-21 Casimir tables, partition products, maximum error",count,len(err),max(err))


def ranks():
    # A finite orthogonal unitary matrix basis and both signs reproduce
    # the first two Haar moments in TFL27. Not samples of a Wilson action.
    err = []
    for d in range(2,9):
        z = np.exp(2j*np.pi*np.arange(d)/d)
        basis = np.array([sign*np.roll(np.diag(z**m), j, axis=0)
                          for sign,j,m in product([1,-1],range(d),range(d))])
        kernel = np.einsum("aij,bji->ab",basis,basis)/len(basis)
        assert np.linalg.norm(kernel.sum(axis=0))<1e-12
        expected = np.r_[np.full(d*d,1/d),np.zeros(d*d)]
        err.append(np.max(abs(np.linalg.svd(kernel,compute_uv=False)-expected)))
    assert max(err)<1e-13
    print("TFL27 finite orthogonal bases and maximum singular-value error",len(err),max(err))
    tail=[]
    largest=[]
    res=[]
    for M in [64,96,128,192,256,384,512]:
        # Covariance precision on a scalar ring, with two given windows.
        k = np.arange(M)
        s = np.sin(np.pi*k/M)
        h = 2*s*np.sqrt(1+s*s)
        coeff = np.fft.ifft(h).real
        H = coeff[(k[:,None]-k[None,:])%M]
        J = k[M//16:7*M//16]
        K = J+M//2
        U = np.r_[J,K]
        assert np.linalg.eigvalsh(H[np.ix_(U,U)])[0] >= h[1]*(1-len(U)/M)-1e-12
        def white(indices):
            vals,vecs = np.linalg.eigh(H[np.ix_(indices,indices)])
            return (vecs/np.sqrt(vals))@vecs.T
        cross=H[np.ix_(J,K)]
        z=(J[:,None]-K[None,:])/M
        # -sum_l 1/(pi (z+l)^2) = -pi csc(pi z)^2.
        err0=np.max(abs(M*M*cross+np.pi/np.sin(np.pi*z)**2))
        res.append(err0*M*M)
        sv=np.linalg.svd(white(J)@cross@white(K),compute_uv=False)
        largest.append(sv[0])
        tail.append(sum(sv[8:]**2))
        assert sv[0]<.98
        overlaps=(1-sv**2)**.25/np.sqrt(1-sv**2/4)
        assert all(overlaps<=1+1e-14)
        assert 2*(1-prod(overlaps[4:]))<=2*sum(sv[4:]**2)+1e-12
    assert max(res)<6000 and max(tail)<1e-10
    print("TFL28-32 finite rings, maximum scaled kernel residual, top coefficient, rank-8 squared tail",
          len(res),max(res),max(largest),max(tail))


def arctan_inv(q,n):
    return sum(R((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(n+1))


def expneg(y,n):
    return sum((-y)**k/factorial(k) for k in range(n+1))


def certificate():
    # Machin's identity by tangent addition, then alternating upper/lower sums.
    twice = lambda x: 2*x/(1-x*x)
    c4 = twice(twice(R(1,5)))
    assert (c4-R(1,239))/(1+c4/239) == 1
    lo = 4*arctan_inv(5,13)-arctan_inv(239,4)
    hi = 4*arctan_inv(5,12)-arctan_inv(239,5)
    assert R("0.785398163397448")<lo<hi<R("0.785398163397449")
    xl,xh = R("0.4559381"),R("0.4559382")
    assert xl<expneg(hi,15)<expneg(lo,16)<xh

    def tail(j):
        return 2*xh**j/(1-xh)
    a = (1+2*xl**16,1+2*xh**16+tail(64))
    b = (2*xl**4,2*xh**4+tail(36))
    c = (2*(xl-xh**9)-tail(25),2*(xh-xl**9)+tail(25))
    assert all(0<l<h for l,h in (a,b,c))

    def theta(d,side):
        val = -c[1-side]**d/2
        for k in range(d//2+1):
            sign = (-1)**k
            r = side if sign>0 else 1-side
            val += sign*comb(d,2*k)*a[r]**(d-2*k)*b[r]**(2*k)
        return val
    for d,lower,upper in [(8,"0.5593022","0.5593031"),(24,"-0.574918","-0.574910")]:
        data = (theta(d,0),theta(d,1))
        print("TFL38-39 rational intervals, display rounded",d,*map(float,data))
        assert R(lower)<data[0]<data[1]<R(upper)
    assert theta(8,0)**3*(-theta(24,1))>R("0.1")
    t = R(1,1)/sum(R(1,factorial(i)) for i in range(11))**80
    assert 0 < t < R(2,10**35)
    tail_ratio = 16*12**24*t/(1-4*t)
    assert tail_ratio < R(3,10**8)
    assert 2*theta(8,0)**3*theta(24,1)+tail_ratio < -R(1,5)
    print("TFL40 tail/t rational upper bound, display rounded",float(tail_ratio))


if __name__ == "__main__":
    if sys.flags.optimize:
        raise RuntimeError("Enable assertions to run this audit")
    geometry(lattice())
    kernels()
    gauges()
    ranks()
    certificate()
    if "--lean" in sys.argv:
        lean()
    print("TFL checks passed")
