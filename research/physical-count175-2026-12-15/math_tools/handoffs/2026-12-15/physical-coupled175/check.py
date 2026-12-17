"""Coupled 175. Deterministic finite calculations. No files or production draws."""
from fractions import Fraction as Fr
from itertools import product
from pathlib import Path
from math import pi, sin, asinh, tanh, sqrt, erfc, erf
import argparse
import os
import re
import subprocess

for _var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_var] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(20261217175)
ERRORS = {}


def near(name, a, b, tol=3e-10):
    a, b = map(np.asarray, (a, b))
    error = float(np.max(abs(a-b))/max(1., float(np.max(abs(b)))))
    if not error <= tol:
        raise AssertionError((name, error, a.shape, b.shape))
    ERRORS[name] = max(error, ERRORS.get(name, 0.))


def inventory():
    tags = []
    for md in HERE.glob("*.md"):
        body = md.read_text()
        tags += list(map(int, re.findall(r"\\tag\{JX(\d+)\}", body)))
        for name in re.findall(r"\]\(([^ )#]+)(?:#[^)]*)?\)", body):
            assert "://" in name or (md.parent/name).is_file(), (md, name)
        assert body.count(r"\[") == body.count(r"\]"), md
        assert body.count(r"\(") == body.count(r"\)"), md
    assert sorted(tags) == list(range(1, 132)), sorted(tags)
    print("JX1–131   unique labels, delimiters, relative links")


def lean():
    root = HERE.parents[3]/"VerifiedCore"
    release = (root/"lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    paths = sorted((root/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    assert paths, "read-only Mathlib cache not found"
    source = HERE/"Audit.lean"
    assert not re.search(r"\b(sorry|axiom|admit)\b", source.read_text())
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, paths)))
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(source)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          env=env, cwd=HERE, text=True)
    if proc.returncode:
        print(proc.stdout)
        proc.check_returncode()
    formal = re.findall(r"^theorem (\w+)", source.read_text(), re.M)
    names = re.findall(r"'Coupled175\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    names += [(a, "") for a in re.findall(
        r"'Coupled175\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert sorted(x[0] for x in names) == sorted(formal)
    assert all((not s) or set(s.split(", ")) <= {"propext", "Quot.sound", "Classical.choice"}
               for _, s in names)
    print("Lean 4.32.0", len(names), "finite theorems, standard axioms only")


def exact_bridge():
    # Four-state non-uniform reversible chain, with a non-injective hard label.
    mass = np.array([1, 2, 3, 4], dtype=int)
    edge = np.array([[0, 1, 2, 1], [1, 0, 3, 2], [2, 3, 0, 1], [1, 2, 1, 0]])
    steps = edge*(12//mass[:, None])
    steps += np.diag(128-steps.sum(1))
    assert np.array_equal(mass[:, None]*steps, mass[None, :]*steps.T)
    labels = np.array([0, 1, 2, 1])
    h = np.eye(3, dtype=int)[labels]
    m = 6
    probs = np.array([[Fr(int(n), 128) for n in row] for row in steps])
    powers = [np.linalg.matrix_power(probs, i) for i in range(m+1)]
    rho = np.array([Fr(int(n), 10) for n in mass])
    score = np.array([[0, 4, 1, 3], [-2, 0, 1, 4], [1, -2, 0, 3], [2, 3, 2, 0]])
    u = np.array([1, 1, 0, 1])
    v = u[:, None]*h
    # Two masks at times 1 and 5. They need not match under reversal.
    g1, g5 = np.array([1, 3, 0, 4]), np.array([4, 2, 3, 1])
    total, success, loss, endpoint = 0, 0, 0, 0
    cond_sum = [[0]*3 for _ in range(4)]
    risk = [0]*4
    for state in product(range(4), repeat=m+1):
        i, j = state[0], state[-1]
        wt = int(mass[i])
        for x, y in zip(state, state[1:]):
            wt *= int(steps[x, y])
        total += wt
        base = wt*int(u[i])*int(u[j])
        if labels[i] != labels[j]:
            for k in range(2, 5):
                risk[state[k]] += base
        amt = base*int(g1[state[1]])*int(g5[state[5]])
        success += amt*int(labels[i] != labels[j])
        stop = np.dot(h[state[5]]-h[state[1]], h[j]-h[i])
        endpoint += amt*int(stop)
        loss += wt*16*(int(labels[i] != labels[state[1]])+int(labels[j] != labels[state[5]]))
        z = state[3]
        increment = int(score[z, state[4]]-score[z, state[2]])
        for a in range(3):
            cond_sum[z][a] += amt*int(h[j, a]-h[i, a])*increment
    assert total == 10*128**m
    assert success > 0 and abs(endpoint-2*success) <= 2*loss

    def mask(channel):
        return np.array([Fr(int(i), 4) for i in channel])[:, None]

    a, b = mask(g1), mask(g5)
    # Cut at either measured site. The product of the two conditional reports
    # is unchanged when its mask changes sides.
    def signed(left, right):
        return left[:, :1]*right[:, 1:]-left[:, 1:]*right[:, :1]

    start = np.column_stack((u, v))
    x1 = probs@start
    left, right = a*x1, b*x1
    q = (signed(powers[4]@left, right)-signed(left, powers[4]@right))/2
    assert sum(rho*np.sum(h*q, axis=1)) == Fr(endpoint, 2*16*total)
    assert np.array_equal(signed(left, powers[4]@right), signed(x1, a*(powers[4]@right)))
    left2, right4 = probs@left, probs@right
    left3, right3 = probs@left2, probs@right4
    probes = signed(left3, (score*probs)@right4)-signed((score*probs)@left2, right3)
    assert any(y != 0 for y in probes.ravel())
    for z, j in product(range(4), range(3)):
        assert rho[z]*probes[z, j] == Fr(cond_sum[z][j], total*16)

    def variance(a):
        return probs@np.sum(a*a, axis=1)-np.sum((probs@a)**2, axis=1)

    info = np.zeros(4, dtype=object)
    for t in range(2, 5):
        for j in range(3):
            hj = u[:, None]*(h-np.eye(3, dtype=int)[j])
            predicted = powers[t-1]@hj
            vv = variance(predicted)
            info += (powers[m-t]@v[:, j])*vv
            # JX90. Explicit pair laws for two endpoints sharing the
            # initial step, and for two independent endpoints.
            moment = hj@hj.T
            for z in range(4):
                branch = powers[t-1].T@np.diag(probs[z])@powers[t-1]
                separate = np.outer(powers[t][z], powers[t][z])
                assert np.sum((branch-separate)*moment) == vv[z]
                assert np.array_equal(branch.sum(0), powers[t][z])
            # JX91. At each possible middle state enumerate the score
            # difference from a fresh independent step. Compare with the
            # conditional covariance formed by subtracting the mean.
            for z in range(4):
                steps_z = probs[z]
                score_z = score[z]
                product_z = np.outer(steps_z, steps_z)
                pair = product_z*(score_z[:, None]-score_z[None, :])
                fresh = pair.sum(1)@predicted
                covar = ((steps_z*score_z)@predicted
                         -(steps_z@score_z)*(steps_z@predicted))
                assert np.array_equal(fresh, covar)
                gram = (predicted@predicted.T)
                cross = np.sum(np.outer(pair.sum(1), pair.sum(1))*gram)
                assert cross == covar@covar
    assert 0 < rho@info <= 4*(rho@u)
    for j in range(4):
        assert rho[j]*info[j] <= Fr(2*risk[j], total)
    for initial in (u[:, None], v, start):
        sq = lambda y: np.sum(y*y, axis=1)
        telescoped = sum(rho@variance(powers[t-1]@initial) for t in range(2, 5))
        assert telescoped == rho@(sq(probs@initial)-sq(powers[4]@initial))
        cur, spent = initial, 0
        for mu in (a, b, b, a, b):
            predicted = probs@cur
            spent += rho@(variance(cur)+(1-mu[:, 0]**2)*sq(predicted))
            cur = mu*predicted
        assert spent == rho@(sq(initial)-sq(cur))
    # JX94–100. The endpoint window excludes site 2. Select that
    # site in the interior, so all counted mismatches actually return.
    # Common integer denominator for every forecast at times 2,3,4,5.
    den = 128**4
    score_sum = norm_sum = block_sum = diagonal_sum = hit = trigger = 0
    episodes = [0,0,0]
    signal = sum(rho[i]*powers[m][i,j] for i,j in product(range(4),repeat=2)
                 if u[i]*u[j] and labels[i]!=labels[j])
    target = rho[2]*info[2]
    forecast = {}
    for i,k in product(range(4),range(2,6)):
        z = u[:,None]*(h-h[i])
        forecast[i,k] = (den*(powers[m-k]@z)).astype(int)
    dot = lambda a,b: sum(int(x)*int(y) for x,y in zip(a,b))
    for path in product(range(4),repeat=m+1):
        i,j=path[0],path[-1]
        if not u[i]:
            continue
        w = int(mass[i])
        for x,y in zip(path,path[1:]):
            w *= int(steps[x,y])
        predicted = lambda t: forecast[i,t][path[t]]
        net = np.zeros(3,dtype=int)
        count = 0
        a0 = None
        for k in range(2,6):
            if k<5 and path[k]==2:
                if a0 is None:
                    a0=k
                delta=predicted(k+1)-predicted(k)
                diagonal_sum += w*dot(delta,delta)
            elif a0 is not None:
                change = predicted(k)-predicted(a0)
                net += change
                block_sum += w*dot(change,change)
                a0 = None
                count += 1
        episodes[count] += 1
        norm_sum += w*dot(net,net)
        signed_value = dot(net,h[j]-h[i])
        score_sum += w*int(u[j])*signed_value
        if count and u[j] and labels[i]!=labels[j]:
            hit += w
            if Fr(signed_value,den) > target/(2*signal):
                trigger += w
    assert min(episodes)>0
    assert diagonal_sum==block_sum==norm_sum==score_sum*den
    assert Fr(score_sum,total*den)==target
    assert target<=2*Fr(hit,total) and Fr(trigger,total)>=target/8
    print("JX94–100    episodes 0,1,2",episodes,"exact directed return",target)
    # JX104–111. Discrete comparison on seven dyadic horizons with
    # a nonconstant spatial weight. No time interpolation is needed.
    K = np.array(probs,dtype=float)
    R = np.array(rho,dtype=float)
    w = np.exp(.3*np.arange(4)**2)
    ks = [np.linalg.matrix_power(K,i) for i in range(257)]
    def realvar(z):
        return K@np.sum(z*z,axis=1)-np.sum((K@z)**2,axis=1)
    f = np.array([np.maximum(0.,realvar(ks[t-1]@start)) for t in range(1,257)])
    grouped=0.
    for duration in (4,8,16,32,64,128,256):
        saved = np.zeros(4)
        for t in range(2,duration-1):
            curr = sum((ks[duration-t]@v[:,j])*realvar(
                ks[t-1]@(u[:,None]*(h-np.eye(3,dtype=int)[j]))) for j in range(3))
            assert np.all(curr<=2*f[t-1]+1e-14)
            saved += np.sqrt(np.maximum(curr,0.))
        bbar = saved*saved/duration
        assert np.all(bbar<=4*np.sqrt(np.arange(1,duration+1)/duration)@f[:duration]+1e-12)
        grouped += (R*w)@bbar
    assert 0<grouped<=4/(1-1/sqrt(2))*((R*w)@f.sum(0))
    print("JX104–111   seven dyadic horizons, total weighted mass",grouped)
    print("JX8–15,49–53,90–91  16,384 exact paths, non-uniform law and unequal masks")
    print("  gated mismatch", Fr(success, 16*total), "information mass", rho@info)


def trial_counts():
    # JX114–117. Exact distributions of scores in {0,1,2}. Integer
    # polynomial convolution gives the entire finite sampling error law.
    # q=1/2 and d=1 make K=256 independent draws at each boundary.
    left, right=(1,2,1),(1,1,2)
    q = Fr(1,2)
    k = int(32/q**3)
    assert k==256
    def pgf(coeff):
        poly = [1]
        for _ in range(k):
            new = [0]*(len(poly)+2)
            for i,c in enumerate(coeff):
                for j,p in enumerate(poly):
                    new[i+j] += c*p
            poly = new
        return poly
    a,b = pgf(left), pgf(right)
    assert sum(a)==sum(b)==4**k
    weights = np.convolve(np.array(a[::-1],dtype=object),np.array(b,dtype=object))
    denom = 4**(2*k)
    assert sum(weights)==denom
    mean = Fr(sum((i-2*k)*w for i,w in enumerate(weights)),k*denom)
    assert mean==Fr(1,4)
    variance = sum(Fr(w,denom)*(Fr(i-2*k,k)-mean)**2 for i,w in enumerate(weights))
    assert variance==Fr(19,16*k)
    tail = Fr(sum(w for i,w in enumerate(weights) if abs(Fr(i-2*k,k)-mean)>=q/2),denom)
    assert 0<tail <= 4*variance/q**2 <= q/4
    for d in (1,3,17,201):
        for q0 in (Fr(1,2),Fr(1,4),Fr(1,64),Fr(1,2**27)):
            n=32*d/q0**3
            assert 8*d/(n*q0**2) == q0/4
    print("JX114–118   exact two-boundary score law, K=%d, tail %.9g"%(k,float(tail)))


def layers():
    # Finite weighted gradient on a nonuniform 7-cycle. Both the
    # normal equations and the spectral formula are checked.
    n = 7
    x = np.arange(n)
    rho = (1.+x)**2
    rho /= rho.sum()
    D = np.roll(np.eye(n), 1, axis=1)-np.eye(n)
    h = np.eye(3)[x % 3]
    y = .4*np.cos(2*pi*x/n)+.1*x
    tests = 0
    for duration, kappa in product((1., 4., 35.), (.25, 1., 4.)):
        signal = dual = norm = 0.
        for j in range(-2,3):
            w = np.exp(-kappa*(y-j)**2)
            d = rho*w
            a = np.diag(d)
            lap = D.T@a@D
            roots = np.sqrt(d)
            op = lap/np.outer(roots,roots)
            spec, vectors = np.linalg.eigh(op)
            assert spec.min()>-5e-12
            spec = np.maximum(spec,0.)
            vec = vectors.T@(roots[:,None]*h)
            rate = duration*spec/(1+duration*spec)
            g = np.linalg.solve(a+duration*lap, a@h)
            obj = np.sum(d[:,None]*((h-g)**2+duration*(D@g)**2))
            near("JX88 layered infimum",obj,np.sum(rate[:,None]*vec**2))
            assert np.all(-np.expm1(-spec)*rate <= 2*spec/(1+spec)+1e-14)
            flow = (w[:,None]*(D@h)+.1*np.sin(x[:,None]+j+np.arange(3)))
            q = np.sqrt(duration)*(D.T@(rho[:,None]*flow))/rho[:,None]
            read = np.sum(rho[:,None]*h*q)
            split = np.sum(rho[:,None]*((h-g)*q+np.sqrt(duration)*flow*(D@g)))
            near("JX87–88 weighted split", read, split)
            near("JX87 zero source", rho@q, 0.)
            signal += read
            dual += obj
            norm += np.sum((rho/w)[:,None]*(q**2+flow**2))
            tests += 1
        assert 0 < signal**2 <= (1+1e-12)*dual*norm
    print("JX87–89     %d layers, weighted duality and independent spectral minima"%tests)


def heat_bridge():
    # Fourier circle: every product below fits strictly below Nyquist.
    n = 65
    x = 2*pi*np.arange(n)/n
    k = np.fft.fftfreq(n, 1/n)
    transform = lambda v, m: np.fft.ifft(np.fft.fft(v)*m).real
    d = lambda v: transform(v, 1j*k)
    heat = lambda t, v: transform(v, np.exp(-t*k*k))
    probe = .5*np.sin(2*x)+.55*np.cos(x)
    mu = .74+.17*np.sin(x)-.03*np.cos(2*x)
    u = .5+.15*np.sin(2*x)-.13*np.cos(x)
    v = u*(np.sin(x)+.2*np.cos(2*x))
    points, weights = np.polynomial.legendre.leggauss(25)
    residuals = []
    for durations in ([.20, .20, .20, .20, .20], [.23, .18, .21, .16, .19, .27]):
        times = np.cumsum([0.]+durations)
        m = times[-1]
        grid = len(durations)

        def propagate(values, intervals):
            out = [values]
            for dt in intervals:
                out.append(mu*heat(dt, out[-1]))
            return out

        left = [propagate(g, durations) for g in (u, v)]
        right = [propagate(g, durations[::-1])[::-1] for g in (u, v)]
        money = np.zeros(n)
        source = np.zeros(n)
        test = [0., 0., 0.]
        for j in range(1, grid-1):
            dt = durations[j]
            L = [g[j] for g in left]
            R = [g[j+1] for g in right]
            ang = lambda f, g: (f[0]*g[1]-f[1]*g[0])/2
            source += ang([heat(dt, q) for q in L], R)-ang(L, [heat(dt, q) for q in R])
            for p, w in zip(points, weights):
                t = dt*(p+1)/2
                ds = dt*w/2
                l, r = [heat(t, q) for q in L], [heat(dt-t, q) for q in R]
                charge = ang(l, list(map(d, r)))-ang(list(map(d, l)), r)
                money += ds*charge
                for ind, lag in enumerate((.00008, .00004, .00002)):
                    assert min(t, dt-t) > lag
                    pl = [heat(lag, probe*heat(t-lag, a)) for a in L]
                    pr = [heat(lag, probe*heat(dt-t-lag, a)) for a in R]
                    raw = (ang(l, pr)-ang(pl, r))/(2*lag)
                    test[ind] += ds*(raw-charge*d(probe))
        near("JX8 JX49 divergence", -d(money), source)
        near("JX9 integral", source.mean(), 0.)
        assert abs(money).max() > 1e-3
        errors = list(map(np.linalg.norm, test))
        assert 1.99 < errors[0]/errors[1] < 2.01
        assert 1.99 < errors[1]/errors[2] < 2.01
        residuals.append(errors[2])
        # Check the twice differentiated covariance identity independently.
        a,b=.13,.47
        z=.04
        l, r = heat(a-z, u), heat(b-z, v)
        g = lambda t: heat(t, d(heat(a-t, u))*d(heat(b-t, v)))
        step = 2e-5
        diff = (g(z-2*step)-8*g(z-step)+8*g(z+step)-g(z+2*step))/(12*step)
        near("JX28 mixed Gamma2", diff, 2*heat(z, d(d(l))*d(d(r))))
    print("JX27,28,49–54  Fourier heat, 2 grids, short-lag L2 errors", residuals)


def multiply(left, right):
    s, t, a, b = left[..., :1], right[..., :1], left[..., 1:], right[..., 1:]
    return np.concatenate((s*t-(a*b).sum(axis=-1, keepdims=True),
                           s*b+t*a+np.cross(a,b)),axis=-1)


def exponent(vector):
    angle = np.linalg.norm(vector,axis=-1,keepdims=True)
    return np.concatenate((np.cos(angle),np.sinc(angle/pi)*vector),axis=-1)


class Wilson:
    """8^4 Wilson geometry with a 4^4 fine-site block per coarse cell."""

    def __init__(self):
        L, self.beta = 8, 17.
        self.M, self.V, self.count = (L//4)**4, L**4, 4*L**4
        xyz = np.indices((L,)*4).reshape(4,-1).T
        site = lambda c: np.ravel_multi_index((c%L).T,(L,)*4)
        cell = lambda c: np.ravel_multi_index(((c%L)//4).T,(L//4,)*4)
        self.site, self.xyz = site, xyz
        basis = np.eye(4,dtype=int)
        roots, receive = [],[]
        for mu in range(4):
            for nu in range(mu+1,4):
                other = [k for k in range(4) if k not in (mu,nu)]
                roots.append(np.column_stack((4*site(xyz)+mu,4*site(xyz+basis[mu])+nu,
                                               4*site(xyz+basis[nu])+mu,4*site(xyz)+nu)))
                receive.append(np.column_stack(
                    [cell(xyz-a*basis[other[0]]-b*basis[other[1]])
                     for a,b in product(range(2),repeat=2)]))
        self.roots, self.receive = np.vstack(roots),np.vstack(receive)
        self.owner = np.repeat(cell(xyz),4)
        self.cells = self.owner[self.roots]
        self.sign = np.ones((4,4))
        self.sign[2:,1:] = -1
        assert np.all(np.bincount(self.roots.ravel())==6)
        assert np.all(np.bincount(self.receive.ravel())==24*256)

    def partial(self, links):
        # Differentiate all four link occurrences in the right-invariant frame.
        q = links[self.roots]*self.sign
        pair = [multiply(q[:,j],q[:,(j+1)%4]) for j in range(4)]
        cyc = [multiply(pair[j],pair[(j+2)%4]) for j in range(4)]
        val = self.beta*(1-cyc[0][:,0])
        corners = np.stack((cyc[0],cyc[1],-cyc[3],-cyc[0]),axis=1)
        return val, self.beta**.5*corners[...,1:]

    def field(self, links):
        y, p = self.partial(links)
        f = np.zeros_like(links[:,1:])
        np.add.at(f,self.roots.ravel(),p.reshape(-1,3))
        return y, f

    def z(self, y, f):
        return (np.sum(f*f)-72*self.V+12*y.sum()/self.beta)/(32*sqrt(self.M))

    def mixed(self, left, right, rank):
        # Each face changes at most once per incident coarse cell.
        a, b = left[self.roots]*self.sign, right[self.roots]*self.sign
        order = rank[self.cells]
        price = lambda m: self.beta*(1-multiply(
            multiply(m[:,0],m[:,1]),multiply(m[:,2],m[:,3]))[:,0])
        steps = np.zeros(self.cells.shape)
        for j in range(4):
            r = order[:,j,None]
            low = np.where((order<r)[...,None],b,a)
            high = np.where((order<=r)[...,None],b,a)
            steps[:,j] = (price(high)-price(low))*(~np.any(order[:,:j]==r,axis=1))
        return steps

    def aggregate(self, array):
        return np.bincount(self.owner,weights=array,minlength=self.M)


def su2():
    g = Wilson()
    U = exponent(RNG.normal(size=(g.count,3))*.102)
    y,f = g.field(U)
    root = sqrt(g.M)
    active = np.sum(f*f)
    c = active/(32*g.M)
    assert c > 576/2
    d = root*g.aggregate((f*f).sum(axis=1))/active
    near("JX19 sum", d.sum(), root)
    assert np.ptp(d)>.002
    alpha = .91
    slopes = []
    counts=0
    for trial in range(3):
        W = RNG.normal(size=f.shape)
        W /= np.linalg.norm(W)
        if trial==1:
            W = f/sqrt(active)
        if trial==2:
            W[g.owner!=1]=0
            W /= np.linalg.norm(W)
        tangent = multiply(np.column_stack((np.zeros(g.count),W/sqrt(g.beta))),U)
        # Complex-step differentiation of the polynomial frame coefficients.
        yc,fc = g.field(U+1j*1e-23*tangent)
        fy = float(np.sum(W*f))
        near("JX1 full score", yc.imag.sum()*1e23,fy)
        dz = (2*np.sum(f*fc.imag)*1e23+12*fy/g.beta)/(32*root)
        target = g.aggregate((f*W).sum(axis=1))-alpha*d*dz
        near("JX42 rank-one action",target.sum()/root,fy/root-alpha*dz)
        step = .0008
        order = RNG.permutation(g.M)
        values,filtered=[],[]
        for shift in (-step,step):
            R = multiply(exponent(shift*W/sqrt(g.beta)),U)
            newY, newF = g.field(R)
            inc = g.mixed(U,R,order)
            near("JX21 Wilson telescoping", inc.sum(axis=1),newY-y)
            delta = np.bincount(g.cells.ravel(),weights=inc.ravel(),minlength=g.M)
            filtered.append(g.z(newY,newF))
            values.append(delta-alpha*d*(filtered[-1]-g.z(y,f)))
            counts+=len(y)
        fd = (values[1]-values[0])/(2*step)
        slopes.append(np.linalg.norm(fd-target))
        near("JX23 Wilson differential",fd,target,3e-9)
        near("JX23 Wilson z", (filtered[-1]-filtered[0])/(2*step),dz,3e-9)
        # SF32 sends a quarter to each incident four-cell.
        _,partials = g.partial(U)
        work = np.sum(partials*W[g.roots],axis=-1)
        recv = np.bincount(g.receive.ravel(),weights=np.repeat(work.sum(axis=1)/4,4),
                           minlength=g.M)
        out = g.aggregate((f*W).sum(axis=1))
        near("JX79 exact cellular conservation",recv.sum(),out.sum())
        assert np.max(abs(recv-out)) > .01
        face = np.sum(partials**2,axis=-1)
        assert np.all(face<=2*y[:,None]+1e-9)
    # A genuine stationary Wilson field with opposite single-face forces.
    uniform = np.zeros((g.count,4))
    uniform[:,0]=1
    axis = g.xyz[:,0]%4
    uniform[1::4,0]=np.array([1.,0.,-1.,0.])[axis]
    uniform[1::4,1]=np.array([0.,1.,0.,-1.])[axis]
    _,zero = g.field(uniform)
    _,corners = g.partial(uniform)
    root_index = 4*np.ravel_multi_index((4,0,0,0),(8,)*4)+1
    face_forces = (corners[...,0]*(g.roots==root_index)).sum(axis=1)
    near("JX77 zero force",zero,0.)
    near("JX77 separate faces",face_forces@face_forces,34.)
    # At (0,0) each of the two faces has four distinct receiving blocks.
    share = np.bincount(g.receive.ravel(),weights=np.repeat(face_forces/4,4),
                        minlength=g.M)
    near("JX77 corner shares",share@share,8.5)
    mid = 4*np.ravel_multi_index((4,0,2,2),(8,)*4)+1
    mid_faces = (corners[...,0]*(g.roots==mid)).sum(axis=1)
    interior = np.bincount(g.receive.ravel(),weights=np.repeat(mid_faces/4,4),
                           minlength=g.M)
    near("JX77 interior shares",interior@interior,34.)
    print("JX19–23,77–79  8^4 SU(2) ordered face comparisons",counts,
          "finite derivative L2", ["%.3g"%x for x in slopes], "stationary corner/interior", share@share,interior@interior)


def common_reserve():
    count=0
    for N, M in product((1,3,5,7,11),(3,6,9)):
        for _ in range(6):
            n=N*M
            z=RNG.normal(size=n)
            b=RNG.uniform(-.45,.45,n)
            p=RNG.normal(size=M)*.2
            v=np.tile(p/N,N)
            psi=lambda y:1.+b*np.tanh(y)
            Y=lambda y:y+b*np.log(np.cosh(y))

            def move(x,shift):
                delta=0.
                for _ in range(8):
                    residue=np.sum(Y(x+shift+delta)-Y(x))-np.sum(shift)
                    delta-=residue/np.sum(psi(x+shift+delta))
                return x+shift+delta

            out=move(z,v)
            near("JX71 common norm",v@v,p@p/N)
            near("JX72 total",np.sum(Y(out)-Y(z)),p.sum())
            near("JX72 inverse",move(out,-v),z)
            s=psi(out)
            jac=np.eye(n)+np.outer(np.ones(n),(psi(z)-s)/s.sum())
            near("JX72 determinant",np.linalg.det(jac),psi(z).sum()/s.sum())
            unit=RNG.normal(size=n)
            h=1e-4
            derivative=(move(z+h*unit,v)-move(z-h*unit,v))/(2*h)
            near("JX73 derivative",derivative,jac@unit,1e-8)
            coef=RNG.normal(size=n)
            B=coef/s
            R=coef.sum()/s.sum()
            d0=unit*(s-1)
            group=B.reshape(N,M).mean(axis=1)
            totals=d0.reshape(N,M).sum(axis=1)
            contrast=sum((totals[i]-totals[j])*(group[i]-group[j])
                         for i in range(N) for j in range(i))/N
            inside=d0@(B-np.repeat(group,M))
            near("JX75 partner contrasts",inside+contrast,d0@(B-B.mean()))
            a=RNG.normal(size=M)
            d=RNG.normal(size=M); d-=d.mean()
            Ed=np.tile(d/N,N)
            Rd=coef@Ed+R*((1-s)@Ed)
            signal=float(RNG.normal())
            restored=(signal-B@np.tile(a/N,N)+B@np.tile((a-d-a.mean())/N,N)
                      +a.sum()*(B.mean()-R)-Rd+Ed@B)
            near("JX74 four-part direction",restored,signal-a.sum()*R-Rd)
            count+=1
    print("JX71–76  common reserve, nonlinear calibration, contrasts",count,"cases")


def bands():
    tests=0
    for side in (4,8,12,16):
        f=np.fft.fftfreq(side)
        omega=sum(4*np.sin(pi*x)**2 for x in np.ix_(f,f,f,f))
        for size in (1,2,4):
            keep=omega<=size**-2
            rand=RNG.normal(size=omega.shape)
            test=np.fft.ifftn(np.fft.fftn(rand)*keep).real
            energy=np.sum(test**2)
            sup=0.
            for pos in product(range(0,side,size),repeat=4):
                region=tuple(slice(k,k+size) for k in pos)
                sup+=size**4*np.max(abs(test[region]))**2
            # Four one-dimensional bounds yield at most 2^4*2^4.
            assert sup<=256*energy*(1+1e-10)
            tests+=1
        for cutoff in (.6,.9,1.,1.5,2.4):
            use=(omega>0)&(omega<=cutoff**2)
            if not use.any():
                continue
            work=RNG.random(omega.shape)
            q=np.sqrt(omega[use])
            levels=np.unique(np.r_[q,cutoff])
            active=work[use]
            hmax=max(active[q<=q0].sum()/q0**2 for q0 in levels)
            assert np.sum(active/q**2) <= (1+2*np.log(cutoff/q.min()))*hmax+1e-9
            integral=sum((levels[i]**-2-levels[i+1]**-2)*np.sum(active[q<=levels[i]])
                         for i in range(len(levels)-1))
            near("JX66 finite shells",integral+active.sum()/cutoff**2,
                 np.sum(active/q**2))
        if side>=8:
            theta=np.arccos(np.clip(1-omega/8,-1,1))
            for n in (2,3,6,10):
                val=(np.sinc(n*theta/(2*pi))/np.sinc(theta/(2*pi)))**4
                c=1152*np.mean(1-val)
                v=1152*np.mean((1-val)**2)
                near("JX32 filter margin",2*c-v,1152*np.mean(1-val**2))
                weights=np.stack([np.ones_like(omega),val,1.-omega/16])[:,omega>.7]
                cov=(9/omega.size)*(weights@weights.T)
                assert np.min(np.linalg.eigvalsh(cov)) > -1e-12
                assert cov[0,1]>0
    print("JX57–67,78   joint Gaussian Gram, Stieltjes sums and",tests,"four-torus projections")


def spatial_trials():
    # Exact enumeration of conditional vector averages. The two levels
    # of the elementary law are both nonuniform.
    law = (Fr(1,6),Fr(2,6),Fr(3,6))
    vectors = ((2,-1),(-1,0),(3,2))
    sq = lambda v: sum(x*x for x in v)
    mean = tuple(sum(law[j]*vectors[j][i] for j in range(3)) for i in range(2))
    var = sum(law[j]*sq(vectors[j]) for j in range(3))-sq(mean)
    for k in range(1,7):
        mass=expect=grid=err_mass=bad_grid=0
        for idx in product(range(3),repeat=k):
            w=Fr(1)
            for j in idx:
                w *= law[j]
            avg=tuple(Fr(sum(vectors[j][i] for j in idx),k) for i in range(2))
            observed=sq(avg)
            grid_value=sum(2**j for j in range(5) if observed>=2**j)
            bad_value=sum(2**j for j in range(5) if observed>=2**j>4*sq(mean))
            err=sq(tuple(x-y for x,y in zip(avg,mean)))
            assert observed <= 1+grid_value and grid_value<=2*observed
            assert bad_value <= 8*err
            mass += w
            expect += w*observed
            grid += w*grid_value
            err_mass += w*err
            bad_grid += w*bad_value
        assert mass==1 and expect==sq(mean)+var/k
        assert err_mass==var/k and bad_grid<=8*var/k
        assert sq(mean)<=1+grid and grid<=2*expect
    print("JX125–131   exact empirical vector laws, six batch sizes and dyadic tails")


def independent_noise():
    # Exact finite formulas for the fast Gaussian countercheck. The summation
    # below is truncated for illustration. The full bound is in CONTROLS.md.
    sigma, A = .35, 1.
    q = lambda x: erfc(x/(sqrt(2)*sigma))/2
    p = np.array([q(k-1)-q(k+1) for k in range(-9,10)])
    ell = np.arange(-9,10)
    tilted = np.exp(A*ell**2/(1-2*A*sigma**2))/sqrt(1-2*A*sigma**2)
    upper = np.sum(tilted*p**3)/2
    lo, hi = 1., 0.
    for m in (8,31,511,4096,65536):
        lam = 2**(-1/m)
        assert (1-lam**(m-1))/2 < .25
        near("JX61 exact first crossing", (1-lam**m)/2,.25)
        pieces = lam**(2*np.arange(1,m-2))*(1-lam**2)/2
        near("JX11 noise energy",pieces.sum(),(lam**2-lam**(2*(m-2)))/2)
        value = float(np.sum(tilted*p**3)*pieces.sum())
        assert hi < value < upper
        hi = value
        remain = erf(1/(sqrt(2)*sigma))**(m-1)
        assert remain < lo
        lo=remain
    assert lo < 1e-60
    print("controls     independent Gaussian, final grid retention %.3g, weighted mass %.7g"%
          (lo, hi))


def controls():
    # Two orientations of the physical box. Limits agree at finite aspect, diverge on a rod.
    for n in (64,256,2048,16384):
        E=2*asinh(sin(pi/n))
        assert abs(n*E-2*pi)<25/n**2
        iso = n*E
        rod = n*2*asinh(sin(pi/(4*n)))
        assert abs(rod-pi/2)<1/n**2
        assert rod<iso/3
    q1,q3=(1/tanh(pi*i/32) for i in (1,3))
    affinity=4*q1*q3/(q1+q3)**2
    assert .759<affinity<.760 and .437<affinity**3<.439
    assert Fr(2)-40*Fr(1,20)==0
    n=128
    i=np.arange(n)
    for k in (1,n//4):
        angle=2*pi*k*i/n
        modes=np.stack((np.sin(angle),np.cos(angle))) * sqrt(2/n)
        near("UV degenerate trace",np.sum(modes**2,axis=0),2/n)
    near("UV auxiliary rate",8*sin(pi/4)**2,4.)
    assert all(Fr(3,2**j)<Fr(1,100) for j in range(9,30))
    print("controls     Maxwell affinities %.7f %.7f, thermal geometry and UV pair"%
          (affinity,affinity**3))


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--lean",action="store_true")
    args=parser.parse_args()
    inventory()
    exact_bridge()
    trial_counts()
    layers()
    heat_bridge()
    su2()
    common_reserve()
    bands()
    spatial_trials()
    independent_noise()
    controls()
    if args.lean:
        lean()
    print("finite identities",len(ERRORS),"largest scaled error",max(ERRORS.items(),key=lambda x:x[1]))


if __name__=="__main__":
    main()

