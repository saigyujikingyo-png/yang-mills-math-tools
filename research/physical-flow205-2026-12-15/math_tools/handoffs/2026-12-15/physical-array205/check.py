"""DA finite checks. Uses only in-memory test models, no production sampling."""
from fractions import Fraction as Fr
from itertools import product, combinations
from functools import reduce
from pathlib import Path
import math
import os
import re
import subprocess
import sys

import numpy as np


HERE = Path(__file__).resolve().parent


def lean():
    core = HERE.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert libs, 'Existing Mathlib cache required'
    path = HERE / "Audit.lean"
    job = subprocess.run(["elan", "run", release, "lean", "-j2",
                          "-DwarningAsError=true", str(path)],
                         text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))))
    print(job.stdout, end="")
    job.check_returncode()
    found = re.findall(r"'Array205\.(\w+)' depends on axioms: \[([^\]]+)\]", job.stdout)
    found.extend((name, "") for name in re.findall(
        r"'Array205\.(\w+)' does not depend on any axioms", job.stdout))
    expected = re.findall(r"^theorem (\w+)", path.read_text(), re.MULTILINE)
    assert len(found) == len(set(expected)) == 45
    assert sorted(name for name, _ in found) == sorted(expected)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in found)


def close(x, y, tol=3.e-9):
    assert np.allclose(x, y, rtol=tol, atol=tol), (x, y)


def structure():
    doc = (HERE / "README.md").read_text()
    nums = [int(n) for n in re.findall(r'\\tag\{DA(\d+)\}', doc)]
    assert nums == list(range(1, 39)), nums
    for a, b in ((r'\[', r'\]'), (r'\(', r'\)'), (r'\begin{split}', r'\end{split}')):
        assert doc.count(a) == doc.count(b), (a, b)
    links = re.findall(r'\]\(([^)]+)\)', doc)
    assert all((HERE / name).is_file() for name in links if '://' not in name)
    return len(nums), len(set(links))


def tensor(mats):
    return reduce(np.kron, mats)


def norm(x):
    return float(np.sum(x*x))


def quad(x, A):
    return float(np.sum(x*(A@x)))


def projection(law, labels):
    # Isometric embedding of a statistic, in Euclidean coordinates.
    _, ids = np.unique(labels, axis=0, return_inverse=True)
    d = np.bincount(ids, weights=law)
    return np.sqrt(law[:, None]/d[None, :]) * np.eye(len(d))[ids]


def face_max(A):
    """Maximise a 3-dimensional quadratic on a box by enumerating faces."""
    best = 0.
    for status in product((-1., 0., 1.), repeat=3):
        v = np.array(status)
        free = np.flatnonzero(v == 0.)
        if len(free):
            m = A[np.ix_(free, free)]
            # Singular stationary faces are constant along a line to a lower face.
            if abs(np.linalg.det(m)) < 2.e-14:
                continue
            v[free] = np.linalg.solve(m, -(A@v)[free])
            if np.max(np.abs(v)) > 1.+1.e-10:
                continue
        best = max(best, quad(v, A))
    return best


def one_cell(rng):
    # A five-time path: centre has three states, the two arms are binary.
    state = np.array(list(product(range(3), range(2), range(2), range(2), range(2))))
    mu = rng.dirichlet([2., 2., 2.])
    law = mu[state[:, 0]]
    for i, j in ((0, 1), (0, 2), (1, 3), (2, 4)):
        ch = rng.dirichlet([.42, .42], size=3 if i == 0 else 2)
        law *= ch[state[:, i], state[:, j]]
    close(law.sum(), 1)
    vert = projection(law, state[:, [0]])
    near = projection(law, state[:, [1, 2]])
    upper = projection(law, state[:, [2]])
    far = projection(law, state[:, [3, 4]])
    B = vert.T@near@near.T@vert
    G = vert.T@far@far.T@vert
    Bplus = vert.T@upper@upper.T@vert
    assert np.linalg.eigvalsh(B-Bplus).min() > -1.e-10
    assert np.linalg.eigvalsh(B-G).min() > -1.e-10
    H = np.zeros((len(state),)*2)
    for i in range(5):
        E = projection(law, np.delete(state, i, axis=1))
        H += rng.uniform(.2, 3.) * (np.eye(len(state))-E@E.T)
    val, U = np.linalg.eigh(H)
    assert min(val) > -1.e-9
    val = np.maximum(val, 0)
    def compressed(s):
        return vert.T@(U*np.exp(-s*val))@U.T@vert
    Q = compressed(.71)
    Q2 = compressed(1.42)
    close(B@np.sqrt(mu), np.sqrt(mu))
    close(Q@np.sqrt(mu), np.sqrt(mu))
    assert np.linalg.eigvalsh(Q2-Q@Q).min() > -1.e-9
    return mu, B, G, Q, Q2, Bplus


def phase_cost(mu, P, vals):
    # L is the true squared difference / 2 for the given pair.
    r = np.sqrt(mu)
    d = norm(r[:, None]*vals)-quad(r[:, None]*vals, P)
    dist = ((vals[:, None, :]-vals[None, :, :])**2).sum(2)/2
    phase = .5*np.sum((r[:, None]*P*r[None, :])*(1.-np.exp(-dist)))
    assert d/6.-1.e-10 <= phase <= d/2.+1.e-10


def block_checks(rng):
    blocks = different = nonsemigroup = phases = inequalities = live = 0
    for trial in range(48):
        q = 2+trial%2
        data = [one_cell(rng) for _ in range(q)]
        mu, B, G, Q, Q2, Bplus = zip(*data)
        for m, b, g, z, z2, bp in data:
            blocks += 1
            different += int(norm(z@b-b@z) > 1.e-17)
            nonsemigroup += int(norm(z@z-z2) > 1.e-17)
            v = rng.normal(size=(3, 5))
            v /= np.linalg.norm(v, axis=1)[:, None]
            for P in (b, g, z, z2, bp):
                phase_cost(m, P, v)
                phases += 1
        weights = np.sqrt(tensor(mu))
        v = rng.uniform(size=(len(weights), 4))
        v /= np.linalg.norm(v, axis=1)[:, None]
        f = weights[:, None]*v
        up = tensor(Bplus)@f
        eplus = 1.-float(np.sum(up*f))
        assert norm(up-f) <= eplus+3.e-9
        vplus = 0.
        u = tensor(B)@f
        eps = 1.-float(np.sum(u*f))
        assert norm(u-f) <= eps+3.e-9
        cost = vcost = raw = 0.
        loc = []
        for j in range(q):
            def lift(P):
                return tensor([np.eye(3) if j != i else P for i in range(q)])
            vplus += norm(up)-quad(up, lift(Bplus[j]))
            vcost += norm(u)-quad(u, lift(B[j]))
            raw += norm(f)-quad(f, lift(Q[j]))
            cost += norm(u)-quad(u, lift(Q[j]))
            loc.append((np.diag(np.sqrt(mu[j])), B[j], Q[j]))
        assert vcost <= eps+1.e-9
        assert eps <= eplus+1.e-9 and vplus <= eplus+1.e-9
        assert 1-quad(f, tensor(Q)) <= raw+1.e-9
        assert raw/q <= 2*eps+2*cost/q+1.e-9
        for rho in (.001, .03, .4, 2., 12.):
            W = sum(face_max(m@((np.eye(3)-z)-rho*(np.eye(3)-b))@m)
                    for m, b, z in loc)
            assert cost <= 3*rho*vcost+6*W+2.e-9
            assert raw/q <= 2*eps+6*rho*eps/q+12*W/q+2.e-9
            live += int(W > 1.e-7)
            inequalities += 1
    assert different and nonsemigroup and 0 < live < inequalities
    return blocks, different, nonsemigroup, phases, inequalities, live


def cap_and_menu(rng):
    tests = 0
    # A finite wall with an independent continuous uniform tag.
    # Split each atom in the proportions of the capped random table.
    for n, k in product((2, 3, 5, 8), (1, 5, 11)):
        for _ in range(9):
            short = rng.dirichlet(np.ones(n))
            long = rng.dirichlet(np.ones(n)*2)
            ratios = long/short
            second = np.sum(short*ratios**2)
            A = rng.uniform(size=(n, 6))
            law = rng.dirichlet(np.ones(6), n)
            a = .97*np.sum(long[:, None]*law*A)
            R = 4*second/a
            hs = .002**np.arange(1, k+1)
            vs = hs*rng.random((n, 6, k))
            budget = np.max((long[:, None, None]*law[:, :, None]*vs/hs).sum((0, 1)))
            choice = np.minimum(ratios/R, 1.)[:, None]*law
            assert (short[:, None]*choice*A).sum() >= 3*a/(4*R)-1.e-12
            assert np.all((short[:, None, None]*choice[:, :, None]*vs/hs).sum((0, 1))
                          <= budget/R+1.e-10)
            weights = rng.dirichlet(np.ones(k))*.5
            weights[0] += .5
            ok = (A>a/2)&((weights*vs/hs).sum(2)<4*budget/a)
            assert (long[:, None]*law*ok).sum() >= a/4
            assert short[ok.any(1)].sum() >= a*a/(16*second)
            tests += 1
    return tests


def rational_masks():
    # Exact mixture over several joint spectra rather than a product of marginals.
    total = signed = powers = mixed = 0
    one = Fr(1)
    for q in (1, 2, 3, 4):
        states = list(product((0, 1), repeat=q))
        rate = [Fr(j+1, j+3) for j in range(q)]
        wt = [Fr(1+i, len(states)*(len(states)+1)//2) for i in range(len(states))]
        assert sum(wt) == 1
        # An independent two-state refresh semigroup has characters as eigenvectors.
        # The tensor weights below are the squared Fourier coefficients of a word.
        def moment(js):
            return sum(w*math.prod((rate[i]**(b*js[i])) for i, b in enumerate(st))
                       for w, st in zip(wt, states))
        xx = [[1-rate[i]**b for i, b in enumerate(st)] for st in states]
        for n in (1, 2, 4):
            # Coefficients in y=e^-s*lambda of (y + z(1-y)) (1-(1-y)^n).
            t = [Fr(0)]+[Fr((-1)**(j+1)*math.comb(n, j)) for j in range(1, n+1)]
            a0 = [Fr(0)]+t
            a1 = [x-y for x, y in zip(t+[0], a0)]
            assert sum(a0) == 1 and sum(a1) == 0
            terms = [Fr(0)]*(q+1)
            for js in product(range(n+2), repeat=q):
                coef = [one]
                for i in js:
                    coef = np.convolve(coef, [a0[i], a1[i]]).tolist()
                if any(coef):
                    pair = moment(js)
                    terms = [u+v*pair for u, v in zip(terms, coef)]
                    signed += 1
            laws = []
            for x in xx:
                law = [one]
                for xi in x:
                    law = np.convolve(law, [1-xi, xi]).tolist()
                    powers += int(n>1 and xi**n != 1-(1-xi)**n)
                assert sum(law) == 1
                for k in range(1, q+2):
                    b = sum(law[:k])
                    m = sum(x)
                    assert b*(2+m) <= 2**k
                    assert b*(1-math.prod(1-z**n for z in x)) <= 2**k*max(x)**(n-1)
                    total += 1
                laws.append(law)
            for k in range(q+1):
                expected = sum(w*law[k]*math.prod(1-z**n for z in x)
                               for w, x, law in zip(wt, xx, laws))
                assert terms[k] == expected
                moment_k = sum(w*sum(c*math.comb(j,k) for j,c in enumerate(law) if j>=k)
                               for w, law in zip(wt, laws))
                alternating = Fr(0)
                for indices in combinations(range(q), k):
                    for bits in product((0,1), repeat=k):
                        v = dict(zip(indices, bits))
                        alternating += (-1)**sum(bits)*moment([v.get(j, 0) for j in range(q)])
                assert moment_k == alternating
                mixed += 1
            for theta in (Fr(1, 7), Fr(2, 3), one):
                p = sum(w*sum(c*(1-theta)**k for k,c in enumerate(law))
                        for w,law in zip(wt,laws))
                assert p == sum(moment(mask)*theta**sum(mask)*(1-theta)**(q-sum(mask))
                                for mask in states)
    assert powers > 0
    return total, signed, mixed, powers


def extensive(rng):
    checks = 0
    for q, s in product((2, 11, 45, 101), (.11, .33, 2.)):
        for _ in range(30):
            rates = rng.lognormal(.15, 2., size=(43,q))
            weight = rng.dirichlet(np.ones(43))
            x = -np.expm1(-s*rates)
            m = x.sum(1)
            delta = m@weight/q
            cap = 16*weight@rates.sum(1)/delta
            assert weight@(1-np.exp(-rates.sum(1)/cap)) <= delta/16+1.e-10
            many = (rates>=delta/(8*s))&(rates<=8*cap/(delta*q))
            assert weight[many.sum(1)>=delta*q/4].sum() >= 3*delta/8
            L = float(np.quantile(rates, .75))
            for k in (1, 2, 6):
                b = np.zeros((len(rates), k))
                b[:, 0] = 1.
                for c in x.T:
                    b = b*(1-c[:, None])+np.pad(b[:, :-1]*c[:, None], ((0,0),(1,0)))
                bk = b.sum(1)
                for n in (1, 3, 9):
                    R = weight@(bk*(1-np.prod(1-x**n, axis=1)))
                    bound = np.sum(weight[np.max(rates, axis=1)>L])+2**k*(-np.expm1(-s*L))**(n-1)
                    assert R <= bound+1.e-10
                    checks += 1
    return checks


def pin_test():
    cases = var_checks = clocks = 0
    min_gap = float("inf")
    max_slope = 0.
    for T, m in ((2,2), (4,2), (4,4), (6,3), (8,2), (8,8), (12,3), (27,3)):
        for r in (1, 2):
            N = 4*T*r
            dx = 4/N
            center = N//2
            j = center-1
            M = np.where(abs(np.arange(N+1)-center)<=r, float(m), 1.)
            rate = np.minimum(M[1:], M[:-1])
            A = np.diff(np.eye(N+1), axis=0)[:, 1:-1]
            P = A.T@(rate[:, None]*A)/np.sqrt(M[1:-1, None]*M[None, 1:-1])
            assert np.max(abs(P.diagonal(1))) <= 1.+1.e-10
            assert np.max(P.diagonal()) <= 2.+1.e-10
            val, vec = np.linalg.eigh(P*N**2)
            assert val.min() >= .5-1.e-10
            min_gap = min(min_gap, val.min())
            # Exact precision inverse in x coordinates and independent bridge formula.
            C = dx*np.linalg.inv(P)/np.sqrt(M[1:-1, None]*M[None, 1:-1])
            t = np.r_[0., np.cumsum(dx/rate)]
            tb = t[1:-1]
            close(C, np.minimum(tb[:, None], tb[None, :])-np.outer(tb,tb)/t[-1])
            a = C[j,j]
            assert a >= .5-1.e-10
            for step in range(1,N//4+1):
                obs = [j-step,j+step]
                b = C[j,obs]
                v = a-b@np.linalg.solve(C[np.ix_(obs, obs)], b)
                close(v, (t[center+step]-t[center])/2)
                h = step*dx
                if step<=r:
                    close(m*v/h, .5)
                    diff = a+C[j+step,j+step]-2*C[j+step,j]
                    assert T*m*diff <= T*h+1.e-10
                    max_slope = max(max_slope, m*v/h)
                if step==N//4:
                    assert v >= (1-1/T)/2-1.e-10
                var_checks += 1
            # A common uniform clock ensures time-translation invariance.
            phase = np.arange(N)
            for lag in range(r+1):
                other = (phase+lag) % N
                assert int(np.sum(phase//r != other//r)) == lag*4*T
                clocks += 1
            for off in range(r):
                assert C[j+off,j+off] >= (2-1/T)/2-1.e-10
            for s in (.02, .5, 2.):
                # For each group the static sine argument has variance m*a.
                # An updated group replaces only one of its m independent chains.
                corr = (N**2*dx/m)*np.sum(vec[j]**2*np.exp(-s*val)/val)
                static = m*a
                cross = (m-1)*a+corr
                sin_var = -np.expm1(-2*static)/2
                sin_pair = (math.exp(-(static-cross))-math.exp(-(static+cross)))/2
                # DA35 gives d >= (sin_var - sin_pair)/8.
                floor = -np.expm1(-s/2)*(-np.expm1(-.5))**2/16
                assert (sin_var-sin_pair)/8 >= floor-1.e-10
                cases += 1
    return var_checks, cases, clocks, round(min_gap, 6), round(max_slope, 8)


def jm_chains(rng):
    checks = 0
    for dim,length in product((3,5,7),(1,3,9,21)):
        for _ in range(20):
            f = rng.normal(size=(dim,6))
            u = f.copy()
            paid = 0.
            for __ in range(length):
                U = np.linalg.qr(rng.normal(size=(dim,dim)))[0]
                lamb = rng.uniform(0., 3., size=dim)**2
                P = (U*np.exp(-lamb))@U.T
                paid += norm(f)-quad(f,P)
                u = P@u
            assert norm(f)-np.sum(f*u) <= 2*paid+2.e-9
            checks += 1
    return checks


def jm_rebuild(rng):
    # E is a binary exterior. Given E, all bits are independent.
    # D_i is a true difference from the mean on the i-th fibre.
    # C=E[D|U]-D retains exactly the latent-variable component.
    sample = filters = precision = common = 0
    gh, weights = np.polynomial.hermite.hermgauss(64)
    gh *= np.sqrt(2)
    weights /= math.sqrt(math.pi)
    signal = np.array([-1.,1.])
    for q in (2,3,4):
        x = np.array(list(product((0,1), repeat=q)))
        d = len(x)
        k = x.sum(1)
        for _ in range(9):
            T = 1.7
            p = rng.uniform(.08,.92, size=(2,q))
            ext = rng.dirichlet([2., 2.])
            mu = np.prod(np.where(x[None,:,:], p[:,None,:], 1-p[:,None,:]), axis=2)
            law = ext[:,None]*mu
            pi = law.sum(0)
            Y = signal[:,None]
            B = np.sum(law*Y,0)/pi
            Z = np.tanh(B+.1*rng.normal(size=d))
            diff = Z-Y
            def ip(u,v):
                return float(np.sum(law*u*v))
            e = ip(diff,diff)
            def mats(h):
                return np.array([tensor([(1-h)*np.eye(2)+h*np.array([[1-a,a]]*2)
                                        for a in row]) for row in p])
            D = []
            for i in range(q):
                swapped = np.arange(d) ^ (1<<(q-1-i))
                f = mu[:, swapped]/(mu+mu[:, swapped])*(B-B[swapped])
                close(mu*f+(mu*f)[:,swapped], 0.)
                D.append(f)
            D = np.array(D)
            raw = D.mean(0)
            coef = (raw[0]-raw[1])/2
            scale = min(1., .5/np.sqrt(q*np.sum(pi*coef**2)))
            coef *= scale
            D *= scale
            mean = D.mean(0)
            cond = np.sum(law*mean,0)/pi
            C = cond-mean
            close(C, coef*(Y-B))
            close((law*C).sum(0), 0.)
            eta = ip(B-Y,mean)
            assert eta >= -1.e-10
            assert abs(ip(diff,mean)-eta) <= math.sqrt(e)+1.e-10
            M = sum(ip(a,a) for a in D)/q
            assert ip(C,C) <= ip(mean,mean)+1.e-10
            basis = np.array([tensor([np.array([[math.sqrt(1-a),math.sqrt(a)],
                                    [-math.sqrt(a),math.sqrt(1-a)]]) for a in row]) for row in p])
            def transform(v):
                return np.einsum('wij,wj->wi',basis,np.sqrt(law)*v)
            spec = transform(mean)
            ms = sum(transform(a)**2 for a in D)/q
            assert np.all(spec**2 <= ms*k/q+1.e-9)
            decay = []
            measures = []
            for h in (.003,.09,.56,1.):
                R = mats(h)
                def move(v):
                    return np.einsum('wij,wj->wi',R,v)
                res = (1-h)**k
                close(transform(move(mean)),spec*res)
                left = ip(diff,move(mean))
                assert left*left <= e*M/(2*q*h)+1.e-11
                decay.append(res)
                measures.append(left)
                pair = law[:,:,None]*R
                dz = Z[:,None]-Z[None,:]
                paired = np.sum(pair*dz*(C[:,:,None]-C[:,None,:]))
                close(paired, 2*ip(diff,C-move(C)))
                assert abs(eta+paired/2) <= 2*math.sqrt(e)+math.sqrt(e*M/(2*q*h))+1.e-11
                assert np.sum(pair*dz**2) <= 2*e+1.e-10
                sample += 1
                for v in (.002,.05,.35):
                    # Common Gaussian and latent X on both sides of each refresh.
                    # E[X | U, R_v] via the exact two-state likelihood ratio.
                    obs = v*Y+np.sqrt(v)*gh
                    base = .5*np.log(law[1]/law[0])
                    post = np.tanh(base[None,:,None]+obs[:,None,:])
                    chat = coef[None,:,None]*(post-B[None,:,None])
                    risk = np.sum(law[:,:,None]*(C[:,:,None]-chat)**2*weights)
                    assert risk <= 1/(4*q*v)+1.e-10
                    gpair = np.sum(pair*dz*np.sum((chat[:,:,None,:]-chat[:,None,:,:])*weights,-1))
                    assert abs(gpair-paired)/2 <= math.sqrt(e/(4*q*v))+1.e-10
                    observed = -gpair/2
                    floor = max(abs(eta-observed)-2*math.sqrt(e)-math.sqrt(e/(4*q*v)),0.)**2
                    assert 2*q*h*floor/e <= M+1.e-10
                    common += int(np.linalg.norm(post[:,0]-post[:,1]) > 1.e-8)
                    precision += 1
            for __ in range(12):
                a = rng.normal(size=len(measures))
                assert (a@measures)**2 <= e*M/q*np.max(k*(a@decay)**2)+1.e-10
                filters += 1
    assert common == precision
    return sample, filters, precision


def red_team():
    wind = modes = 0
    grid = np.arange(-60,61)
    for t, u in product((.06,.3,1.,3.), (0.,.1,.33,.49)):
        periodic = np.exp(-(u+grid)**2/(4*t)).sum()/math.sqrt(4*math.pi*t)
        fourier = np.sum(np.cos(2*math.pi*grid*u)*np.exp(-4*math.pi**2*t*grid**2))
        close(periodic, fourier, 1.e-12)
        wind += 1
    for n,beta,colors,ratio in product((12,24,48),(1.,4.),(1,3),(1,5,16)):
        omega = 2*math.sin(math.pi/(ratio*n))
        gap = 2*math.asinh(omega/2)
        A = np.eye(n)*(2+omega**2)
        A -= np.roll(np.eye(n), 1, 1)+np.roll(np.eye(n), -1, 1)
        C = np.linalg.inv(beta*A)
        close(C[0,0], 1/(2*beta*math.sinh(gap)*math.tanh(n*gap/2)))
        close(np.trace(np.kron(np.eye(colors),C)), colors*n*C[0,0])
        modes += 1
    for ratio in (1., 8., 128.):
        n = 1_000_000
        close(2*n*math.asinh(math.sin(math.pi/(ratio*n))),2*math.pi/ratio)
    k = math.pi/2
    close(np.cos(k*grid)**2+np.sin(k*grid)**2,1.)
    close(8*math.sin(k/2)**2,4.)
    assert 4*math.sin(math.pi/10000)**2 < 1/10000
    return wind, modes


def main():
    assert sys.flags.optimize == 0
    assert sys.argv[1:] in ([], ['--lean'])
    if '--lean' in sys.argv:
        lean()
    rng = np.random.default_rng(20261226205)
    print("DA2-15 blocks, noncommuting, nonsemigroup, phases, bounds, active", block_checks(rng))
    print("DA7-9 cap and simultaneous menus", cap_and_menu(rng))
    print("DA20-27 exact masks, signed terms, mixed moments, distinct powers", rational_masks())
    print("DA26-30 gates and joint counts", extensive(rng))
    print("DA31-37 variance, OU, phase, lowest gap, max short ratio m*V/h", pin_test())
    print("JM4 ordered contractions", jm_chains(rng))
    print("JM17-26 paired, signed, common precision", jm_rebuild(rng))
    print("Compact winding and free transverse modes", red_team())
    print("Equation tags and distinct links", structure())


if __name__ == "__main__":
    main()
