"""Offline checks of the CLR finite estimates. No production sampling."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Column241\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Column241\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 42
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def exact_words():
    """All short words, plus exact rational laws on long cyclic words."""
    from collections import Counter
    import random
    rng = random.Random(341241)
    tests = laws = rare = 0
    for M in [2, 3]:
        N = math.factorial(M)
        for w in product(range(2), repeat=N+M):
            for d in range(1, M):
                assert w[0] == w[N] or w[:N+1] != w[d:d+N+1]
                tests += 1
    for M in [2, 3, 4, 5, 6]:
        N = math.factorial(M)
        for j in [2*N, 2*N+5]:
            # The word law below comes from a random origin on a finite circle.
            a = [rng.randrange(2) for _ in range(j)]
            w = bytes(a+a+a)
            count = Counter(w[i:i+N+1] for i in range(j))
            alpha = F(sum(x for b, x in count.items() if b[0] != b[-1]), j)
            for b, x in count.items():
                if b[0] != b[-1]:
                    assert x*M <= j
                    tests += 1
            for q, L in product([2, 3, 4], [1, 2, 4, 16, 64]):
                n = (N+q)//q
                sub = Counter(w[i:i+n] for i in range(j))
                eps = F(sum(x for x in sub.values() if L*x <= j), j)
                bad = sum(w[i] != w[i+N] and all(
                    L*sub[w[i+l*n:i+(l+1)*n]] > j for l in range(q))
                          for i in range(j))
                assert F(bad, j) <= F(L**q, M)
                assert alpha <= F(bad, j)+q*eps
                assert len(sub) >= L*eps
                laws += 1
                rare += int(eps > 0 and F(L**q, M) < alpha)
    assert rare > 0
    return tests, laws, rare


def exact_cylinder():
    """One row held fixed on a binary nearest-neighbour circle, exact fractions."""
    # N tangential spins and one unknown normal edge y7. The weight contains
    # independent errors in the constraints y_i=s_i+s_{i+1}+[i=3]s_i (mod 2).
    from collections import defaultdict
    N = 8
    states = list(product(range(2), repeat=N+1))
    tests = 0
    for row, noise in product([0, 3, 41, 85, 99, 127], [1, 3, 15, 31]):
        fixed = tuple((row >> i) & 1 for i in range(N-1))
        def wt(s):
            return noise ** sum((s[i] ^ s[(i+1) % N] ^
                (s[3] if i == 3 else 0)) == v
                for i, v in enumerate(fixed+(s[-1],)))
        weights = [wt(s) for s in states]
        norm = sum(weights)
        def cond(f, key):
            top, bot = defaultdict(int), defaultdict(int)
            for s, w, x in zip(states, weights, f):
                top[key(s)] += w*x
                bot[key(s)] += w
            return [F(top[key(s)], bot[key(s)]) for s in states]
        def sq(f, g):
            return sum(F(w, norm)*(x-y)**2 for w, x, y in zip(weights, f, g))
        local = [s[3] for s in states]
        full = [(sum(fixed)+s[8]) % 2 for s in states]
        cost = sq(local, full)
        assert cost == (1-F(noise-1, noise+1)**N)/2
        f = []
        for j in [1, 2, 3]:
            left, right = 3-j, 3+j
            bywall = cond(local, lambda s: (s[left], s[right]))
            byout = cond(local, lambda s: s[:left+1]+s[right:])
            assert bywall == byout
            assert sq(bywall, full)+sq(bywall, local) == cost
            f.append(bywall)
        loss = sum(sq(a,b) for a,b in zip(f, f[1:]))
        assert loss == sq(f[2], local)-sq(f[0], local)
        assert loss <= cost
        g = [(x+y)/2 for x,y in zip(f[0], f[1])]
        groups = [tuple(range(c, N, 2)) for c in range(2)]+[(N,)]
        ds = [sq(g,cond(g,lambda s:tuple(s[k] for k in range(N+1) if k not in block)))
              for block in groups]
        assert ds[2] == 0 and 4*sum(ds) <= 2*loss
        assert sq(g,full) <= cost
        tests += 1
    return tests


def conditional_spectra():
    """Construct the conditional three-block heat bath and the two-wall channel."""
    N = 8
    # y7 and an additional link z1 are free even after conditioning on the row.
    S = np.array(list(product(range(2), repeat=N+2)), dtype=int)
    s, y7, z1 = S[:, :N], S[:, N], S[:, N+1]
    truth = s ^ np.roll(s, -1, axis=1)
    truth[:, 3] ^= s[:, 3]
    count = 0
    error = 0.
    top = []
    for row, e in product([0, 37, 118], [.25, .0625, .015625, .00390625, .0005]):
        y = np.tile(np.array([(row >> i) & 1 for i in range(N)]), (len(S), 1))
        y[:, -1] = y7
        # Conditional z1 is a strictly positive local function of its two endpoints.
        p = np.where(truth==y, 1-e, e).prod(axis=1)*np.where((s[:,1]^s[:,2])==z1,.7,.3)
        p /= p.sum()
        labels = y.sum(axis=1) % 2
        X = np.eye(2)[labels]
        root = np.sqrt(p)
        def code(ids):
            return S[:, ids] @ (2**np.arange(len(ids)))
        def proj(ids):
            c = code(ids)
            mass = np.bincount(c, weights=p)
            B = np.zeros((len(S), len(mass)))
            B[np.arange(len(S)), c] = root/np.sqrt(mass[c])
            return B
        def conditional(v, ids):
            B = proj(ids)
            return B @ (B.T @ (root*v))/root
        local = s[:,3].astype(float)
        fs, ws = [], []
        for j in range(1,4):
            ij = [3-j,3+j]
            f = conditional(local, ij)
            ids = [i for i in range(N) if i<=ij[0] or i>=ij[1]]+[N]
            if not (ij[0] <= 1 < ij[1]):
                ids.append(N+1)
            err = abs(f-conditional(local,ids)).max()
            error = max(error,err)
            assert err < 3e-13
            fs.append(f)
            ws.append(proj(ij))
        avg = (fs[0]+fs[1])/2
        g = np.stack([1-avg,avg],axis=1)*root[:,None]
        target = X*root[:,None]
        assert abs(target.T@target-.5*np.eye(2)).max() < 3e-13
        blocks = [list(range(N)), list(range(0,N,2))+[N,N+1],
                  list(range(1,N,2))+[N,N+1]]
        B = np.concatenate([proj(ids) for ids in blocks],axis=1)/math.sqrt(3)
        d = g.T @ g - (B.T@g).T@(B.T@g)
        loss = sum(p@((fs[i]-fs[i+1])**2) for i in range(2))
        assert d[0,0] <= loss/6+1.e-13
        assert np.linalg.eigvalsh(d)[0] >= -3e-13
        z = np.linalg.eigvalsh(B.T@B)
        assert abs(z[-1]-1) < 2.e-13 and z[-2]<1-1.e-9
        gram = np.linalg.eigvalsh(g.T@g)[0]
        if gram>0:
            assert (1-z[-2])*gram <= np.trace(d)+3.e-13
        pair = np.linalg.svd(ws[0].T@ws[-1],compute_uv=False)
        assert abs(pair[0]-1)<2.e-13
        assert pair[1] < 1-1.e-9
        u = root[:,None]*np.stack([1-fs[0],fs[0]],axis=1)
        v = root[:,None]*np.stack([1-fs[2],fs[2]],axis=1)
        assert (1-pair[1]**2)*np.linalg.eigvalsh(u.T@u)[0] <= (
            ((u-v)**2).sum()+1.e-12)
        if e == .0005:
            top.append((z[-2], pair[1]))
        count += 1
    assert np.min(top)>0.97
    return count, error, np.min(top,axis=0)


def posterior_tests():
    """An unseen component need not be independent of either observation."""
    rng = np.random.default_rng(11241)
    trials = 0
    for m in [2, 5, 11, 29]:
        for _ in range(10):
            b = rng.random(7)
            b /= b.sum()
            post = rng.random(7)
            p = rng.random(m)
            p /= p.sum()
            q = rng.random((7,m))
            q /= q.sum(axis=1)[:,None]
            t = post[:,None]*p[None,:]+(1-post[:,None])*q
            for delta in [.01,.1,.4]:
                assert b[(t.min(axis=1)>=delta*p.min())].sum() >= b@post-delta-1e-14
            # Real joint given the common row, and its conditionally independent law.
            s = .02
            C = (1-s)*np.eye(m)+s/m
            joint = np.einsum('yi,ia,ib->yab',t,C,C)
            r = joint.sum(axis=2)
            prod0 = r[:,:,None]*joint.sum(axis=1)[:,None,:]
            for theta in [.01,.05,.25]:
                match = (r[:,:,None]<=theta)&(np.eye(m,dtype=bool)[None,:,:])
                assert np.max((prod0*match).sum(axis=(1,2))) <= theta+1e-14
                for L in [2, 5, 20, 100]:
                    tail = p[p<=1/L].sum()
                    failure = ((r>theta)&(p[None,:]<=1/L))*p
                    assert failure.sum(axis=1).max() <= 1/(theta*L)+1e-14
                    for v in [.2,1,3]:
                        true = b @ np.sum(joint*(joint>math.exp(v)*prod0),axis=(1,2))
                        estimate = b@post*(tail-1/(theta*L))-2*s-math.exp(v)*theta
                        assert true >= estimate-2e-14
                        trials += 1
    return trials


def kernel_checks():
    """Finite positive kernels, two sectors and an invisible block."""
    rng = np.random.default_rng(2241)
    tests = 0
    for d in [2,3,6,9]:
        n = 2*d+1
        H = np.zeros((n,n))
        H[-1,-1] = .5
        for i in [0,d]:
            D = rng.random((d,d))
            D = (D+D.T)/(2*d)
            H[i:i+d,i:i+d] = np.diag(D.sum(axis=1))-D
        E,U = np.linalg.eigh(H)
        def heat(t):
            return (U*np.exp(-t*E))@U.T
        for b in [.1,.3,1.2]:
            g = 2-b
            h = heat(g)
            for _ in range(12):
                A = heat(b)*rng.integers(0,2,(n,n))
                B = heat(b)-A
                for i in [0,d]:
                    I = np.arange(i,i+d)
                    ac, bc, hc = [a[np.ix_(I,I)] for a in [A,B,h]]
                    if ac.max()<1.e-9 or bc.max()<1.e-9:
                        continue
                    score = np.trace(ac@hc@bc@hc)
                    assert score > 0 and np.all(hc>0)
                    tag = np.diag(np.isin(np.arange(n),I).astype(float))
                    roll = np.trace(A@heat(g/2)@tag@heat(g/2)@B@h)
                    assert abs(score-roll)<3.e-13
                    w = heat(4-b)[np.ix_(I,I)].T
                    cut = heat(b)[np.ix_(I,I)]
                    open_prob = ac.sum()/d
                    closed_mass = np.sum(w*ac)
                    low, high = np.quantile(d*w,[.25,.75])
                    assert open_prob <= closed_mass/low+cut[d*w<low].sum()/d+1e-13
                    assert closed_mass <= high*open_prob+(w*cut)[d*w>high].sum()+1e-13
                    tests += 1
    return tests


def diagonal_checks():
    """Physical compression, marked variance, repeat noise and short time gaps."""
    rng = np.random.default_rng(241)
    tests = 0
    for d in [2,4,8]:
        B = rng.random((d,d))
        B = (B+B.T)/(2*d)
        E,U = np.linalg.eigh(np.diag(B.sum(axis=1))-B)
        def heat(t):
            return (U*np.exp(-t*E))@U.T
        K = np.trace(heat(4))
        pi = np.diag(heat(4))/K
        rho = np.sqrt(pi)
        # Two auxiliary values have the same conditional weight given the state.
        J = np.kron(np.eye(d), np.ones((2,1))/math.sqrt(2))
        for _ in range(10):
            f = rng.uniform(-.6,.6,d)
            a = np.repeat(f,2)+np.tile([.4,-.4],d)
            M = J.T@np.diag(a)@J
            assert np.max(abs((M@rho)/rho-f)) < 1e-14
            r = rng.random(d)
            p = pi@r
            q = pi*r/p
            c = q@f
            assert abs(np.sum(r*((M-c*np.eye(d))@rho)**2)-p*q@((f-c)**2))<1e-14
            def corr(t):
                return np.trace(M@heat(t)@M@heat(4-t))/K
            second = np.repeat(pi/2,2)@(a*a)
            assert abs(second-corr(0)-.16) < 1e-14
            for n in [1,3,8]:
                for eps in [1.e-2,1.e-5,1.e-8]:
                    C = np.array([corr(eps*i/n) for i in range(n+1)])
                    variance = (n*second+2*np.arange(n-1,0,-1)@C[1:n])/n**2
                    error = variance-2*C[1:].mean()+C[0]
                    assert abs(error-.16/n) < 4*eps
                    assert error <= (1-C[0])/n+4*eps
                    tests += 1
    return tests


def document_checks():
    here = Path(__file__).resolve().parent
    text = (here/'README.md').read_text()
    tags = re.findall(r'\\tag\{(CLR\w+)\}',text)
    assert len(tags)==len(set(tags))==42
    assert set(tags)=={f'CLR{i}' for i in range(1,35)}|{f'CLR24{i}' for i in 'abcdefgh'}
    links = re.findall(r'\]\(([^)]+)\)',text)
    assert links and all((here/link).is_file() for link in links)
    return len(tags),len(links)


# Each coefficient of a formal series is a vector of bits. Multiplication
# below is the scalar action of F2[[z]] on a finite list of such coefficients.
def mul(a,b,n):
    out = 0
    while a:
        if a & 1:
            out ^= b
        a >>= 1
        b <<= 1
    return out&((1<<n)-1)


def inverse(u,n):
    assert u&1
    v = 1
    for i in range(1,n):
        if mul(u,v,i+1)>>i:
            v |= 1<<i
    assert mul(u,v,n)==1
    return v


def finite_series():
    """Every open subarc is uniform, orientation reversal and exact low coefficients."""
    from collections import Counter
    import random
    rng = random.Random(1241)
    examples = steps = maximum = 0
    for m in [2,3,4]:
        for u in product([1,3], repeat=m):
            for i in range(m):
                count = Counter()
                for h in product(range(4),repeat=m):
                    t = tuple(h[(j+1)%m]^mul(u[j],h[j],2)^(j&1) for j in range(m))
                    count[t[:i]+t[i+1:]] += 1
                assert set(count.values())=={4} and len(count)==4**(m-1)
                examples += 1
    n = 32
    for m in [3,5,9,15]:
        for _ in range(25):
            U = [1+2*rng.randrange(1<<(n-1)) for _ in range(m)]
            h = [rng.randrange(1<<n) for _ in range(m)]
            p = 1
            b = 0
            for i,u in enumerate(U):
                l, r = rng.randrange(2), rng.randrange(2)
                t = (h[(i+1)%m]^r)^mul(u,h[i]^l,n)
                v = inverse(u,n)
                tr = mul(v,t,n)
                assert tr == (h[i]^l)^mul(v,h[(i+1)%m]^r,n)
                assert mul(u,tr,n)==t
                e = t^r^mul(u,l,n)
                b = e^mul(u,b,n)
                p = mul(u,p,n)
                steps += 1
            assert p!=1
            lead = (p^1)&-(p^1)
            shift = lead.bit_length()-1
            maximum = max(shift,maximum)
            x = mul(inverse((p^1)>>shift,n-shift),b>>shift,n-shift)
            assert x == h[0] % (1<<(n-shift))
            # Give both endpoints distinct continuous addresses on this finite grid.
            # Every value is an 8-bit prefix of an encoded real number.
            a = rng.sample(range(65536),2*m)
            s = [rng.randrange(256) for i in range(m)]
            keys = [(a[2*i],s[i]) for i in range(m)]
            keys += [(a[2*i+1],s[(i+1)%m]) for i in range(m)]
            mixed = {}
            for u,bits in keys:
                for d in range(1,17):
                    c = (d,u>>(16-d))
                    mixed[c] = mixed.get(c,0)^bits
            for u,bits in keys:
                assert mixed[16,u] == bits
    return examples,steps,maximum


def thermal_checks():
    trials = 0
    worst = 0.
    for k in [1,2,3]:
        for T in [4,6,8]:
            for mass in [.3,1.,3.]:
                shape = (4*k,T*k,8*k,32*k)
                def normal_spectrum(axis):
                    d = [n for j,n in enumerate(shape) if j!=axis]
                    q = np.ogrid[tuple(slice(0,n) for n in d)]
                    omega2 = mass**2+sum(4*k*k*np.sin(np.pi*i/n)**2 for i,n in zip(q,d))
                    e = 2*k*np.arcsinh(np.sqrt(omega2)/(2*k))
                    b = shape[axis]/k
                    # This equals half the log determinant after removing the same
                    # power of k per four-dimensional site for every axis.
                    ld = (.5*b*e+np.log1p(-np.exp(-b*e))).sum()
                    return q,e,ld
                q,E,logdet = normal_spectrum(0)
                other = normal_spectrum(1)[2]
                rel = abs(logdet-other)/logdet
                worst = max(worst,rel)
                assert rel < 2.e-13
                p = np.exp(-4*E)
                logK = -np.log1p(-p).sum()
                logX = 2*logK+np.log1p(-p*p).sum()
                assert logX>logK>0
                assert abs(logX-logK-np.log1p(p).sum())<2e-11
                for x,z in [(1,0),(0,1),(1,1)]:
                    odd = np.broadcast_to((x*q[0]+z*q[2])%2==1,p.shape)
                    assert np.log((1-p[odd])/(1+p[odd])).sum()<0
                for h in [.001,.125,.5,1.,2.]:
                    ratio = np.cosh((2-h)*E)/np.cosh(2*E)
                    c = (1-ratio)/(4*np.sinh(2*E)**2)
                    assert c.min()>=0 and np.all(c <= h*E/(4*np.sinh(2*E)**2)+1e-14)
                    assert c.sum()**2+2*(c*c).sum() <= 3*c.sum()**2+1e-13
                    trials += 1
    return trials,worst


if __name__ == '__main__':
    if sys.argv[1:] not in ([], ['--lean']):
        raise SystemExit('usage: python3 -IB check.py [--lean]')
    for fn in [exact_words, exact_cylinder, conditional_spectra, posterior_tests,
               kernel_checks, diagonal_checks, finite_series, thermal_checks, document_checks]:
        print('CLR241',fn.__name__,fn())
    if '--lean' in sys.argv:
        lean()
