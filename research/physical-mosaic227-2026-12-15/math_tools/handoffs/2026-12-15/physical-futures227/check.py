"""Offline EXF checks. No Wilson samples, downloads or output files."""
from pathlib import Path
from fractions import Fraction as F
import math
import os
import re
import subprocess
import sys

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
    if proc.returncode:
        print(proc.stdout)
        proc.check_returncode()
    results = re.findall(r"'Futures227\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Futures227\.(\w+)' does not depend on any axioms", proc.stdout))
    expected = sorted(re.findall(r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert len(expected) == 50
    assert sorted(name for name, _ in results) == expected
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)
    print('Lean 4.32.0',len(results),'standard axiom checks')


def close(a, b, tol=2e-10):
    assert np.allclose(a, b, atol=tol, rtol=tol), (a, b)


def rational():
    cases = 0
    for i in range(1,35):
        for j in range(1,43):
            s = F(i, 41)
            h = [F(j,101), F(16, 3+j), F(3*i+12*j, 45)]
            w = [F(j, 103), F(i, 79), F(1, 15)]
            a, b, d = [sum(p*x/(x+t) for p,x in zip(w,h)) for t in (0,s,2*s)]
            v = sum(p*(s/(x+s))**2 for p,x in zip(w,h))
            assert v <= a-2*b+d <= 2*v
            assert d*(a-2*b+d)/2 <= a*d-b*b <= d*(a-2*b+d)
            for x in h:
                assert x/(x+s)-x/(x+2*s) == x/(x+2*s)*(s/(x+s))
                assert x/(x+2*s)*(s/(x+s))**2 <= s**2/((x+s)*(x+2*s))
            cases += 1
    print('EXF rational spectral triples', cases)


def omega(n):
    return 4*np.sin(np.pi*np.arange(n)/n)**2


def line(nx, nt, m, bond=False, strip=None):
    a = m+omega(nx)
    if strip is None:
        div = a[:,None]+omega(nt)[None,:]
        v = np.divide(1., div, out=np.zeros_like(div), where=div>0).mean(axis=1)
    else:
        g = 2*np.arcsinh(np.sqrt(a)/2)
        v = np.divide(np.tanh(strip*g), 2*np.sinh(g),
                      out=np.full_like(g,strip/2.), where=g>0)
    if bond:
        v *= a
    return v


def innovation(v, indices, pin=False):
    vals = np.fft.ifft(v).real
    K = vals[(np.subtract.outer(indices,indices))%len(v)]
    if pin:
        # Differences relative to one known wall remove the harmonic zero.
        K = K[1:,1:]-K[:1,1:]-K[1:,:1]+K[0,0]
    L = np.linalg.cholesky(K)
    return L[-1,-1]**2


def wall_modes(nx, nt, left, right, end, q, t):
    # Coordinates indexed by right endpoint on each x-edge.
    A = list(range(-left,0))+list(range(right,end+1))+[0]
    E = list(range(-left+1,0))+list(range(right+1,end+1))+[0]
    m = q+t
    d = innovation(line(nx,nt,m),A,pin=(m==0))
    if not q:
        return np.array([d,d])
    b = innovation(line(nx,nt,m,bond=True),E)
    return np.array([d, m/(t/d+q/b)])


def covariance(K, free, idx, mass):
    K = K[np.ix_(free,free)]
    if mass:
        col = np.eye(len(free))[:,free.index(idx)]
        return np.linalg.solve(K+mass*np.eye(len(free)),col)[free.index(idx)]
    return np.linalg.pinv(K,hermitian=True)[free.index(idx),free.index(idx)]


def two_dimensional():
    cases = 0
    for n in (8,10,12):
        I = np.eye(n*n)
        D = np.roll(np.eye(n),1,axis=1)-np.eye(n)
        x, t = np.kron(D,np.eye(n)), np.kron(np.eye(n),D)
        for left, right, end in ((2,2,3),(2,1,3),(3,2,4)):
            A = [j%n*n for j in list(range(-left,0))+list(range(right,end+1))]
            E = [j%n*n for j in list(range(-left,0))+list(range(right,end))]
            free = [j for j in range(n*n) if j not in A]
            cols = free+[j+n*n for j in range(2*n*n) if j not in E]
            for q in (0., 0.017, 1., 7.3):
                Z = 0*I
                R = np.block([[x,-math.sqrt(q)*I,Z],[t,Z,-math.sqrt(q)*I],[Z,-t,x]])
                K = R.T@R
                L = x.T@x+t.T@t+q*I
                for mass in (0.,.00013,.15,1.):
                    c = wall_modes(n,n,left,right,end,q,mass)
                    close(c[0], covariance(L,free,0,mass))
                    close(c[1], covariance(K,cols,0,mass))
                    cases += 1
                for r in (1,2,3):
                    cap = [i for i in free if min(i%n,n-i%n)<r]
                    result = innovation(line(n,n,q,strip=r),
                                        [a//n for a in A]+[0])
                    close(result,covariance(L,cap,0,0))
                if q:
                    # The last block fixes all x-edges at once. Zero-mass
                    # minimum energy and the regularized inverse are independent
                    # checks of the terminal gauge-extension comparison.
                    known = E+[j*n for j in range(right)]
                    fixed = free+[j+n*n for j in range(2*n*n) if j not in known]
                    for inds, length in ((cols,1),(fixed,right+1)):
                        spectrum = np.linalg.eigvalsh(K[np.ix_(inds,inds)])
                        assert np.min(spectrum[spectrum>1.e-8]) >= q/(27*length**2)-1.e-10
                    base = covariance(K,fixed,0,0.)
                    for mass in (1.e-5,.03,.11):
                        trial = covariance(K,fixed,0,mass)
                        assert -1.e-9 <= base-trial <= 27*mass*(1+right)**2/q
    print('EXF terminal frozen columns',cases*9//16,'gap checks',cases*3//8)
    print('EXF direct 2D Schur pairs', cases, 'Dirichlet strips', cases*3//4)


def roots(m):
    return (math.exp(-2*math.asinh(math.sqrt(m)/2)),
            math.exp(-2*math.asinh(math.sqrt(m+4)/2)))


def predictor(k,m,bond,dual):
    # Truncate an analytic factor using a C^2 cutoff, before sampling in x.
    n, h = 4*k, k
    def coeff(alpha,r):
        v = np.ones(h)
        v[1:] = np.cumprod(r*(np.arange(1,h)-1-alpha)/np.arange(1,h))
        return v
    a,b = roots(m)
    sign = -1 if dual else 1
    p = np.convolve(coeff((-.5 if bond else .5)*sign,a), coeff(.5*sign,b))[:h]
    z = np.clip(2*np.arange(h)/h-1,0.,1.)
    p *= 1-z**3*(10-15*z+6*z*z)
    out = np.zeros(n)
    out[:h] = p
    if dual:
        out = out[(-np.arange(n))%n]
    return np.fft.fft(out)


def symbols():
    count = 0
    errors = []
    drops = []
    for k in (8,16,32,64,128):
        n = 4*k
        D = list(range(-k-1,0))+list(range(k,2*k))+[0]
        E = list(range(-k,0))+list(range(k+1,2*k))+[0]
        for i,j in [(0,1),(0,2),(1,0),(2,0),(0,16),(3,9),(k,k)]:
            m = omega(8*k)[i]+omega(32*k)[j]
            for bond,A in [(False,D),(True,E)]:
                v = line(n,n,m,bond)
                rp,rq = roots(m)
                exact = math.sqrt(rq/rp if bond else rp*rq)
                p, q = [predictor(k,m,bond,dual) for dual in (False,True)]
                close(np.vdot(p,q)/n,1.)
                upper = (v*abs(p)**2).mean()
                lower = 1/(abs(q)**2/v).mean()
                actual = innovation(v,A)
                assert lower-1.e-11 <= actual <= upper+1.e-11
                errors.append(k*max(abs(upper-exact),abs(lower-exact)))
                if not bond and (i,j)==(2,0):
                    r = k//4
                    loss = actual - innovation(line(n,n,m,strip=r),A)
                    assert loss>0
                    drops.append(r*loss)
                count += 1
    print('EXF primal and dual factors',count, 'largest k-scaled error',
          round(max(errors),7), 'r-scaled losses', np.round(drops,7))


def cochain():
    # Small periodic four-dimensional incidence matrix, t last.
    shape = (8,2,2,4)
    vertices = list(np.ndindex(shape))
    edges = [(v,i) for v in vertices for i in range(4)]
    index = {e:i for i,e in enumerate(edges)}
    def shift(v,i):
        return tuple((x+(j==i))%shape[j] for j,x in enumerate(v))
    def col(v,i):
        z = [0,3,1,2][i]
        for j,x in enumerate(v):
            if x%2:
                z ^= (j^i)
        return z
    colors = np.array([col(*e) for e in edges])
    d = np.zeros((6*len(vertices),len(edges)))
    anchor = {}
    pos = 0
    for v in vertices:
        for i in range(4):
            for j in range(i+1,4):
                face = [(v,i),(shift(v,i),j),(shift(v,j),i),(v,j)]
                inds = [index[x] for x in face]
                d[pos,inds] = [1,1,-1,-1]
                assert len(set(colors[inds]))==4
                if v[0]==7 and v[3]==0 and i==0 and j in (1,2):
                    anchor[inds[1]] = pos
                pos += 1
    close(np.diag(d.T@d),6)
    used = set()
    for e,((x,y,z,t),i) in enumerate(edges):
        if t:
            continue
        if i in (1,2) and x in (6,7,2,3):
            used.add(e)
        if i==0 and x in (6,7,2):
            used.add(e)
    free = sorted(set(range(len(edges)))-used)
    return shape,d,colors,free,anchor


def ball_columns(d,e,r):
    A = {e}
    nbr = np.asarray(d!=0,int)
    for _ in range(r):
        rows = np.any(nbr[:,list(A)],axis=1)
        A.update(np.flatnonzero(np.any(nbr[rows,:],axis=0)))
    return A


def projected_reading(B, which, face):
    assert np.flatnonzero(B[face]).tolist()==[which]
    assert B[face,which]==1
    w,V = np.linalg.eigh(B.T@B)
    good = w>1.e-8
    assert np.min(w)>-1.e-8
    w,V = w[good], V[:,good]
    assert w.max() <= 16+1.e-8
    f = V[which]/np.sqrt(w)
    close((V*np.sqrt(w))@f,np.eye(len(V))[which])
    return w,V,f


def colors_exact(w,V,f,colors):
    h = len(w)
    A = np.sqrt(w)[:,None]*V.T
    projectors = []
    for j in range(4):
        C = A[:,colors==j]/math.sqrt(6)
        close(C.T@C,np.eye(C.shape[1]))
        projectors.append(np.eye(h)-C@C.T)
    close(sum(projectors)/4,np.diag(1-w/24))
    z = (1-w/6)*f
    paths = z[:,None]
    checks = 0
    for n in range(1,6):
        paths = np.concatenate([P@paths for P in projectors],axis=1)
        close(paths.mean(axis=1),(1-w/24)**n*z)
        var = (paths**2).sum(axis=0)
        assert np.max(var) <= f@f-1/6+1.e-11
        mass = 1/n
        r = np.sum(f**2*mass/(w+mass))
        avg = (paths**2).mean(axis=1)
        assert np.sum(avg)<=13*mass*np.sum((1/(w+mass)+1/6)*z**2)+1.e-10
        assert np.sum(avg)<=150*r
        t = np.sum((1/(w+mass)+1/6)*avg)
        y = ((1-w/24)**n*z)**2
        assert t+1.e-10 >= np.sum((1/(w+mass)+1/6)*y)
        if n<=3:
            corr = paths.T@paths/(f@f)
            assert np.max(np.abs(corr)) <= 5/6+1.e-11
            value = np.mean((1-corr)**-3)-1
            assert value >= -1.e-11
            assert value <= 3*np.mean(corr)+3400*(var.mean()/(f@f))**2
        before = z if n==1 else prev
        if n==1:
            before = before**2
        assert t<=np.sum((1/(w+mass)+1/6-w/(12*(w+mass)))*before)+1.e-10
        prev = avg
        checks += len(var)
    return checks


def four_dimensional():
    shape,d,colors,free0,anchor = cochain()
    cells = sorted(anchor)
    masses = (0.,.001,.002,.04,.08,.5,1.)
    I = [free0.index(i) for i in cells]
    B = d[:,free0]
    h,V,_ = projected_reading(B,I[0],anchor[cells[0]])
    C = {s: (V[I]/(h+s))@V[I].T for s in masses}
    for s in masses:
        exact = np.sort(np.concatenate([wall_modes(shape[0],shape[3],2,2,3,q,s)
                         for q in [0.,4.,4.,8.]]))
        close(np.linalg.eigvalsh(C[s]),exact)
    rng = np.random.default_rng(227)
    checks = paths = radii = 0
    for order in [np.arange(len(I)),rng.permutation(len(I)),rng.permutation(len(I))]:
        pivots = {s:np.diag(np.linalg.cholesky(X[np.ix_(order,order)]))**2
                  for s,X in C.items()}
        free = free0.copy()
        for j,e in enumerate(order):
            current = cells[e]
            w,V,f = projected_reading(d[:,free],free.index(current),anchor[current])
            if j in (0,3,7):
                paths += colors_exact(w,V,f,colors[free])
            for s in masses:
                close((f*f)@(w/(w+s)),pivots[s][j])
                checks += 1
            for r in (1,2,3):
                local = sorted(ball_columns(d,current,r).intersection(free))
                _,_,a = projected_reading(d[:,local],local.index(current),anchor[current])
                loss = f@f-a@a
                angle = np.arccos(np.clip(1-w/8,-1,1))
                m = r+1
                rho = 1-1/m
                multiplier = (abs((1-(rho*np.exp(1j*angle))**m)/
                                   (1-rho*np.exp(1j*angle))) *
                              ((1-rho)/(1-rho**m)))**2
                assert np.min(multiplier*(1+m*m*w))>.5
                assert np.max(multiplier*(1+m*m*w))<100
                assert -2.e-10 <= loss <= (multiplier*f)@(multiplier*f)+2.e-10
                radii += 1
            free.remove(current)
        for s in (.001,.04,.5):
            a, b, z = [pivots[t] for t in (0.,s,2*s)]
            close(np.log(a*z/(b*b)).sum(),
                  sum(r*np.linalg.slogdet(C[t])[1] for t,r in [(0.,1),(s,-2),(2*s,1)]))
            assert np.sum((a-b)**2) <= (16+s)**2*np.sum((C[0.]-C[s])**2)+1.e-12
    print('EXF 4D anchored pivots',checks,'ball projections',radii,
          'exact color paths',paths)


def gaussian():
    # Uniform derivative estimates and L2 linearization for a fixed affine mean.
    nodes,weights = np.polynomial.hermite.hermgauss(60)
    nodes *= math.sqrt(2)
    weights /= math.sqrt(math.pi)
    def Phi(x):
        return .5*math.erf(x/math.sqrt(2))
    count = 0
    largest = 0.
    for v in np.linspace(.17,1.,11):
        for b in np.linspace(-4.,4.,25):
            slope = math.exp(-b*b/(2*v))/math.sqrt(2*math.pi*v)
            for r in np.linspace(.001,.999,15):
                u = r*math.sqrt(v-1/6)
                value = np.array([Phi((b+u*z)/math.sqrt(v-u*u)) for z in nodes])
                err = value-Phi(b/math.sqrt(v))-slope*u*nodes
                quotient = math.sqrt(weights@(err*err))/(u*u)
                assert quotient < 5.
                largest = max(largest,quotient)
                count += 1
    print('EXF Gaussian remainder grid',count,'largest quotient',round(largest,7))


def terminal():
    counts = 0
    finite = []
    for k in (8,12,16,24,32):
        n = 4*k
        ny = 8*k
        end = k//2
        phi = (np.arange(ny)<ny//2).astype(float)
        cut = phi.copy()
        cut[:max(1,k//8)] = 0
        cut[ny//2-max(1,k//8):ny//2] = 0
        ah, ch = [np.fft.fft(x)/ny for x in (phi,cut)]
        assert abs(ah[1])>.31
        vals = np.zeros((end+1,ny))
        B = np.zeros_like(vals)
        for i in range(1,ny//2+1):
            q = omega(ny)[i]
            f = line(n,n,q,bond=True)
            kernel = np.fft.ifft(f).real
            # Known shoulders on the left and right of [1-L,0].
            labels = np.arange(-k,k+1)
            C = kernel[np.subtract.outer(labels,labels)%n]
            assert (C-np.diag(np.diag(C))).max() <= 1.e-11
            order = np.r_[np.arange(-k,1-end),np.arange(1,k+1),np.arange(1-end,1)]+k
            R = np.linalg.cholesky(C[np.ix_(order,order)])[-end:,-end:]
            for ell in range(1,end+1):
                Z = R[-ell:,-ell:]
                G = Z@Z.T
                V = G.sum()
                b = G[0].sum()
                assert b >= -1.e-11
                assert np.min(G.sum(axis=1))>=-1.e-9
                close(b*b,G[0,0]*(V-vals[ell-1,i]))
                assert 1/6-1.e-11<=G[0,0]<=1+1.e-11
                if i==1:
                    a = np.zeros(n)
                    a[:ell] = 1/ell
                    assert V*(abs(np.fft.fft(a))**2/f).mean() >= 1-1.e-10
                vals[ell,i] = vals[ell,-i] = V
                B[ell,i] = B[ell,-i] = b
                counts += 1
        v = vals@abs(ah)**2
        whole = B@abs(ah)**2
        trimmed = B@(ah*ch.conj()).real
        assert np.all(whole[1:]>=abs(ah[1])**2*B[1:,1]-1.e-12)
        assert np.all(trimmed[1:]>0)
        # The proof takes a late asymptotic interval. This miniature check
        # uses L=1,...,k/2 only to test the exact identities.
        w = np.log(k/np.arange(1,end+1))
        close(w@np.diff(vals[:,1]),w[-1]*vals[-1,1]-np.diff(w)@vals[1:-1,1])
        finite.append(.5*np.sum(trimmed[1:]**2/v[1:]))
    print('EXF terminal Schur row sums',counts,'trimmed covariance bounds',
          np.round(finite,7))


def filter_budget():
    n = 0
    for j in range(-250,251):
        x = F(j,300)
        assert (1-x)**-3-1-3*x == x*x*(6-8*x+3*x*x)/(1-x)**3
    for m in (2,3,5,10,21,41,82,164,328):
        rho = 1-1/m
        x = np.linspace(0.,1.,3001)
        a = np.arccos(x)
        p = (abs((1-(rho*np.exp(1j*a))**m)/(1-rho*np.exp(1j*a)))
             *((1-rho)/(1-rho**m)))**2
        assert np.max(x**(m*m)/p)<5.
        assert np.max((1+m*m*(1-x))*p)<10.
        n += len(x)
    rng = np.random.default_rng(623)
    cases = 0
    for size in range(2,23):
        for _ in range(10):
            # Signed, normalized test functions under a true conditional law.
            coeff = rng.normal(size=(12,size))
            coeff += ((1-coeff.sum(axis=1))/size)[:,None]
            second = np.mean(coeff**2,axis=0)
            b = np.sqrt(second)
            b /= b.sum()
            cost = lambda q: np.mean(np.sum((coeff-q)**2/q,axis=1))
            close(cost(b),np.sum(np.sqrt(second))**2-1)
            assert cost(b)<=cost(rng.dirichlet(np.ones(size)))+1.e-10
            cases += 1
    print('EXF three-color rational remainders 501, filter points',n,
          'optimized density tables',cases)


if __name__=='__main__':
    if sys.argv[1:] not in ([],['--lean']):
        raise SystemExit("usage: python3 -IB check.py [--lean]")
    rational()
    two_dimensional()
    symbols()
    four_dimensional()
    gaussian()
    terminal()
    filter_budget()
    if '--lean' in sys.argv:
        lean()
