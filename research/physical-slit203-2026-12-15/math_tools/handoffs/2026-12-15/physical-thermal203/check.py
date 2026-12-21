"""Deterministic finite checks for ET. No Wilson ensembles are generated."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'

import numpy as np

HERE = Path(__file__).resolve().parent


def lean():
    core = HERE.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError('Mathlib cache required for --lean')
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    src = HERE / 'Audit.lean'
    proc = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                           '-DwarningAsError=true', str(src)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Thermal203\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Thermal203\.(\w+)' does not depend on any axioms", proc.stdout))
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', src.read_text(), flags=re.MULTILINE))
    assert len(results) == 51
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)
    print('ET Lean declarations', len(results))


def close(a, b, atol=2e-10):
    np.testing.assert_allclose(a, b, atol=atol, rtol=atol)


def norm(x):
    return x / x.sum()


def affinity(p, q):
    return np.sqrt(p * q).sum()


def positive_circle(jx, jt, h):
    # Four observed slices of a short Ising tube. No vanishing hypothesis is used.
    spins = np.array(list(product((-1., 1.), repeat=3)))
    mag = jx * (spins * np.roll(spins, 1, axis=1)).sum(1) + h * spins.sum(1)
    mat = np.exp(jt * (spins @ spins.T) + (mag[:, None] + mag[None, :]) / 2)
    eig, vec = np.linalg.eigh(mat)
    mat /= eig[-1]
    eig = eig / eig[-1]
    assert eig[0] > 0
    steps = [2, 3, 2, 1]
    gaps = [0, 2, 1, 0]
    masks = []
    for hole in gaps:
        keep = np.delete(spins, hole, axis=1)
        ids = ((keep @ [1, 2] + 3) / 2).astype(int)
        masks.append([np.flatnonzero(ids == j) for j in range(4)])

    def power(n):
        return np.linalg.matrix_power(mat, n)

    def derivative(n):
        return (vec * (eig**n * np.log(eig))) @ vec.T

    def project(m, a, b):
        return m[np.ix_(a, b)]

    s = [power(n) for n in steps]
    N = sum(steps)
    base = power(N)
    heat = np.trace(base)
    pi = np.diag(base) / heat
    joint = np.zeros((8, 8, 4, 4))
    total = mixed = 0.
    for a in product(range(4), repeat=4):
        i, k, j, l = (masks[t][a[t]] for t in range(4))

        def left(b):
            return project(s[0], i, k) @ project(b, k, j)

        def right(b):
            return (project(s[2], j, l) @ project(b, l, i)).T

        K, L = left(s[1]), right(s[3])
        W, V = left(power(steps[1]+1)), right(power(steps[3]+2))
        v00, v10, v01, v11 = K*L, W*L, K*V, W*V
        p, p10, p01, p11 = map(norm, (v00, v10, v01, v11))
        m, m10, m01, m11 = map(np.sum, (v00, v10, v01, v11))
        # Direct internal spin sum independently of the two matrix products.
        brute = np.array([[sum(s[0][u,x]*s[1][x,v]*s[2][v,y]*s[3][y,u]
                               for x, y in product(k,l))
                           for v in j] for u in i])
        close(brute, v00)
        total += m
        joint[i[:,None],j[None,:],a[1],a[3]] = v00/heat
        ratio = ((p*(W/K)*(V/L)).sum() /
                 ((p*(W/K)).sum() * (p*(V/L)).sum()))
        close(ratio, m*m11/(m10*m01))
        close(affinity(p,p11), affinity(p10,p01)/math.sqrt(ratio))
        U, D = left(derivative(steps[1]))/K, right(derivative(steps[3]))/L
        c = (p*U*D).sum()-(p*U).sum()*(p*D).sum()
        mixed += (p*U*D).sum()*m
        # Reconstruct the mixed term from the two-arm linear perturbation.
        def shifted(x, y):
            return (v00*(1+x*U)*(1+y*D)).sum()
        close(c, (shifted(1,1)*m-shifted(1,0)*shifted(0,1))/m**2)
        close((p[:, :, None, None]*p11[None, None, :, :] *
               np.sqrt((p11/p)[:, :, None, None]*(p/p11)[None, None, :, :])).sum(),
              affinity(p, p11)**2)
    close(total, heat)
    close(mixed, np.dot(eig**N, np.log(eig)**2))
    uv = joint.sum((2, 3))
    close(uv, power(5) * power(3) / heat)
    close(uv.sum(0), pi)
    qo = norm(np.arange(1.,17.).reshape(4,4))
    for ai, aj, ao, ap in product(range(4), repeat=4):
        i, j = masks[0][ai], masks[2][aj]
        a = joint[:, :, ao, ap]
        p = project(a, i, j)
        b = p.sum() / (pi[i].sum()*pi[j].sum()*qo[ao,ap])
        f = p.sum(1)/(pi[i]*pi[j].sum()*qo[ao,ap])
        jstar = p.sum(0)/(pi[i].sum()*pi[j]*qo[ao,ap])
        h = p/(project(uv,i,j)*qo[ao,ap])
        density = project(uv,i,j)/np.outer(pi[i],pi[j])
        close(p*p.sum()/np.outer(p.sum(1),p.sum(0)),
              density*h*b/np.outer(f,jstar))
        close(p*pi[i].sum()/np.outer(pi[i],p.sum(0)),
              density*h/jstar[None,:])
    # Score one arm, pinning just one observed wall inside it.
    q = norm(np.array([1., 4., 2., 3.]))
    root = np.sqrt(pi)
    true_inv = independent_mean = 0.
    for t, k in enumerate(masks[1]):
        D = s[0][:,k] @ s[1][k,:]
        Y = D / (q[t]*np.outer(root,root))
        true_inv += (D*power(3)/(heat*Y)).sum()
        independent_mean += (q[t]*np.outer(pi,pi)*Y).sum()
        # Row and column terms of the crossed ratio cancel even with interior pins.
        for i,j in product(masks[0],masks[2]):
            def odds(A):
                x = project(A,i,j)
                return x[0,0]*x[1,1]/(x[1,0]*x[0,1])
            close(odds(Y), odds(D))
    close(true_inv, root@power(3)@root/heat)
    close(independent_mean, root@power(5)@root)
    assert true_inv <= 1/heat + 1e-12 and independent_mean <= 1 + 1e-12
    F = vec*eig**(N/2)/np.sqrt(np.diag(base))[:,None]
    close(np.sum(F**2,axis=1), np.ones(8))
    close(F.T@(pi[:,None]*F), np.diag(eig**N/heat))
    close(np.sum(np.outer(pi,pi)*(F@F.T)**2), np.trace(power(2*N))/heat**2)
    for n in range(1, N//2+1):
        B = power(N-n)
        p = power(n)*B/heat
        Y = power(n)/np.outer(root,root)
        r = np.sqrt(np.diag(B)/np.diag(base))
        info = np.log(p/np.outer(pi,pi))
        assert np.all(np.log(Y) >= info-np.log(np.outer(r,r))-1e-10)
        assert np.sum(p*(2-2*F@F.T)) <= 12*(np.trace(B)/heat-1)+1e-10
    return 4**4


def exact_scalar():
    # Rational moments at a crossing and the polarisation identity of ET16.
    count = 0
    for r, s, t in product(range(1,6),repeat=3):
        weights = [Q(w,r+s+t) for w in (r,s,t)]
        slopes, bends = [Q(1,3),Q(-3,5),Q(1,3)], [Q(2,7),Q(2,7),Q(4,3)]
        mean = sum(w*x for w,x in zip(weights,slopes))
        var = sum(w*(x-mean)**2 for w,x in zip(weights,slopes))
        curv = sum(w*y for w,y in zip(weights,bends))
        for T in (1,2,7,13,211):
            d2 = sum(w*(T*y+T*T*x*x)
                     for w,x,y in zip(weights,slopes,bends))
            assert d2-(T*mean)**2 == T*curv+T*T*var >= Q(2,7)*T
            count += 1
        # Each arm below is already a square root of its own positive weights.
        a,b,c,d = ([Q((r*i+s*j+t)%11+1, i+j+t)
                    for i in range(1,6)] for j in range(4))
        def part(k,l):
            return sum((u*v)**2 for u,v in zip(k,l))
        def overlap(k,l,m,n):
            return sum(u*v*x*y for u,v,x,y in zip(k,l,m,n))**2/(part(k,l)*part(m,n))
        assert overlap(a,b,c,d)*part(a,b)*part(c,d) == overlap(a,d,c,b)*part(a,d)*part(c,b)
        count += 1
    print('rational crossing and affinity checks', count)


def fourier_recovery():
    # Mixed Taylor coefficient from non-polynomial data using the real grid of ET22.
    for scale in (1., .1, .001):
        for degree in (9,15,23):
            theta = np.arange(2*degree+1)*2*np.pi/(2*degree+1)
            x = scale*np.cos(theta)
            # Symmetry cancels constant and unmixed terms before applying the weights.
            f = np.outer(np.expm1(.7*x), np.expm1(-.29*x))
            k = np.arange(-degree,degree+1)
            w = np.sum((1j*k)[:,None]*np.exp(1j*k[:,None]*(np.pi/2-theta)),0)
            w /= len(theta)
            assert np.sum(np.abs(w)) <= degree*(degree+1)+1e-9
            close((w@f@w)/scale**2, -.7*.29, 5e-9)
    print('mixed Fourier reconstructions', 9)


def sphere_rows(a):
    a = np.array(a,dtype=float)
    return a / np.linalg.norm(a,axis=1)[:,None]


def arc(u,v,t):
    theta = np.arccos(np.dot(u,v))
    value = (np.sin((1-t)*theta)*u+np.sin(t*theta)*v)/np.sin(theta)
    tangent = theta*(-np.cos((1-t)*theta)*u+np.cos(t*theta)*v)/np.sin(theta)
    return value,tangent


def force():
    # Finite bridge with endpoint factors Re tr(g u*)/2 = g . u on the unit S^3.
    U = sphere_rows([[1,-3,2,4],[3,1,2,-1],[-1,-2,3,1],[1,4,3,2]])
    V = sphere_rows([[1,0,1,3],[3,-2,1,3],[-2,0,-4,-1]])
    edges = sphere_rows([[2,0,1,-3],[1,3,-1,2],[3,0,1,-1],[-1,-1,3,1]])
    a,b,c,d = edges
    mag = sphere_rows([[0,1,-2,2],[1,4,-1,3]])
    base = np.array([[5,1,3],[2,1,1],[2,6,1],[2,3,7]],dtype=float)
    matrices = [base,base[::-1],base[:,::-1],np.roll(base,1,axis=0)+1.]
    nodes,weights = np.polynomial.legendre.leggauss(30)
    rule = list(zip((nodes+1)/2,weights/2))
    count = 0
    for beta in (.31, .93, 1.7):
        def read(g,h,w):
            z = w*np.exp(beta*((U@g)[:,None]+(V@h)[None,:]))
            p = norm(z)
            ell = math.log(z.sum())+beta*(g@mag[0]+h@mag[1])/2
            x,y = p.sum(1)@U, p.sum(0)@V
            return ell,x,y,U.T@p@V-np.outer(x,y)

        for w in matrices:
            expected = (read(b,d,w)[0]+read(a,c,w)[0]-
                        read(b,c,w)[0]-read(a,d,w)[0])
            computed = 0
            for t,x in rule:
                g,dg = arc(a,b,t)
                for t1,y in rule:
                    h,dh = arc(c,d,t1)
                    computed += x*y*beta**2*dg@read(g,h,w)[3]@dh
            close(computed, expected, 5e-12)
            assert abs(expected)>1e-6
            count += 1
        # Both endpoints move. Keeping just one bridge must change the answer.
        def logratio(g,h):
            return sum(s*read(g,h,w)[0] for s,w in zip((1,1,-1,-1),matrices))

        actual = logratio(b,d)-logratio(a,c)
        pieces = np.zeros(4)
        for t,x in rule:
            g,dg = arc(a,b,t)
            h,dh = arc(c,d,t)
            for j,w in enumerate(matrices):
                _,u,v,_ = read(g,h,w)
                pieces[j] += x*beta*(u@dg+v@dh)
        close(actual, pieces@[1,1,-1,-1])
        assert abs(actual-(pieces[0]-pieces[2]))>1e-5
        # Give the first endpoint, then integrate a second endpoint with positive weights.
        # The conditional score subtracts the weighted two-arm mean at the first end.
        def conditional(t):
            g,dg = arc(a,b,t)
            labels = []
            for h in edges:
                x,y = read(g,h,matrices[0]),read(g,h,matrices[1])
                labels.append((x[0]+y[0],beta*dg@(x[1]+y[1])))
            ell,J = np.array(labels).T
            p = norm(np.exp(ell))
            return p,J-p@J
        for t in (.2,.5,.75):
            p,J = conditional(t)
            e = 1e-5
            fd = (np.log(conditional(t+e)[0])-np.log(conditional(t-e)[0]))/(2*e)
            close(J,fd,1e-8)
            close(p@J,0.)
            close(np.sum(((np.sqrt(conditional(t+e)[0])-np.sqrt(conditional(t-e)[0]))/(2*e))**2),
                  (p@J**2)/4,1e-8)
            count += 1
        count += 1
    print('unit quaternion bridge, force, Fisher checks',count)


def rotate(x, n, j=1):
    j %= n
    return ((x<<j)|(x>>(n-j))) & ((1<<n)-1)


def hidden(row,n):
    x = 0
    for j,v in enumerate(row):
        x ^= rotate(int(v),n,j)
    return x


def p_bits(t,n):
    z = np.exp(-t)
    b = (1-z)/2
    return np.array([b**j.bit_count()*(1-b)**(n-j.bit_count()) for j in range(2**n)])


def bit_kernel(t,n):
    ids = np.arange(2**n)
    return p_bits(t,n)[ids[:,None]^ids[None,:]]


def local_twist():
    # Sum every local vertical variable before comparing with the hidden semigroup.
    count = 0
    for n,d in ((2,.5),(3,.89),(3,1.71)):
        rows = list(product(range(2**n),repeat=n))
        f = p_bits(d/n,n)
        p = p_bits(d,n)
        h = np.array([hidden(row,n) for row in rows])
        differences = np.array(rows)
        block = np.empty(len(rows))
        for idx,u in enumerate(rows):
            z = np.ones(len(rows))
            for x in range(n):
                y = np.array([rotate(v,n) for v in differences[:,(x+1)%n]])
                z *= f[u[x]^differences[:,x]^y]
            block[idx] = np.mean(z)
        close(block, p[h]/2**(n*(n-1)))
        close(block.sum(),1.)
        weights = block[np.bitwise_xor.outer(np.arange(len(rows)),np.arange(len(rows)))]
        # Every reported word has the same fibre count in each of the shifted coordinates.
        for x in range(n):
            for j in range(n):
                menu = [row for row in rows if all(v==0 for a,v in enumerate(row) if a != x)]
                assert sorted(hidden(row[j:]+row[:j],n) for row in menu) == list(range(2**n))
            count += len(rows)
        close((weights@weights),bit_kernel(2*d,n)[h[:,None],h[None,:]]/2**(n*(n-1)))
        # x transfer from a direct sum around three thermal layers, per hidden input/output.
        if n == 3:
            layers = (d/7,d*2/7,d*4/7)
            coord = np.arange(2**n)
            v = np.array(rows)
            out = np.zeros((2**n,2**n))
            for i,j in product(coord,repeat=2):
                z = np.ones(len(rows))
                for r,dj in enumerate(layers):
                    y = i^rotate(j,n) if r==0 else 0
                    z *= p_bits(dj/n,n)[v[:,r]^v[:,(r+1)%n]^y]
                out[i,j] = z.sum()/2**n
            close(out, p_bits(d/n,n)[coord[:,None]^np.array([rotate(j,n) for j in coord])[None,:]])
            close(np.trace(np.linalg.matrix_power(out,n)),np.trace(weights))
            assert max(abs(np.linalg.eigvals(out).imag))>.2
    print('local plaquette sums and aperture fibres',count)


def conditional_spectrum():
    count = 0
    for n in (2,3,4,5,6,8):
        labels = np.arange(1<<n)
        sites = np.array([[rotate(i,n,j) for i in labels] for j in range(n)])
        for s in (1.8,4.,4.25):
            t = bit_kernel(s/2,n)
            unit = t / np.linalg.norm(t)
            heat = np.array([math.exp(-s*i.bit_count()) for i in labels])
            p = norm(heat)
            K = heat.sum()
            close(np.sum(t*t),K)
            a = np.array([(13*j+7)%(1<<n) for j in range(n)])
            b = np.array([(23*j+3)%(1<<n) for j in range(n)])
            g,h = 1%n,(n-1)
            a[g]=b[h]=0
            # Each gap coordinate is mapped to the hidden full state by a fixed permutation.
            u = hidden(a,n)^sites[g]
            v = hidden(b,n)^sites[h]
            matrices = []
            for j in range(n):
                d = unit[u[:,None],sites[j,v][None,:]]
                matrices.append(d)
                q = n//math.gcd(n,j)
                exact = ((1+math.exp(-s*q))**(n//q))/K
                close(np.sum(matrices[0]*d),exact)
                if n<=6:
                    close(np.linalg.svd(d,compute_uv=False)**2,np.sort(p)[::-1])
                count += 1
            amplitudes = np.fft.fft(np.array(matrices),axis=0)/n
            for l,M in enumerate(amplitudes):
                # Fourier projectors formed independently on the unconditioned state space.
                P = sum(np.exp(-2j*np.pi*l*j/n)*np.eye(len(labels))[:,sites[j]]
                        for j in range(n))/n
                close(P@P,P)
                close(P,P.conj().T)
                close(M,(unit@P)[u[:,None],v[None,:]])
                if n<=6:
                    svals = np.linalg.svd(M,compute_uv=False)**2
                    assert np.max(np.cumsum(svals)-np.cumsum(np.sort(p)[::-1]))<2e-10
                count += 1
    print('thermal singular spectra and translation residues',count)


def low_class_weight():
    # Distinct left/right class masses. The second conditional block can be tiny.
    def unit(B):
        return B/np.linalg.norm(B)

    count = 0
    for scale,eta in product((1.,1e-4,1e-12,1e-30,1e-70), (0.,1e-8,1e-3)):
        x = norm(np.array([1.,3.]))
        y = norm(np.array([2.,1.]))
        w = norm(np.array([1.,scale]))
        blocks = [unit(np.array([[5.,2.],[3.,1.]])),unit(np.array([[1.,7.],[2.,1.]]))]
        old = np.zeros((4,4))
        new = np.zeros_like(old)
        bound = 0.
        for j,B in enumerate(blocks):
            v = math.sqrt(x[j]*y[j])
            right = math.sqrt(w[j])*B/v
            left = right+eta*np.array([[1.,.1],[.7,2.]])
            block_error = math.sqrt(w[j])*np.linalg.norm(unit(left)-unit(right))
            upper = 2*v*np.linalg.norm(left-right)
            assert block_error<=upper+2e-15*math.sqrt(w[j])
            if eta > 0 and scale < 1e-25 and j == 1:
                assert np.linalg.norm(unit(left)-unit(right))>.1
            sl = slice(2*j,2*j+2)
            old[sl,sl] = v*right
            new[sl,sl] = math.sqrt(w[j])*unit(left)
            bound += upper**2
        assert np.linalg.norm(old-new) <= math.sqrt(bound)+2e-15
        sd = lambda A: np.linalg.svd(A,compute_uv=False)
        assert np.linalg.norm(sd(old)**2-sd(new)**2,1)<=2*np.linalg.norm(old-new)+2e-14
        count += 1
    print('two-class weighted normalization checks',count)


def orbit_and_crossing():
    count = 0
    for q in (2,4,8,16,32,64,128):
        for r in range(1,q):
            assert any((a*r)%q==q//2 for a in range(1,q+1))
        i = np.arange(q)
        x = 2*np.pi*i/q
        F = np.stack([np.ones(q),np.cos(x),np.sin(x)],1)/np.sqrt(2.)
        close(np.diag(F@F.T),np.ones(q))
        close(np.sum(F*np.roll(F,q//2,axis=0),axis=1),np.zeros(q))
        assert (2-2*F@F.T+np.eye(q)).min() >= 1/q**2
        for y in (F,(F+np.roll(F,1,axis=0))/2,F+.1):
            d = np.linalg.norm(y[:,None,:]-F[None,:,:],axis=2)
            assert np.max((d<=1/(3*q)).sum(1))<=1
        count += q-1
    # Several analytic branches, differing slopes, positive curvature, two classes.
    n = np.array([[2,0,1],[0,1,3]])
    a = np.array([-.3,.25,.6])
    b = np.array([.6,.2,.42])
    for T,u,v in product((5,40,210),(-.1,0.,.15),(-.09,.1,.15)):
        def weights(z):
            return n@np.exp(T*(a*z+b*z*z/2))
        z,w = u+.03j,v-.04j
        ratio = np.abs(weights((z.conjugate()+w)/2))/np.sqrt(weights(u)*weights(v))
        assert np.all(ratio<=np.exp(-T*.2*abs(z-w)**2/8)+1e-10)
        count += 2
    print('dyadic orbit and complex crossing checks',count)


def gaussian():
    count = 0
    for a,T,m,n in ((1.,8,1.,2),(.5,8,.125,3),(.25,12,.3,5),(.25,16,.0625,8)):
        N = int(T/a)
        I = np.eye(N)
        lap = (2*I-np.roll(I,1,axis=0)-np.roll(I,-1,axis=0))/a**2
        d = a*n
        r = (np.arange(N)[:,None]-np.arange(N)[None,:])%N*a
        gap = max(1,int(1/a))
        G,H = np.arange(gap),np.arange(gap)+N//2
        D = T/2-gap*a
        for ky,kz in ((0,0),(1,2),(2,3)):
            freq = (4/a**2)*(np.sin(np.pi*a*ky/8)**2+np.sin(np.pi*a*kz/32)**2)
            A = lap+(m*m+freq)*I
            # Direct Schur complement of the n-1 interior lattice slices.
            temporal = np.diag(2*np.ones(n-1))-np.eye(n-1,k=1)-np.eye(n-1,k=-1)
            block = np.kron(temporal,I)/a+a*np.kron(np.eye(n-1),A)
            direct = np.linalg.inv(block)[:N,-N:]/a**2
            Q = np.zeros_like(A)
            nuclear = 0
            for l in range(1,n):
                nu = (2/a)*np.sin(np.pi*l/(2*n))
                p = math.sqrt(m*m+freq+nu**2)
                theta = (2/a)*np.arcsinh(a*p/2)
                z = np.exp(-theta*r)+np.exp(-theta*(T-r))
                z *= a/(2*p*math.sqrt(1+(a*p/2)**2)*(-np.expm1(-theta*T)))
                close((A+nu**2*I)@z,I,2e-11)
                piece = z[np.ix_(G,H)]
                assert np.linalg.matrix_rank(piece,tol=1e-11)<=2
                bound = (gap*a)*np.exp(-theta*D)/(p*math.sqrt(1+(a*p/2)**2)*(-np.expm1(-theta*T)))
                assert np.linalg.svd(piece,compute_uv=False).sum() <= bound+1e-11
                c = 2*(-1)**(l+1)*math.sin(np.pi*l/n)**2/(a*a*d)
                Q += c*z
                nuclear += abs(c)*bound
                count += 1
            close(Q,direct,1e-10)
            assert np.linalg.svd(direct[np.ix_(G,H)],compute_uv=False).sum()<=nuclear+1e-10
            count += 1
    print('Gaussian Schur complements, Green kernels and trace bounds',count)


def controls():
    for x in (1.,2.,8.,32.,128.):
        a = 1/8192
        YE = 2/a * math.asinh(math.sin(math.pi*a/x))
        close(YE,2*math.pi/x,1e-7)
    for j in range(8):
        close(math.sin(j*math.pi/2)**2+math.cos(j*math.pi/2)**2,1.)
    close(8*math.sin(math.pi/4)**2,4.)
    for j in (10,20,30):
        a = math.ldexp(1.,-j)
        beta = 9*math.log(1/a)
        assert 4*math.sin(math.pi*a)**2*beta < .01
        assert 1/(beta*a**2)>1e3
    print('shape and bare-scale controls',17)


def main():
    if sys.argv[1:] not in ([],['--lean']):
        raise SystemExit('usage: python3 -IB check.py [--lean]')
    exact_scalar()
    fourier_recovery()
    reports = sum(positive_circle(*x)
                  for x in ((.23,.34,.01),(.17,.4,-.13),(.55,.21,.1)))
    print('four-slice Ising residual reports',reports)
    force()
    local_twist()
    conditional_spectrum()
    low_class_weight()
    orbit_and_crossing()
    gaussian()
    controls()
    if '--lean' in sys.argv:
        lean()
    print('ET checks passed')


if __name__ == '__main__':
    main()
