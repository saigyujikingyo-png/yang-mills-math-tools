"""Independent deterministic finite checks for FL. No Wilson sampling."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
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
    print(proc.stdout, end='')
    proc.check_returncode()
    results = re.findall(r"'Flow205\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Flow205\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 31
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def close(x, y, scale=3.e-9):
    assert np.allclose(x, y, atol=scale, rtol=scale), (x, y)


def folded_roots():
    """Two identical positive arms, with an initial continuous tangent.
    The arms are integrated before normalization. Test true projections and
    truncations with the other endpoint on an arbitrary probability grid."""
    rng = np.random.default_rng(2601205)
    count = 0
    false_one = 0
    for n, r, e in product((3, 4, 6, 9, 17), (2, 3, 7), (2, 4)):
        x = rng.normal(size=(n, 4))
        x /= np.linalg.norm(x, axis=1, keepdims=True)
        wt = rng.uniform(.3, 1.4, n)
        wt /= wt.sum()
        for beta in (.7, 1.6, 3.4):
            transfer = np.exp(beta*(x@x.T - 1))
            magnetic = rng.uniform(.75, 1.3, n)
            S = (magnetic[:, None] * transfer * magnetic) * np.sqrt(wt[:, None]*wt)
            S /= np.linalg.norm(S, 2)
            val, basis = np.linalg.eigh(S)
            basis = basis[:, ::-1]
            B = np.linalg.matrix_power(S, e)
            sn = B@B
            denom = np.sqrt(np.diag(sn))
            pi = np.diag(sn) / np.trace(sn)
            phi = basis / np.sqrt(pi[:, None])
            close(phi.T@(phi*pi[:, None]), np.eye(n))
            for u in range(n):
                F0 = B[u] / denom[u] / np.sqrt(pi)
                law = F0**2*pi
                close(law.sum(), 1.)
                zeta = phi/F0[:, None]
                close(zeta.T@(zeta*law[:, None]), np.eye(n))
                J = S[u, :, None] * np.linalg.matrix_power(S, e-1)
                joint = J * B[u, None, :] / denom[u]**2
                close(joint.sum(0), law)
                # All four embedding directions projected to the common tangent.
                force = np.sqrt(beta)*(x-(x@x[u])[:, None]*x[u])
                C = force - joint.sum(1)@force
                mean = joint.T @ C / law[:, None]
                Csq = C.T @ (joint.sum(1)[:, None]*C)
                M = mean.T@(law[:, None]*mean)
                # Given Y, independent arms draw their adjacent points twice.
                pairs = (joint / law)@joint.T
                close(C.T@pairs@C, M)
                assert np.linalg.eigvalsh(Csq - M).min() >= -3.e-10
                false_one += int(np.trace(Csq-M)>1.e-8)
                grad = zeta.T @ (joint.T @ C)
                close(grad.T@grad, M)
                for i, v in enumerate(np.eye(4)):
                    v = v-x[u]*(v@x[u])
                    def coefficient(t):
                        pos = x[u]+t*v
                        pos /= np.linalg.norm(pos)
                        # An additional arbitrary initial half magnetic weight.
                        row = S[u]*np.exp(beta*(x@(pos-x[u]))+t*.729)
                        amp = row @ np.linalg.matrix_power(S, e-1)
                        return amp/np.linalg.norm(amp) @ basis
                    h = 1.e-5
                    close((coefficient(h)-coefficient(-h))/(2*h*np.sqrt(beta)),
                          grad[:, i], 8.e-9)
                assert np.linalg.norm(grad[:r])**2 <= np.linalg.eigvalsh(M)[-r:].sum()+1.e-10
                count += 1
    assert false_one == count
    print('Folded true arms and thermal columns:', count,
          'strict errors if replacing cross by self:', false_one)


def block_waves():
    """Noncommuting mass blocks. Jacobi bridge with reflected pair of arms.
    Each normalized force is affine and the pinned scalar dynamics on linear
    functions is the block precision. This is not Wilson sampling."""
    rng = np.random.default_rng(5027)
    nw = nf = nm = 0
    for N, d, rate in product((8, 16, 24, 32, 48), (2, 3, 4), (0., .1, 1., 3.)):
        h = N//2
        size = (N-1)*d
        A = np.kron(2*np.eye(N-1)-np.eye(N-1, k=1)-np.eye(N-1, k=-1), np.eye(d))
        slot = lambda k: slice((k-1)*d,k*d)
        for k in range(1,h+1):
            s = rng.normal(size=(d, d))
            mag = rate*(s.T@s)/d
            for p in {k,N-k}:
                A[slot(p),slot(p)] += mag
        ev, V = np.linalg.eigh(A)
        assert ev[0] > 0
        cov = np.linalg.inv(A)
        a = V[slot(1)]
        z = V[slot(h)]
        b = V[slot(N-1)]
        pred = np.linalg.inv(cov[slot(h),slot(h)])
        M = cov[slot(1),slot(N-1)]
        close(M, cov[slot(1),slot(h)]@pred@cov[slot(h),slot(1)])
        close(M, (a/ev)@b.T)
        roots = np.sqrt(ev)
        j = h-1
        for t in (j/32,j/16,j/8,j/4,j/2,1.0*j):
            C = np.cos(t*roots)
            D = np.sin(t*roots)/roots
            bd = math.exp(j*math.log(18)+2*j*math.log(t)-math.lgamma(2*j+1))
            for f, bound in ((C, bd), (D, bd*t/(2*j+1))):
                assert np.linalg.norm((a*f)@z.T,2) <= bound + 2.e-11
            residual = (a*((1-C)/ev))@z.T
            proj = residual @ pred @ residual.T
            assert np.linalg.eigvalsh(proj)[-1] <= (
                (t*(1+np.sqrt(18)*t)*bd)**2+2.e-10)
            nw += 1
        for m in (2, 4, 6, 12):
            w = np.sinc(roots*j/(16*m*np.pi))**m
            cross = (a*(w*w/ev))@b.T
            bound = 9*(N/16)**2*4.**(2-N)
            assert np.linalg.norm(M-cross,2) <= bound+1.e-11
            plus = (a*(w*w/ev))@a.T
            eta = np.sqrt(18)*(j/16)*(1+np.sqrt(18)*j/16)*4.**(-j)
            assert np.linalg.eigvalsh(M-2*plus)[-1] <= 2*eta**2+1.e-11
            even = ((a+b)*(w*w/ev))@(a+b).T
            odd = ((a-b)*(w*w/ev))@(a-b).T
            close((even-odd)/4,cross)
            nf += 1
        # Minimum over deterministic vector fields in the first chaos.
        E = np.eye(size)[:,slot(1)]
        B = A+np.eye(size)/N**2
        W = np.linalg.solve(B,E)
        Q = (a/(ev*(1+N*N*ev)))@a.T
        def energy(v):
            r = E-A@v
            return r.T@cov@r + v.T@v/N**2
        close(energy(W), Q)
        for weight in (.01,.1,.6,1.):
            dw = weight*rng.normal(size=W.shape)
            close(energy(W+dw)-Q, dw.T@B@dw)
            nm += 1
    print('Jacobi bridge waves:',nw,'filters:',nf,'field costs:',nm)


def free_modes():
    tests = 0
    for N in (8, 16, 32, 96, 128, 512, 2048):
        q = np.arange(1, N, dtype=float)*np.pi/N
        for tau in (0., .001, .1, 1., 2., 10., 24.):
            mu = tau/N
            nu = 2*np.arcsinh(mu/2.)
            ev = mu**2 + 4*np.sin(q/2)**2
            selfm = 2*np.sin(q)**2/ev
            signs = (-1.)**np.arange(N-1)
            M = N*np.sinh(nu)/np.sinh(N*nu) if nu else 1.
            close(signs@selfm, M, 8.e-10)
            osc = np.arange(N-1,0,-1,dtype=float)
            W = np.sinh(osc*nu)/np.sinh(N*nu) if nu else osc/N
            close((2+mu*mu)*W-np.r_[0.,W[:-1]]-np.r_[W[1:],0.],
                  np.r_[1.,np.zeros(N-2)])
            assert W@W<=N
            for m in (1, 2, 3, 4, 6):
                L = selfm / (1+N*N*ev)**m
                R = 2/(1+tau*tau+4*np.arange(1.,N)**2)**m
                assert np.all(L<=R+1.e-16)
                tests += 1
    print('Scalar sine transforms and resolvent bounds:',tests)


def integer_checks():
    n = 0
    for j in range(1,129):
        t = F(j,16)
        amp = 18**j*t**(2*j)/math.factorial(2*j)
        assert amp <= F(1,4)**j
        assert amp*t/(2*j+1) <= t/4**j
        n += 2
    for k in range(1,20):
        for bins in range(1,12):
            e = F(1,bins)
            x = F(3,k)
            for t in range(-12,13):
                v = F(t,k)
                u = (v-e*x)**2+x*x
                assert (1+e*e)*u-v*v == ((1+e*e)*x-e*v)**2 >= 0
                n += 1
    print('Exact factorial and square checks:',n)


if __name__ == '__main__':
    assert not sys.flags.optimize
    folded_roots()
    block_waves()
    free_modes()
    integer_checks()
    if '--lean' in sys.argv:
        lean()
    print('FL passed; finite checks only')
