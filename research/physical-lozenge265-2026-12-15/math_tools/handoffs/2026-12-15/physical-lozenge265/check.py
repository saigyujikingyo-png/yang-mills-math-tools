"""Offline checks of the LZG finite estimates. No production sampling."""
from fractions import Fraction as F
from itertools import product, combinations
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
    results = re.findall(r"'Lozenge265\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Lozenge265\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 39
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)


def central_seam():
    """Count changed plaquettes, with both boundary conventions checked."""
    sites = sheets = tilted = hopping = 0
    for width in range(3, 32):
        for cut in range(1, width - 1):
            # Toggling a vertical key at x adds the two incident oriented faces mod 2.
            for side in (-1, 1):
                strip = range(cut+1, width) if side == 1 else range(cut+1)
                defect = {cut}
                for x in strip:
                    defect ^= {x-1, x}
                    sites += 2
                target = width-1 if side == 1 else -1
                assert defect == {target}
                u, v = target+1, target
                assert (u, v) == ((width, width-1) if side == 1 else (0, -1))
                tilted += 1
            for y in range(2, 10):
                for z in range(2, 7):
                    # Check actual incidence of each translated layer in all transverse
                    # squares independently of whether this particular layer is flipped.
                    layer = {(y0, z0) for y0 in range(y) for z0 in range(z)}
                    for dy, dz in ((0,1), (1,0)):
                        assert layer == {((j+dy)%y, (k+dz)%z) for j,k in layer}
                        sheets += len(layer)
    for ell in range(3, 49):
        for u in range(4):
            for p in range(u%2, 2*ell, 2):
                for dv in (1, -1):
                    h = ((p+dv)%(2*ell))
                    # lower and upper half-face paths share one key
                    inc = {(p, h)}
                    lower = {j for j in range(2*ell)
                             if len(inc & {((j-1)%(2*ell),j), ((j+1)%(2*ell),j)})%2}
                    upper = {j for j in range(2*ell)
                             if len(inc & {(j,(j-1)%(2*ell)), (j,(j+1)%(2*ell))})%2}
                    assert lower == {h} and upper == {p}
                    hopping += 1
    # Test the true SU2 face, moving its sign to the wall.
    rng = np.random.default_rng(265)
    def unit(n):
        a = rng.normal(size=(n, 4))
        return a / np.linalg.norm(a, axis=1, keepdims=True)
    def mul(x, y):
        return np.column_stack(((x[:,0]*y[:,0]-(x[:,1:]*y[:,1:]).sum(1)),
                  x[:,0:1]*y[:,1:]+y[:,0:1]*x[:,1:]+np.cross(x[:,1:], y[:,1:])))
    def reface(l,u,r):
        return np.sum(mul(l,r[1:])*mul(r[:-1],u),axis=1)
    faces = 0
    for n in (5,8,11,21,31):
        for j in range(1,n-1):
            bot,top,t = unit(n),unit(n),unit(n+1)
            old = reface(bot,top,t)
            top[j] *= -1
            changed = reface(bot,top,t)
            top[j] *= -1
            t[j+1:] *= -1
            assert np.allclose(reface(bot,top,t),changed,rtol=0,atol=2e-14)
            assert np.allclose(np.delete(old-changed,j),0,rtol=0,atol=2e-14)
            assert abs(old[j]+changed[j]) < 2e-14
            faces += n
    print('LZG19-21 original and slant',sites,sheets,tilted,hopping,faces)


def check_blocks():
    """Union of m copies of a cycle, each carrying an independent private factor."""
    counts = 0
    rng = np.random.default_rng(5265)
    for n, z, b in product(range(2,8),range(2,6),range(1,7)):
        # n points per cycle, z hidden points, b ordinary ideals
        for p in range(b//2+1):
            perm = np.arange(b)
            perm[:2*p] = perm[:2*p] ^ 1
            w = rng.integers(1, 20, size=b)
            v = np.sqrt((w+w[perm])/(2*w.sum()))
            plus = np.ones(z)/math.sqrt(z)
            R = np.kron(np.outer(v,v), np.kron(np.eye(n), np.outer(plus,plus)))
            J = np.kron(np.eye(b*n), plus[:,None])
            Z = np.kron(np.eye(b)[perm],np.eye(n*z))
            front = np.kron(v[:,None], np.kron(np.eye(n),plus[:,None]))
            assert np.allclose(R,front@front.T)
            assert np.allclose(R@Z,R) and np.allclose(J.T@J,np.eye(b*n))
            one = np.ones((n,n))/n
            S = np.eye(n)-one
            Y = np.outer(plus,plus)
            T = np.kron(np.eye(b),np.kron(one+.67*S,Y+.41*(np.eye(z)-Y)))
            assert np.allclose(T@R,R@T)
            for i in range(b):
                Fi = front[i*n*z:(i+1)*n*z,:]
                assert np.allclose(Fi.T@Fi, v[i]**2*np.eye(n))
            for h in range(n):
                a = np.exp(2j*np.pi*h*np.arange(n)/n)/math.sqrt(n)
                core = np.kron(np.eye(b), np.outer(a,a.conj()))
                V = J@core@J.T
                assert np.linalg.norm(T@V-(1 if not h else .67)*V) < 1e-11
                for sign,expected in ((1, b-p-1),(-1, p)):
                    assert abs(.5*(np.trace(V)+sign*np.trace(Z@V))-int(sign==1)
                               -expected)<2e-11
                counts += 1
    # One projection can be nonnegative even when the complementary trace is negative.
    for n, z in product(range(4,18),range(2,7)):
        h = np.roll(np.eye(n),1,axis=0)
        uniform = np.ones((n,n))/n
        A = uniform+.95*(np.eye(n)-uniform)
        B = np.ones((z,z))/z
        E = B+.002*(np.eye(z)-B)
        T = np.kron(A,E)
        F = np.kron(uniform,B)
        U = np.kron(h,np.eye(z))
        tr = np.trace((np.eye(n*z)-F)@U@T)
        assert tr < 0 and np.trace(T@U) > 0
        assert np.allclose((U@T@F).trace(),1)
    print('LZG8-17 two center multiplicities, negative controls',counts,14*5)

def cheb(n,q):
    a,b=F(1),q
    for _ in range(1,n):
        a,b=b,2*q*b-a
    return b if n else a


def shifted(n,q):
    def mul(a):
        return [x-y for x,y in zip([F(0)]+[2*v/q for v in a],a+[F(0)])]
    a,b=[F(1)],[-F(1),2/q]
    for _ in range(1,n):
        a,b=b,[2*x-y for x,y in zip(mul(b),a+[F(0),F(0)])]
    return b if n else a


def polynomial():
    num=positives=equality=harnack=0
    for q,n in product((F(1,3), F(2,3), F(3,4), F(7,8), F(49,50)), range(1,14)):
        c=shifted(n,q)
        D,A=cheb(n,2/q-1),cheb(n,2/q+1)
        assert D==sum(c) and A==sum(map(abs,c)) and D>1
        for x in (q*k/38 for k in range(39)):
            assert abs(sum(v*x**i for i,v in enumerate(c)))<=1
        # A cycle kernel mixed with the uniform reset kernel on each open copy.
        # Any shift other than identity gives the trace 1-q^h on a copy at step h.
        for size in (2,4,5,13,128):
            M=1+(size-1)*q**(2*n)
            bound=max(F(0),D-(M-1))**2/(M*A*A)
            for shift in (0,1):
                mult=-1 if shift else size-1
                def tr(u):
                    return 1+mult*q**u
                score=tr(4*n)
                linear=sum(c[j]*tr(3*n+j) for j in range(n+1))
                assert abs(linear-D) <= M-1
                assert linear**2<=A*A*M*score and bound<=score
                for j in range(3*n,4*n+1):
                    assert tr(j)**2<=M*score
                    assert 2*tr(j)**2<=(1+(size-1)*q**(2*j-4*n)+tr(2*j-4*n))*score
                    harnack+=1
                positives+=int(bound>0)
                equality+=int(shift==0 and tr(4*n)==1+(size-1)*q**(4*n))
                num+=1
    assert num==650 and 0<positives<num
    print('LZG24-32 rational filters, positive, identity, Harnack',num,positives,equality,harnack)


def losses():
    # The ambient semigroup has two independent factors per ideal.
    rng=np.random.default_rng(444)
    cnt=0
    for _ in range(1800):
        m,n,q=map(int,rng.integers(1,12,3))
        a,b=rng.random(2)
        nt,qt=int(rng.integers(n)),int(rng.integers(q))
        x=1+(n-1)*a
        y=1+(q-1)*b
        g=1-a if nt else x
        k=1-b if qt else y
        aux=g*(k-1)
        wr=m*x*(y-1)
        # Every q-factor excitation is allowed as nonzero momentum. This only weakens.
        bad=wr
        F0=m*g*k-g
        assert abs(F0-((m-1)*g+m*aux))<1e-12
        assert F0+1e-12>=max(m*g*k-x,(m-1)*g+wr-2*bad)
        assert 2*bad+1e-12>=-F0+(m-1)*g+wr
        cnt+=1
    print('LZG33-35 shift controls',cnt)


if __name__ == '__main__':
    assert sys.flags.optimize == 0
    central_seam()
    check_blocks()
    polynomial()
    losses()
    if '--lean' in sys.argv:
        lean()
    print('LZG checks passed')
