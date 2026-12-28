"""Offline checks of the CMP finite estimates. No production sampling."""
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
    results = re.findall(r"'Compass255\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Compass255\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 21
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)









def near(x,y):
    np.testing.assert_allclose(x,y,rtol=2e-9,atol=2e-9)


def circuits(weight):
    W = weight.copy()
    while W.max() > 2.e-12:
        a = int(np.argmax(W.sum(axis=1)))
        walk = []
        while a not in walk:
            walk.append(a)
            assert W[a].max() > 1.e-14
            a = int(W[a].argmax())
        cycle = np.array(walk[walk.index(a):])
        nxt = np.roll(cycle,-1)
        y = W[cycle,nxt].min()
        W[cycle,nxt] -= y
        yield cycle,y
    near(W,0)


def complex_normal(rng,shape):
    return rng.normal(size=shape)+1j*rng.normal(size=shape)


def graph_tests():
    # Blow up a cycle vertex to several vertices. Keep all null modes.
    rng = np.random.default_rng(41533)
    probcount = pathcount = cover = sectors = 0
    for k,rep in product(range(1,12),range(5)):
        sizes = rng.integers(1,4,k)
        labels = np.repeat(np.arange(k),sizes)
        n = len(labels)
        pi = 1/(sizes[labels]*k)
        z = np.exp(2j*np.pi*labels[:,None]*np.arange(k)[None,:]/k)
        near(z.conj().T @ (pi[:,None]*z), np.eye(k))
        for step in range(k):
            P = np.array([((labels-x-step)%k==0)/sizes[labels] for x in labels])
            R = P*np.sqrt(pi[:,None]/pi[None,:])
            near(R.T@R, R@R.T)
            near(P@z, z*np.exp(2j*np.pi*step*np.arange(k)/k))
            if math.gcd(k,step)==1:
                assert np.linalg.matrix_rank(R) == k
                cover+=int(n%k!=0)
            probcount+=1
        for _ in range(3):
            mass = 1+rng.integers(0,10,size=k)
            mass = mass / mass.sum()
            P = np.array([mass[(labels-x)%k]/sizes[labels] for x in labels])
            near(pi@P,pi)
            lam = np.fft.ifft(mass)*k
            near(P@z,z*lam)
            seen = np.zeros(k,dtype=complex)
            for c,y in circuits(pi[:,None]*P):
                powers = np.abs(np.fft.fft(z[c],axis=0))**2/len(c)
                phases = np.exp(2j*np.pi*np.arange(len(c))/len(c))
                seen += y * (phases @ powers)
                pathcount += 1
            near(lam,seen)
            if n>=3:
                assert np.all(np.abs(lam.imag)*math.tan(math.pi/n)<=1.-lam.real+1.e-9)
                sectors+=k
    assert cover > 5
    print("CMP7,9,16: transitions, cycles, vertex trap, sector tests",
          probcount,pathcount,cover,sectors)


def operator_tests():
    # A noncommuting POVM on the cyclic group. CMP10 is stationary in both directions.
    rng = np.random.default_rng(29554)
    tests = noncomm = 0
    for k,d in product(range(2,11),range(1,6)):
        Q = np.linalg.qr(complex_normal(rng,(k*d,d)))[0].reshape(k,d,d)
        pov = Q.conj().transpose(0,2,1)@Q
        near(pov.sum(axis=0),np.eye(d))
        D = k*np.fft.ifft(pov,axis=0)
        phi = np.exp(2j*np.pi*np.arange(k)[:,None]*np.arange(k)[None,:]/k)
        for _ in range(4):
            f,g = complex_normal(rng,(2,d))
            f/=np.linalg.norm(f)
            g/=np.linalg.norm(g)
            a,b = np.exp(2j*np.pi*rng.random(2))
            for i in range(k):
                y = D[i]@f
                defect = 1.-np.vdot(y,y).real
                direct = sum(np.linalg.norm(q@(e*f-y))**2 for q,e in zip(Q,phi[i]))
                near(defect,direct)
                df = 2*(1.-(a.conjugate()*np.vdot(f,D[i]@f)).real)
                dg = 2*(1.-(b.conjugate()*np.vdot(g,D[i]@g)).real)
                for j in range(k):
                    lhs = abs(a-b)*abs(np.vdot(f,D[j]@g))
                    assert lhs <= np.sqrt(max(0,df))+np.sqrt(max(0,dg))+1.e-9
                    assert np.linalg.norm(D[(i+j)%k]@f-D[j]@y)**2 <= defect+1.e-9
                    tests += 1
                    noncomm += int(np.linalg.norm(D[i]@D[j]-D[j]@D[i])>1.e-8)
    assert noncomm > 0
    print("CMP10-15: simultaneous pairs, noncommuting pairs",tests,noncomm)


def parity():
    powers = blocks = 0
    for n in range(2,15):
        Fm = np.exp(2j*np.pi*np.arange(n)[:,None]*np.arange(n)[None,:]/n)/np.sqrt(n)
        U = np.kron(Fm,np.array([[1+1j,1-1j],[1-1j,1+1j]])/2)
        s = np.array([(-i%n)*2+1-j for i in range(n) for j in range(2)])
        near(U@U.conj().T,np.eye(2*n))
        near(U[s],U.conj())
        near(U[:,s],U.conj())
        diag = np.repeat(Fm[1]*np.sqrt(n),2)
        M = U.conj().T@(diag[:,None]*U)
        near(M.real,M)
        near(M[s][:,s],M.T)
        assert M.real.min() > -1.e-10
        H = (np.eye(2*n)+M+M.T)/3
        for k in range(2*n):
            near(np.trace(np.linalg.matrix_power(H,k)[s]),0)
            powers+=1
        for col in range(n):
            near(np.linalg.norm(U[2*col:2*col+2,::2])**2,1)
            blocks += 1
    print("CMP18-23: paired traces, type counts",powers,blocks)


def folded():
    count = 0
    for d in range(1,11):
        for i,j,k,h in product(range(d+1), repeat=4):
            gain = k*(2*i-d)+h*(2*j-d)
            if gain > d*d:
                assert (gain-d*d)**2 <= 4*d*d*i*j
            if k==h and gain>0:
                assert gain**2 <= 4*d*d*i*j
            if i*j==0:
                assert i+j<=abs(k-i)+abs(k-j)
            count += 1
    print("CMP24-25 integer comparisons",count)


if __name__ == "__main__":
    assert sys.argv[1:] in ([], ["--lean"])
    graph_tests()
    operator_tests()
    parity()
    folded()
    if "--lean" in sys.argv:
        lean()
    print("CMP255 checks passed")
