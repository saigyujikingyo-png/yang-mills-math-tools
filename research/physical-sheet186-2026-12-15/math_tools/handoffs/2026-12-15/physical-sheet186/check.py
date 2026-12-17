"""Independent deterministic finite checks for SS1–38. No Wilson sampling."""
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
    results = re.findall(r"'Sheet186\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Sheet186\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 45
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)




def subgroup_cube():
    from itertools import combinations
    groups = []
    for n in (1,2,4,8):
        for rest in combinations(range(1,8), n-1):
            H = (0,)+rest
            if all((i^j) in H for i in H for j in H):
                groups.append(H)
    assert len(groups)==16
    return groups


def char(a,g):
    return (-1)**((a & g).bit_count())


def close(a,b,tol=1.0e-9):
    assert np.allclose(a,b,rtol=tol,atol=tol), (a,b)


def group_rates(rng):
    groups=subgroup_cube()
    n=0
    for rep in range(22):
        for S in groups:
            roots=sorted({min(i^s for s in S) for i in range(8)})
            loc=[roots.index(min(i^s for s in S)) for i in range(8)]
            al=[a for a in range(8) if all(char(a,g)==1 for g in S)]
            assert len(al)==len(roots)==8//len(S)
            r=len(roots)
            table=np.array([[char(a,i) for i in roots] for a in al])
            assert np.array_equal(table@table.T,r*np.eye(r))
            step=[int(z) for z in rng.integers(1,50,r)]
            step[0]=int(rng.integers(-80,25))
            gen=np.array([[step[loc[i^j]] for j in roots] for i in roots])
            freq=table@step
            assert freq[0]==freq.max()
            assert np.array_equal(table@gen@table.T, r*np.diag(freq))
            for H in groups:
                stab=len(set(H)&set(S))
                size=len({loc[g] for g in H})
                assert size*stab==len(H)
                w=sum(step[loc[g]] for g in H)
                assert w==stab*sum(step[j] for j in {loc[g] for g in H})
                assert r*w==len(H)*sum(int(z) for a,z in zip(al,freq)
                                      if all(char(a,h)==1 for h in H))
                n+=1
    print('SS24,31–35 integer orbit/character comparisons',n)


def reports():
    from itertools import combinations
    count=0
    for n in range(4,14):
        # Every isolated jump on a fine grid, read four subinterval labels.
        # The third symbol denotes a mismatch of the two ends on its subinterval.
        period=11*n
        for j in range(period):
            for initial in (0,1):
                def report(t):
                    def label(u):
                        return (initial+((11*t+u+period-1-j)//period))%2
                    a=[]
                    for u in (0,2,5,7):
                        l,r=label(u),label(u+1)
                        z=l if l==r else 2
                        if z in a:
                            return z
                        a.append(z)
                    raise AssertionError
                seq=[report(t) for t in range(n+1)]
                assert seq[n]==1-seq[0] and sum(a!=b for a,b in zip(seq,seq[1:]))==1
                if j==initial==0:
                    bins=np.zeros((2,n),dtype=np.int64)
                bins[seq[0], next(k for k in range(n) if seq[k]!=seq[k+1])]+=1
            count+=2
        assert np.all(bins==11)
        for sub in combinations(range(n),2):
            for j,k in [sub,sub[::-1]]:
                # If the gaps share a reporting window, leave two separate copies in it.
                arc=lambda b:{i%(8*n) for i in range(8*b+5,8*b+10)}
                assert not arc(j)&arc(k)
    print('SS15–17 fine-grid lifted changes',count)


def twist_models(rng):
    count=0
    for n in (4,7,13):
        size=9*n
        delta=1/math.sqrt(n)
        gen=np.zeros((size,size))
        gen[:n,:n]=-8*delta*np.eye(n)
        for j in range(n,9*n,8):
            gen[j:j+8,j:j+8]=delta
        gen+=size**-3
        w,V=np.linalg.eigh(gen)
        W=lambda t:(V*np.exp(t*w))@V.T
        total=W(1)
        B=W(.5)
        assert np.min(B)>0.
        close(B@B,total)
        i=np.arange(size)
        perm=np.stack([np.where(i<n,i,n+((i-n)^g)) for g in range(8)])
        Z=np.trace(total)
        tr0=7*n+2*n*math.cosh(8*delta)
        assert 0<=Z-tr0<=math.exp(8*delta+size**-2)/size**2+1.e-11
        for g in range(8):
            z=total[i,perm[g]].sum()
            tr=tr0 if g==0 else tr0-8*n
            assert 0<=z-tr<=math.exp(8*delta+size**-2)/size**2+1.e-11
            for v in (.03,.25,.42,.85):
                A=W(v)
                D=rng.random(A.shape)<0.12
                M=A*D
                N=W((1-v)/2)
                F=N*(rng.random(N.shape)<.2)
                jac=N
                p=(M*W(1-v)).sum()
                p2=(F*W((1+v)/2)).sum()
                da=np.linalg.norm(A-W(1-v))
                db=np.linalg.norm(N-W((1+v)/2))
                a=np.linalg.norm(M)
                b=np.linalg.norm(F)
                assert a*a<=p+a*da+1.e-11
                assert b*b<=p2+b*db+1.e-11
                val=(M@F@jac)[i,perm[g]].sum()
                assert val<=a*b*math.exp(max(w)*(1-v)/2)+1.e-11
                count+=1
        for H in subgroup_cube():
            p=np.mean(np.array([B[:,perm[g]]**2 for g in H]),axis=0)
            root=np.mean(np.array([B[:,perm[g]] for g in H]),axis=0)
            assert np.min(p-root**2)>-1.e-11 and np.min(len(H)*root**2-p)>-1.e-11
            close((root**2).sum(),np.mean([total[i,perm[g]].sum() for g in H]))
    print('SS1–2,10–11,38 strictly positive transfer',count)


def analytic():
    for root in (10,20,100,1000,5000,10000):
        n=root**2
        u=math.expm1(8/root)
        full=n*(9+u*u/(1+u))
        seam=full-8*n
        loss=seam-n/(1+u)
        close(loss,n*u)
        assert 8*root<=loss<=8*root+50
        ordinary=n*(-math.expm1(-8/root)-8*math.expm1(1/root))
        assert -37<=ordinary<=0
        assert full-9*n <68
    print('SS38 largest circle',9*n,'seam excess / sqrt(n)',format(loss/root,'.9f'))


def slope_test(rng):
    # Duhamel-free exact integer Taylor coefficients of the two-window difference.
    # Algebra over dual numbers and a non-self-adjoint report perturbation.
    tests=0
    for n in range(4,11):
        den=5*n
        for off in (1,2,3):
            d=8
            C=np.eye(d,dtype=np.int64)[np.arange(d)^off]
            gen=np.array(rng.integers(-9,10,(d,d)))
            gen=gen+gen.T
            gen=gen+C@gen@C
            for i in range(d):
                p=np.zeros_like(gen)
                p[i,i]=1
                h=rng.integers(-100,100,(d,d))
                def coeff(j):
                    t=5*j-2
                    b=den-5*j-2
                    return int(np.trace((den*(h@p+p@h)+t*p@gen@p+b*p@p@gen)@C))
                assert coeff(1)-coeff(2)==5*gen[i,i^off]
                tests+=1
    print('SS27–30 two-window derivatives',tests)


def main():
    rng=np.random.default_rng(186)
    group_rates(rng)
    reports()
    twist_models(rng)
    slope_test(rng)
    analytic()
    if '--lean' in sys.argv:
        lean()
    print('SS1–38 deterministic checks passed')


if __name__=='__main__':
    main()
