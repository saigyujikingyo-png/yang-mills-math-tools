"""Independent deterministic finite checks for QD. No Wilson sampling."""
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
    results = re.findall(r"'Quadrant222\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Quadrant222\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 36
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)

def close(x, y, scale=3.e-9):
    assert np.allclose(x, y, atol=scale, rtol=scale), (x, y)



from itertools import permutations, combinations

def trans(a):
    return tuple(zip(*a))


def mul(a, b):
    return tuple(tuple(sum(x*y for x,y in zip(u, v)) for v in trans(b))
                 for u in a)


def tr(a):
    return sum(row[i] for i, row in enumerate(a))


def inner(a, b):
    return sum(x*y for u,v in zip(a,b) for x,y in zip(u,v))


def tup(a):
    return tuple(tuple(map(int,r)) for r in a)


def mm(*seq):
    a=seq[0]
    for b in seq[1:]:
        a=mul(a,b)
    return a


def add(*mats):
    return tuple(tuple(map(sum,zip(*rows))) for rows in zip(*mats))


def scl(k,a):
    return tuple(tuple(k*x for x in row) for row in a)


def norm2(a):
    return inner(a,a)


def mart():
    # Noncommuting integer Kraus matrices. The two-record map has a
    # nonscalar, strictly positive Perron density with full ordinary rank.
    p=((2,1),(1,2))
    h=mm(p,p)
    lam=104
    mats=[((9,1),(1,3)),((3,1),(1,9))]
    assert mm(*mats)!=mm(*mats[::-1])
    assert add(*(mm(m,p,trans(m)) for m in mats))==scl(lam,p)
    # Use the coordinates B=M Phi M* and the pairing tr(Phi B Phi B').
    def state(m):
        b=mm(m,p,trans(m))
        z=inner(p,b)
        return z,scl(F(1,z),b)
    def purity(b):
        return tr(mm(p,b,p,b))
    level=[((1,0),(0,1))]
    prev=purity(scl(F(1,tr(h)),p))
    n=0
    for depth in range(1,10):
        gain=F(0)
        next_mass=F(0)
        for m in level:
            z,b=state(m)
            children=[state(mm(m,k)) for k in mats]
            assert sum(k for k,_ in children)==lam*z
            assert add(*(scl(k,a) for k,a in children))==scl(lam*z,b)
            for k,a in children:
                gain+=k*purity(add(a,scl(-1,b)))
                next_mass+=k*purity(a)
            n+=1
        den=tr(h)*lam**depth
        assert next_mass/den==prev+gain/den and gain>=0
        prev=next_mass/den
        level=[mm(m,k) for m in level for k in mats]
    assert F(99,100)<prev<1
    # First passage in the observed filtration, never selecting a future record.
    def stop(m,d):
        z,a=state(m)
        if d==7 or purity(a)>F(19,20):
            return scl(F(z,lam**d),a)
        return add(*(stop(mm(m,k),d+1) for k in mats))
    assert stop(((1,0),(0,1)),0)==p
    print('QD3–6 exact martingale nodes',n,'last purity %.10g'%float(prev))


def cycles(a,p,q,n):
    # To avoid hidden normalizations compute probabilities with a common
    # integer factor z^n, retaining every matrix element including ties.
    h=mm(p,a,q)
    z=inner(a,h)
    core=mm(a,trans(h))
    powtr=[1]+[tr(mm(*([core]*k))) for k in range(1,n+1)]
    assert powtr[1]==z
    def val(x,idx,jdx):
        return math.prod(x[i][j] for i,j in zip(idx,jdx))
    def weight(s):
        left=set(range(n))
        pr=1
        while left:
            j=next(iter(left))
            k=0
            while j in left:
                left.remove(j)
                j=s[j]
                k+=1
            pr*=powtr[k]
        return pr
    total=second=alt=per=0
    perm=tuple(permutations(range(n)))
    states=list(product(range(len(a)),repeat=n))
    right=list(product(range(len(a[0])),repeat=n))
    kw={s:0 for s in perm}
    for i,j in product(states,right):
        y=val(h,i,j)
        x=val(a,i,j)
        total+=x*y
        for s in perm:
            sright=tuple(j[u] for u in s)
            kw[s]+=val(a,i,sright)*y
        if n==2:
            second+=F(x*val(h,i,j[::-1])**2,y)
    assert total==z**n
    for s,k in kw.items():
        assert k==weight(s)
        alt+=(-1)**sum(s[i]>s[j] for i in range(n) for j in range(i+1,n))*k
        per+=k
    if n==2:
        assert second<=total
    if n>min(len(a),len(a[0])):
        assert alt==0
    assert 0<=alt<=per
    return len(states)*len(right)*len(perm)


def signed(a,x,y):
    v=a[x[0]][y[0]]*a[x[1]][y[1]]
    w=a[x[0]][y[1]]*a[x[1]][y[0]]
    return v+w,v-w


def stat(a, x, y):
    s,o=signed(a,x,y)
    return F(o,s)


def sign(x):
    return int(x>0)-int(x<0)


def root_tests(a,p,q):
    h=mm(p,a,q)
    z=inner(a,h)
    gamma=F(tr(mm(a,trans(h),a,trans(h))),z*z)
    d=range(len(a))
    s=range(len(a[0]))
    vals=[F(0)]*8
    for x,y in product(product(d,repeat=2),product(s,repeat=2)):
        v,w=(a[x[0]][y[0]]*a[x[1]][y[1]],a[x[0]][y[1]]*a[x[1]][y[0]])
        r,u=(h[x[0]][y[0]]*h[x[1]][y[1]],h[x[0]][y[1]]*h[x[1]][y[0]])
        for j,value in enumerate([v*r,w*r,v*u,F(v*u*u,r),w*u,
                                  min(v,w)*r,F((v+w)*r,2),F((v-w)*r,2)]):
            vals[j]+=value
    tot,rm,rh,sq,cross,eta,mass,odd=[v/z**2 for v in vals]
    assert (tot,cross,rm,rh,mass,odd)==(1,1,gamma,gamma,(1+gamma)/2,(1-gamma)/2)
    assert sq<=1 and eta<=gamma
    dens=tuple(tuple(x*y for x,y in zip(r,t)) for r,t in zip(a,h))
    lm=list(map(sum,dens))
    rm=list(map(sum,trans(dens)))
    for th in [F(1,2),F(1),F(25,16),F(9,4),F(4),F(16)]:
        low=F(sum(dens[i][j] for i in d for j in s
                  if dens[i][j]*z<=lm[i]*rm[j]*th),z)
        assert low**8<=4*th**4*eta
        assert low**4<=2*th*th*eta
        assert eta<=low**2 or th*(eta-low**2)**2<=2
        assert eta<=low or th*(eta-low)**2<=1
    return eta,mass,gamma

def sign_tree(mats,p,q):
    # Keep orientations, interleaving both choices of the second cut.
    m0,m1,m2,m3=mats
    m01,m23=mm(m0,m1),mm(m2,m3)
    m=mm(m01,m23)
    h=mm(p,m,q)
    z=inner(h,m)
    eta,mass,gamma=root_tests(m,p,q)
    sets=[tuple(product(range(len(a)),repeat=2)) for a in mats]
    sets.append(tuple(product(range(len(q)),repeat=2)))
    accum=[F(0)]*15
    adapt=F(0)
    count=0
    for env in product(*sets):
        x,l,w,r,y=env
        # A nonanticipating choice after revealing x,w,y.
        left=stat(m01,x,w)
        right=stat(m23,w,y)
        dets=[stat(a,u,v) for a,u,v in zip(mats,env,env[1:])]
        sl,sr=dets[0]*dets[1],dets[2]*dets[3]
        path=[stat(m,x,y),left*right,
              sl*right if abs(left)>=abs(right) else left*sr,
              sl*sr]
        start=sign(path[0])
        tau=next((i for i,a in enumerate(path) if start*a<=0),None)
        bad=tau is not None
        fee=1 if bad else min(1,sum(1-abs(xi) for xi in dets))
        hit=1-start*path[tau] if bad else 0
        loss=0 if bad else 1-abs(path[-1])
        signed_gain=sum((b-a)**2 for a,b in zip(path,path[1:]))
        obs=math.prod(F(signed(a,u,v)[0],2)
                      for a,u,v in zip(mats,env,env[1:]))
        out=h[x[0]][y[0]]*h[x[1]][y[1]]
        twist=h[x[0]][y[1]]*h[x[1]][y[0]]
        base=math.prod(a[u[0]][v[0]]*a[u[1]][v[1]]
                       for a,u,v in zip(mats,env,env[1:]))
        # QD35. Split in an order depending on the ordered middle wall.
        # Any nonpositive signed factor (including the initial one) stops.
        good=lambda y: max(0,2*y/(1+y))
        steps=[(path[0],),(left,right)]
        if sum(w)+w[0] < 2:
            steps.append((dets[0],dets[1],right))
        else:
            steps.append((left,dets[2],dets[3]))
        steps.append(tuple(dets))
        term=next((g for g in steps if min(g)<=0),steps[-1])
        adapt+=base*out*(1-math.prod(good(v) for v in term))
        t=obs*out
        for i,val in enumerate([t,t*(1-abs(path[0])),t*bad,t*fee,t*hit,
             t*loss,t*(1-path[0]**2),t*(1-path[-1]**2+signed_gain),
             base*out,base*twist,base*out*fee,base*twist*fee,
             t*path[0],t*path[-1],t*int(min(map(abs,path))<=F(1,3))]):
            accum[i]+=val
        count+=1
    b,j,f,fee,hit,loss,v,d,a,r,e,t,ini,last,stop=[v/z**2 for v in accum]
    adapt/=z*z
    assert adapt<=eta and (eta-adapt)**2<=adapt
    assert (a,r,b,j,hit+loss,v,2*fee,ini,last)==(
        1,gamma,mass,eta,eta,d,e+t,(1-gamma)/2,(1-gamma)/2)
    assert f<=hit<=2*f and F(3,5)*(fee-f)<=loss<=fee-f
    assert F(2,3)*stop<=eta and F(3,10)*e<=eta
    assert eta<=e or (eta-e)**2<=e
    return count


def exact():
    rng=np.random.default_rng(222)
    cnt=trees=cases=0
    pos=neg=tie=0
    for d,s in [(2,2),(2,3),(3,2),(3,3)]:
        for trial in range(7):
            def mat(a,b):
                return tup(rng.integers(1,15,size=(a,b)))
            def psd(a):
                v=mat(a,a)
                return mm(v,trans(v))
            p,q=psd(d),psd(s)
            mats=[mat(d,2),mat(2,3),mat(3,2),mat(2,s)]
            m=mm(*mats)
            root_tests(m,p,q)
            count=3 if (d,s)!=(2,2) else 4
            for n in range(2,count+1):
                cnt+=cycles(m,p,q,n)
            # Each implementation of QD7 retains all intermediate labels.
            x=tuple(product(range(d),repeat=2))
            y=tuple(product(range(s),repeat=2))
            h=mm(p,m,q)
            def pair(a,twisted):
                return tuple(tuple(a[i][l]*a[j][k] if twisted else a[i][k]*a[j][l]
                                   for k,l in product(range(len(a[0])),repeat=2))
                             for i,j in product(range(len(a)),repeat=2))
            for pattern in product(range(2),repeat=len(mats)):
                assert mm(*(pair(a,u) for a,u in zip(mats,pattern)))==pair(m,sum(pattern)%2)
                cases+=len(x)*len(y)
            if trial<3:
                trees+=sign_tree(mats,p,q)
            for i in x:
                for j in y:
                    o=signed(m,i,j)[1]*signed(h,i,j)[1]
                    pos+=o>0
                    neg+=o<0
                    tie+=o==0
    assert min(pos,neg,tie)>0
    print('QD7–13 exact permutations',cnt,'segmented entries',cases,
          'signs',pos,neg,tie)
    print('QD18–26 adaptive skeletons',trees)


def examples():
    for n in [4,5,9,16,25,64]:
        p=np.ones((n,n))/n
        eps=1/(n*n)
        k=(1-eps)*np.eye(n)+eps*p
        for ell in [1,2,3,5,8]:
            m=np.linalg.matrix_power(k,ell)
            d=p@m@p
            close(d,p)
            close(np.linalg.norm(d)**2,1)
            a=1-(1-eps)**ell
            v=np.sum((m*d)**2)
            # Exact independence of the two assigned rows. Separate the
            # case of repeated rows, then sum both conditional columns.
            prob=0.
            for i,j in product(range(n),repeat=2):
                prob+=np.minimum(m[i,0]*m[j,1],m[i,1]*m[j,0])
            eta=1/n+(1-1/n)*prob
            assert 0<v and eta<=2*a+1/n+(a/(n*(1-a)+a))**2+1e-12
        b=math.isqrt(n)
        diag=np.diag([1]*b+[0]*(n-b))
        k=diag+n**(-9)*p
        base=[np.eye(n)/math.sqrt(n),(n*p-np.eye(n))/math.sqrt(n*(n-1))]
        s=np.array([[np.vdot(v,k@w@k) for w in base] for v in base])
        lam,vec=np.linalg.eigh(s)
        phi=sum(abs(co)*f for co,f in zip(vec[:,-1],base))
        z=np.vdot(phi,k@phi@k)
        close(z,lam[-1])
        g=np.trace(np.linalg.matrix_power(phi@k@phi@k,2))/(z*z)
        assert abs(g-1/b)<10*n**(-6)/(b**3)
        true=k*(phi@k@phi)/z
        assert np.sum(abs(true-diag/b))<10*n**(-7)/(b*b)+1e-13
    print('QD27–29 paired and sparse models, six alphabet sizes')



def thin():
    for k in (3,4,6,12,20,48):
        D=2**(k*k)
        eps=F(1,k**5)
        gap=(1-eps)**2*F(D//2-1,D-1)
        assert 0<gap<F(1,2)
        t=sum((k+1-h)*(h*eps+F(2**h,D)) for h in range(1,k+1))
        assert 3*t<F(4,k*k)
    for k in (8,16):
        a=math.sqrt(5.)
        lam=1+a/k+k**-2
        x=np.array([[0.,1.],[1.,0.]])
        mats=[(np.eye(2)+x/k+s*np.diag([1.,-1.])/math.sqrt(k))/math.sqrt(lam)
              for s in [-1,1]]
        p=np.eye(2)+(a-1)/2*x
        p/=np.linalg.norm(p)
        close(sum(v@p@v for v in mats)/2,p)
        close(np.trace(np.linalg.matrix_power(p,4)),.9)
        rows=np.eye(2)[None,:,:]
        for j in range(1,k+1):
            rows=np.concatenate([rows@u for u in mats],axis=0)
            ps=rows@p@rows.transpose(0,2,1)@p
            z=np.trace(ps,axis1=1,axis2=2)
            gam=np.trace(ps@ps,axis1=1,axis2=2)/z**2
            close(z.mean(),1)
            close((z*np.sqrt(np.maximum(0,1-gam))).mean(),math.sqrt(.1)*
                  ((1-1/k-k**-2)/lam)**j,2.e-8)
    def exp_bounds(x):
        val=sum(x**j/math.factorial(j) for j in range(21))
        return val,val+x**21/math.factorial(21)/(1-x/22)
    lo=F(3236,1000)
    hi=F(3237,1000)
    assert (lo-1)**2<5<(hi-1)**2
    assert F(4472,1000)**2<20
    lower=1/(10*exp_bounds(hi/4)[1])-1/(F(4472,1000)*exp_bounds(lo)[0])
    assert lower>F(357,10000)
    print('QD30–35 sparse insert, two-state records, rational lower %.9g'%float(lower))


if __name__=='__main__':
    mart()
    exact()
    examples()
    thin()
    if '--lean' in sys.argv:
        lean()
    print('QD complete')
