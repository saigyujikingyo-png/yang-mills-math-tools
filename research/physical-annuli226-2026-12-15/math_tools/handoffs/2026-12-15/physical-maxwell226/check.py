"""Offline EXM checks. No Wilson samples, downloads or output files."""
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
    results = re.findall(r"'Maxwell226\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Maxwell226\.(\w+)' does not depend on any axioms", proc.stdout))
    expected = sorted(re.findall(r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert len(expected) == 57
    assert sorted(name for name, _ in results) == expected
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)
    print('Lean 4.32.0',len(results),'standard axiom checks')


def close(a, b, tol=2e-10):
    assert np.allclose(a, b, atol=tol, rtol=tol), (a, b)


def scalar_checks():
    # The product fractions in a cell are realized by literal nested intervals.
    count = 0
    for sign in [-1, 1]:
        for code in range(64):
            rows = [F(1)]
            for bit in [sign]+[1 if code >> i & 1 else -1 for i in range(6)]:
                new = []
                for p in rows:
                    left = p*(2+bit)/4
                    new.extend([left,p-left])
                    assert p/4 <= left <= 3*p/4
                    assert p >= F(1,4)**6
                    count += 1
                rows = new
            assert sum(rows)==1
    # Exact rational checks of the Green estimates on a mesh.
    n = 0
    for i in range(7,100):
        r=F(i,100)
        a=(1-r)**2/r
        for j in range(101):
            m=a*j/100
            Q=a-m
            if m>4 or Q>8:
                continue
            ratio=(Q+2)*(m/a)**2/((1+r)**2*(1-r*r))
            if r<=F(4,5):
                assert ratio <= 2
            else:
                assert ratio * Q <= F(41,80)
            assert a*(1+r)==(1-r)*(1/r-r)
            n+=1
    print("EXM12,18,19 rational cell splits",count,"Green pairs",n)


def shifts(p,i,step=1):
    return p[:i]+(p[i]+step,)+p[i+1:]


# Coordinates x,y,z,t in the checks. No coordinate is encoded modulo N
# until the actual Green kernel is evaluated.
origin = (0,0,0,0)
e0 = (origin,1)


def rim(point,a,b):
    return [(point,a),(shifts(point,a),b),(shifts(point,b),a),(point,b)]


def ball(depth):
    dist={e0:0}
    frontier=[e0]
    for j in range(depth):
        nxt=set()
        for p,a in frontier:
            for b in range(4):
                if a!=b:
                    for q in [p,shifts(p,b,-1)]:
                        nxt.update(rim(q,a,b))
        frontier=sorted(nxt-set(dist))
        dist.update((e,j+1) for e in frontier)
    return dist


def add(current,edge,x):
    current[edge]=current.get(edge,0)+x
    if current[edge]==0:
        del current[edge]


def rectangle_flux(i,p,a):
    return {q:v for q,v in zip(rim(shifts(p,0,i-1),0,a),[1,1,-1,-1])}


def shell_flux(s):
    v = {}
    for p,sign in [(origin,-1),(shifts(origin,1),1)]:
        for a in [1,2]:
            add(v,(shifts(p,a,-1),a),sign)
            add(v,(p,a),-sign)
    assert v[e0]==2 and sum(i*i for i in v.values())==10
    out={}
    for i in range(s+2):
        for (p,a),coeff in v.items():
            for edge,x in rectangle_flux(i,p,a).items():
                add(out,edge,coeff*x)
    return out


def cycles(edges):
    # Fundamental cycles from a forest. All lifts stay in an open chart.
    adj={}
    tree=set()
    for p,i in edges:
        q=shifts(p,i)
        adj.setdefault(p,[]).append((q,(p,i),1))
        adj.setdefault(q,[]).append((p,(p,i),-1))
    paths={}
    for start in sorted(adj):
        if start in paths:
            continue
        paths[start]={}
        queue=[start]
        for p in queue:
            for q,e,sign in sorted(adj[p]):
                if q not in paths:
                    paths[q]={**paths[p],e:sign}
                    tree.add(e)
                    queue.append(q)
    out=[]
    for p,i in sorted(edges-tree):
        row={**paths[p],(p,i):1}
        for e,a in paths[shifts(p,i)].items():
            add(row,e,-a)
        out.append(row)
    return out


def omega(n):
    return 4*np.sin(np.arange(n)*(np.pi/n))**2


def gram(currents,n):
    # Torus covariance of divergence-free contractible currents.
    w=omega(n)
    spec=w[:,None,None,None]+w[None,:,None,None]+w[None,None,:,None]+w[None,None,None,:]
    spec[0,0,0,0]=np.inf
    green=np.fft.ifftn(1/spec).real
    out=np.zeros((len(currents),)*2)
    for a in range(4):
        points=sorted({p for row in currents for p,i in row if i==a})
        if not points:
            continue
        mat=np.array([[row.get((p,a),0) for p in points] for row in currents],float)
        assert np.all(mat.sum(axis=1)==0)
        arr=np.array(points)
        diff=arr[:,None,:]-arr[None,:,:]
        out+=mat@green[tuple(diff.transpose(2,0,1))]@mat.T
    return out


def prefix_checks():
    tests=0
    low=math.inf
    dimensions=[]
    for d in [1,2,3,4]:
        n=2*(d+5)
        dist=ball(d+2)
        for mode in range(3):
            S={(p,i) for p,i in dist if p[3]==0 and
               (i==0 or (i in [1,2] and p[0]<0) or
                (i==1 and p[0]==0 and p[1]%2==0 and p!=origin
                 and (mode==2 or mode==1 and p<origin)))}
            assert e0 not in S
            past=cycles(S)
            Y=[shell_flux(s) for s in range(1,d+1)]
            for s,row in enumerate(Y,1):
                assert all(e in S or dist.get(e,d+3)>s for e in row)
                assert e0 not in row
                # Dropping both forward wires destroys this representation.
                assert (origin,0) in row
            X=rectangle_flux(0,origin,1)
            assert set(X)-S=={e0}
            V=gram([X]+Y+past,n)
            a=d+1
            Vc=V[:a,:a]-V[:a,a:]@np.linalg.solve(V[a:,a:],V[a:,:a])
            close(V[0,0],.5*(1-n**-4))
            assert 1/6<=Vc[0,0]<=.75
            for s in range(1,d+1):
                assert Vc[0,s]>.1 and Vc[s,s]<=10*(s+2)
                # Exact sign before deterministic microscopic balancing.
                cov=Vc[0,s]*math.sqrt(2/math.pi/V[0,0])/2
                assert cov**2/Vc[s,s] > 1.e-6/(s+2)
                low=min(low,Vc[0,s])
                tests+=1
            dimensions.append(len(past))
    print('EXM14–21 graph-ball predictions',tests,'cycle ranks',
          min(dimensions),max(dimensions),'minimum conditional covariance',round(low,8))


def fourier_checks():
    # Real (4,4,8,32)k shapes, all transverse frequencies. Invert x with
    # the t-averaged transfer; multiply by 2+Q for the row energy.
    cases=0
    energies=[]
    two_sided=[]
    groups=0
    for k in [2,3,4,6,8,10]:
        N=4*k
        y,z=omega(8*k)[:,None],omega(32*k)[None,:]
        Q=(y+z).ravel()[:,None]
        weight=np.broadcast_to(y,(8*k,32*k)).ravel()[:,None]
        w=omega(N)
        # Average m/(a+m) at fixed a by the periodic 1D Green formula.
        a=Q+w
        r=2/(2+a+np.sqrt(a*(a+4)))
        coeff=np.ones_like(a)
        idx=a>0
        coeff[idx]=1-np.sqrt(a[idx]/(a[idx]+4))*(1+r[idx]**N)/(1-r[idx]**N)
        coeff[~idx]=1-1/N
        direct=np.mean(w[None,:]/np.where(a[::71,:1]+w>0,a[::71,:1]+w,np.inf),axis=1)
        close(coeff[::71,0],direct)
        for d in [1,max(1,k//2),k]:
            for s in sorted(set([1,d])):
                v=(np.arange(N)<=s+1).astype(float)
                result=np.fft.ifft(coeff*np.fft.fft(v),axis=1).real
                tail=result[:,np.arange(-min(d+4,N-1),1)]
                energy=np.sum(np.mean((2+Q)*weight*tail**2,axis=0))
                assert energy<19/4
                energies.append(energy)
                cases+=1
                groups+=len(Q)
            if k>=4 and d<=k//2:
                r=d+2
                L=2*r+1+k//2
                if L>=N:
                    continue
                v=np.zeros(N)
                v[:r+1]=1
                v[r+1:2*r+2]=-1
                result=np.fft.ifft(coeff*np.fft.fft(v),axis=1).real
                idx=(np.arange(N)>0)&(np.arange(N)<=L)
                result[:,idx]=-np.sum(result[:,~idx],axis=1)[:,None]/L
                close(np.sum(result,axis=1),0)
                energy=np.sum(np.mean((2+Q)*weight*result**2,axis=0))
                assert energy<19/4
                two_sided.append(energy)
    print("EXM16–19 periodic correction",cases,"geometries",groups,
          "transverse frequencies, max energy",round(max(energies),8))
    print("EXM37–39 two-sided correction",len(two_sided),
          "geometries, max energy",round(max(two_sided),8))


def color(i,v):
    M=[0,2,3,1]
    c=M[i]
    for j,t in enumerate(v):
        if t%2:
            c^=i^j
    return c


def propagation():
    # Work directly with exact two-form coefficients. The linear conditional
    # six-face source differs from the face by the edge refresh projection.
    n,d=12,3
    dist=ball(d+2)
    frozen={(p,i) for p,i in dist if p[3]==0 and
            (i==0 or i in [1,2] and p[0]<0 or
             i==1 and p[0]==0 and p[1]%2==0 and p<origin)}
    pairs=[(i,j) for i in range(4) for j in range(i+1,4)]
    for p in np.ndindex((2,)*4):
        for i,j in pairs:
            assert len({color(a,v) for v,a in rim(p,i,j)})==4
    def D(a):
        return np.array([np.roll(a[j],-1,i)-a[j]-np.roll(a[i],-1,j)+a[i]
                         for i,j in pairs])
    def Dt(b):
        y=np.zeros((4,)+(n,)*4)
        for u,(i,j) in zip(b,pairs):
            y[j]+=np.roll(u,1,i)-u
            y[i]-=np.roll(u,1,j)-u
        return y
    active=np.ones((4,)+(n,)*4)
    for p,i in frozen:
        active[(i,)+p]=0
    clipped=np.zeros_like(active)
    for (p,i),j in dist.items():
        if j<=d:
            clipped[(i,)+p]=active[(i,)+p]
    X=np.zeros((6,)+(n,)*4)
    X[(0,-1,0,0,0)]=1
    edge=np.zeros_like(active)
    edge[(1,)+origin]=1
    close(np.sum(D(edge)**2),6)
    f=X-D(edge)/6
    close(Dt(f)[(1,)+origin],0)
    g=f.copy()
    errors=[]
    for j in range(1,d+4):
        f=f-D(active*Dt(f))/24
        g=g-D(clipped*Dt(g))/24
        errors.append(float(np.linalg.norm(f-g)))
    close(errors[:d],0)
    assert errors[d]>1e-6
    print('EXM11,21 propagation',d,'shared steps, following defect',round(errors[d],9))


def logdet(A):
    if not A.size:
        return 0.
    return 2*np.log(np.linalg.cholesky(A).diagonal()).sum()


def scalar_or_vector(n,vector):
    # (x,t) rectangle p..q with exposed shoulder pins, cyclic outside.
    size=n*n
    p,q=1,n-1
    h=n//3
    a,b=p+n//4,q-n//4
    assert p<a<b<q
    grid=np.arange(size).reshape(n,n)
    X,T=np.indices((n,n))
    T=np.minimum(T,n-T)
    out=(X<=p)|(X>=q)|(T>=h)
    grad=np.eye(size)
    D=[np.roll(grid,-1,j) for j in range(2)]
    Dx,Dt=[grad[x.ravel()]-grad for x in D]
    if vector:
        R=np.hstack((-Dt,Dx))
        # Dual graph columns have exactly two entries of opposite sign.
        close(np.sum(R,axis=0),0)
        close(np.sum(abs(R),axis=0),2)
        known=np.r_[grid[p:a,0],grid[b:q,0]]
        missing=grid[a:b,0]
        alloutside=np.concatenate([(out & np.roll(out,-1,j)).ravel() for j in range(2)])
        Rweight=np.ones(len(missing))
    else:
        R=np.vstack((Dx,Dt))
        known=np.r_[grid[p:a+1,0],grid[b:q+1,0]]
        missing=grid[a+1:b,0]
        alloutside=out.ravel()
        Rweight=None
    alloutside[known]=False
    outside=np.where(alloutside)[0]
    free=np.setdiff1d(np.arange(R.shape[1]),known)
    masks=[np.setdiff1d(free,gone) for gone in
           [missing,outside,np.empty(0,dtype=int),np.r_[missing,outside]]]
    signs=np.array([1,1,-1,-1])
    Lap=R.T@R
    walk=[]
    eig=[]
    for S in masks:
        L=R[:,S]@R[:,S].T if vector else Lap[np.ix_(S,S)]
        W=np.eye(len(L))-L/8
        assert W.min()>=0
        if vector:
            close(W.sum(axis=1),1)
        assert np.max(W.sum(axis=1))<=1+1e-13
        walk.append(W)
        eig.append(np.linalg.eigvalsh(L))
    # Compare Schur complements, direct covariance, spectral determinants
    # and loop coefficients for each mass.
    Ivals=[]
    reductions=[]
    def spectra(masses):
        values=[]
        for lam in eig:
            values.append(np.log(lam[None,:]+np.asarray(masses)[:,None]).sum(axis=1))
        return signs@np.array(values)/2
    for Q in ([.011,.23,1.,2.5,7.] if vector else [0.,.011,.23,1.,2.5,7.]):
        M=Lap+Q*np.eye(len(Lap))
        G=np.linalg.inv(M[np.ix_(free,free)])
        idx=np.searchsorted(free,missing)
        ext=np.searchsorted(free,outside)
        Gj=G[np.ix_(idx,idx)]
        c=G[np.ix_(idx,ext)]
        Gj_o=Gj-c@np.linalg.solve(G[np.ix_(ext,ext)],c.T)
        I=(logdet(Gj)-logdet(Gj_o))/2
        Ih=I
        if vector:
            w=Rweight
            budget=math.log((w@Gj@w)/(w@Gj_o@w))/2
            def condition_total(C):
                return (C-np.outer(C@w,C@w)/(w@C@w))[:-1,:-1]
            Ih=(logdet(condition_total(Gj))-logdet(condition_total(Gj_o)))/2
            close(I,Ih+budget)
            assert -1e-9<=Ih<=I+1.e-9
            reductions.append(budget)
        close(I,spectra([Q])[0],1.e-8)
        direct=[]
        for s,S in enumerate(masks):
            ld=logdet(M[np.ix_(S,S)])
            direct.append(ld)
            if vector:
                dual=np.log(Q+eig[s]).sum()+(len(S)-size)*math.log(Q)
                close(ld,dual,1.e-8)
        close(signs@direct,2*I,1.e-8)
        Ivals.append(I)
    # Same ordered powers, short loops cannot reach both cuts.
    lam=[1-e/8 for e in eig]
    trace_delta=np.array([
        sum(s*np.sum(x**l) for x,s in zip(lam,signs)) for l in range(1,241)])
    early=min(n//4,h)
    close(trace_delta[:early-1],0)
    close(Ivals[-1],-.5*np.dot(trace_delta/(np.arange(240)+1),
                          (8/15)**(np.arange(240)+1)),1.e-8)
    for l in (1,2,3,4,8,16):
        direct=[np.trace(np.linalg.matrix_power(W,l)) for W in walk]
        close(trace_delta[l-1],signs@direct)
    if vector:
        # Omitting the variable holding probabilities breaks the identity.
        incorrect=[]
        for W in walk:
            M=W.copy()
            np.fill_diagonal(M,.5)
            incorrect.append(logdet(np.eye(len(M))*1.125-M))
        assert abs(Ivals[2]-.5*(signs@incorrect))>1e-7
    return len(Ivals),max(reductions or [0]),spectra


def deterministic_paths():
    # Every forward/reversed increment identity in (EXM32), variable holding.
    n=9
    g=np.sin(2*np.pi*np.arange(n)/n)
    P=np.eye(n)
    for i in range(n-1):
        v=np.eye(n)[i]-np.eye(n)[i+1]
        P-=np.outer(v,v)/8
    rng=np.random.default_rng(226)
    PG=P@g
    h=g-PG
    count=0
    for i in range(n):
        for rep in range(32):
            A=B=0.
            p=i
            for _ in range(32):
                q=rng.choice(n,p=P[p])
                A+=g[q]-PG[p]
                B+=g[p]-PG[q]
                assert abs(2*(g[q]-g[i])-(A-B+h[q]-h[i]))<1.e-12
                p=q
                count+=1
    print('EXM32 path identities',count)


def joint_shell():
    count=0
    budgets=[]
    totals=[]
    modes=0
    for n in (8,10,12,14,16):
        c,_,scalar=scalar_or_vector(n,False)
        v,r,vector=scalar_or_vector(n,True)
        count+=c+v
        budgets.append(r)
        Q=(omega(2*n)[:,None]+omega(8*n)[None,:]).ravel()[1:]
        result=3*(2*scalar([0.])[0]+sum(np.sum(scalar(u)+vector(u))
                         for u in np.array_split(Q,16)))
        assert result>0
        totals.append(round(result,6))
        modes+=len(Q)
    print("EXM25–30 conditional determinant checks",count,
          "max information paid for sum",round(max(budgets),8))
    print("EXM34",modes,"transverse frequencies, three-color finite bounds",totals)


def complete_prefix():
    # Periodic y,z shoulders on both sides. The cycle space of the observed
    # graph must also annihilate the four constant edge fields.
    low=math.inf
    regressions=0
    ncase=0
    for m,d in [(4,1),(4,2),(6,2),(6,3)]:
        r=d+2
        L=2*r+5
        nx=2*L+6
        nt=nx
        shape=(nx,m,m,nt)
        def wrap(p):
            return tuple(a%n for a,n in zip(p,shape))
        points=[(x%nx,y,z,0) for x in range(-3,L+3)
                for y in range(m) for z in range(m)]
        node={p:i for i,p in enumerate(points)}
        S=[]
        for p in points:
            x,y,z,_=p
            if x!=L+2:
                S.append((p,0))
            if x>=L:
                S.extend([(p,1),(p,2)])
            if x==0 and y%2==0 and (y,z)!=(0,0):
                S.append((p,1))
        V=np.zeros((len(S),len(points)+4))
        for j,(p,i) in enumerate(S):
            V[j,node[p]]=-1
            V[j,node[wrap(shifts(p,i))]]=1
            V[j,len(points)+i]=1
        U,lam,_=np.linalg.svd(V,full_matrices=True)
        cycles0=U[:,np.count_nonzero(lam>1.e-8):].T
        close(cycles0@V,0)
        y1=shell_flux(d+1)
        Y={}
        for (p,i),a in y1.items():
            add(Y,(wrap(p),i),a)
            add(Y,(wrap(shifts(p,0,r+1)),i),-a)
        X={(wrap(p),i):a for (p,i),a in rectangle_flux(0,origin,1).items()}
        assert all(e in S or e[0][0]>=r for e in Y)
        edges=sorted(set(S)|set(X)|set(Y))
        index={e:j for j,e in enumerate(edges)}
        coeff=np.zeros((len(cycles0)+2,len(edges)))
        coeff[2:,[index[e] for e in S]]=cycles0
        for h,row in enumerate([X,Y]):
            for e,a in row.items():
                coeff[h,index[e]]=a
        spec=sum(omega(n).reshape((1,)*j+(n,)+(1,)*(3-j))
                 for j,n in enumerate(shape))
        spec[0,0,0,0]=np.inf
        kernel=np.fft.ifftn(1/spec).real
        G=np.zeros((len(coeff),len(coeff)))
        for j in range(3):
            rows=[index[e] for e in edges if e[1]==j]
            A=coeff[:,rows]
            close(A.sum(axis=1),0)
            p=np.array([edges[i][0] for i in rows])
            K=kernel[tuple((p[:,None,:]-p[None,:,:]).transpose(2,0,1))]
            G+=A@K@A.T
        cov=G[:2,:2]-G[:2,2:]@np.linalg.solve(G[2:,2:],G[2:,:2])
        assert cov[0,1]>.1 and cov[1,1]<=20*(r+1)
        low=min(low,cov[0,1])
        alpha=cov[0,1]/math.sqrt(cov[1,1])
        assert alpha>0 and alpha**2+1/6<=G[0,0]
        # A set of fixed mixtures with bounded shift witnesses. The
        # actual kernel proof allows arbitrary shifts outside that event.
        for u in range(1,25):
            shifts0=np.array([-.75,u/24-.5,.8,2*u])
            grid=np.linspace(-1.,1.,41)
            means=alpha*grid[:,None]+shifts0
            deriv=alpha*math.sqrt(3/math.pi)*np.exp(-3*means**2).mean(axis=1)
            assert deriv.min()>=alpha*math.sqrt(3/math.pi)*math.exp(-12)/2
            regressions+=len(grid)
        ncase+=1
    print("EXM37–41 full-shoulder torus",ncase,"minimum covariance",round(low,8),
          "mixture slopes",regressions)


def gaussian_ratio():
    count=0
    for a in range(41):
        r=F(a,41)
        assert (1+r)*(1-r)==1-r*r
        for m in range(-5,6):
            for n in range(-5,6):
                pair=(m*m+2*r*m*n+n*n)/2
                diff=pair-F(m*m+n*n,2)
                assert diff==r*(F((m+n)**2,2)-F((m-n)**2,2))/2
                count+=1
    print("EXM35 exact canonical-pair identities",count)


if __name__=='__main__':
    if sys.argv[1:] not in ([],['--lean']):
        raise SystemExit("usage: python3 -IB check.py [--lean]")
    scalar_checks()
    prefix_checks()
    fourier_checks()
    propagation()
    joint_shell()
    deterministic_paths()
    gaussian_ratio()
    complete_prefix()
    if '--lean' in sys.argv:
        lean()
