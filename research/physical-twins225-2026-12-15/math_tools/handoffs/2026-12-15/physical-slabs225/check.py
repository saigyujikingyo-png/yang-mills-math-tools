"""Deterministic local algebra checks for ELS. No random Wilson samples."""
from pathlib import Path
from itertools import product
from math import comb
from fractions import Fraction as F
import re
import subprocess
import os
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
    results = re.findall(r"'Slabs225\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, '') for name in re.findall(
        r"'Slabs225\.(\w+)' does not depend on any axioms", proc.stdout))
    expected = sorted(re.findall(r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE))
    assert len(expected) == 46
    assert sorted(name for name, _ in results) == expected
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)
    print('Lean 4.32.0',len(results),'standard axiom checks')


def close(a,b,tol=2e-11):
    assert np.allclose(a,b,atol=tol,rtol=tol), (a,b)


def mq(a,b):
    x,y,z,w=a
    v,i,j,k=b
    return (x*v-y*i-z*j-w*k,x*i+y*v+z*k-w*j,
            x*j+z*v+w*i-y*k,x*k+w*v+y*j-z*i)


def inv(a):
    return (a[0],-a[1],-a[2],-a[3])


def conjugate(a,b):
    return mq(mq(a,b),inv(a))


def trace_probe(L,P,H,Q):
    x,y=conjugate(L,P),conjugate(H,Q)
    sign=lambda a: int(a>0)-int(a<0)
    return sign(x[0])*sign(y[0])*(mq(x,inv(y))[0]-x[0]*y[0])


def cube_checks():
    # Noncommuting unit rational quaternions.
    basis=[(F(1),F(0),F(0),F(0)), (F(1,2),)*4,
           (F(3,5),F(0),F(4,5),F(0)), (F(1,3),F(2,3),F(0),F(-2,3))]
    basis += [inv(b) for b in basis[1:]]
    one=basis[0]
    for b in basis:
        assert mq(b,inv(b))==one
    cyclic=[(0,1,2),(1,0,2),(1,2,0),(2,1,0),(2,0,1),(0,2,1)]
    rng=np.random.default_rng(225)
    count=0
    for rep in range(96):
        U={(v,j):basis[rng.integers(len(basis))] for v in range(8)
           for j in range(3) if not (v>>j)&1}
        def path(v,axes):
            q=one
            for j in axes:
                q=mq(q,U[v,j])
                v ^= 1<<j
            return q
        T=one
        for a,b in zip(cyclic,cyclic[1:]+cyclic[:1]):
            ratio=mq(path(0,a),inv(path(0,b)))
            length=int(a[0]==b[0])
            v=0 if not length else 1<<a[0]
            P=mq(path(v,a[length:length+2]),inv(path(v,b[length:length+2])))
            assert ratio==conjugate(path(0,a[:length]),P)
            T=mq(T,ratio)
            count+=1
        assert T==one
    invariants=0
    for i in range(100):
        L,P,H,Q,g,j,k=[basis[rng.integers(len(basis))] for t in range(7)]
        val=trace_probe(L,P,H,Q)
        for signs in product((-1,1),repeat=4):
            moved=(mq(g,mq(L,inv(j))),conjugate(j,P),
                   mq(g,mq(H,inv(k))),conjugate(k,Q))
            args=[tuple(s*y for y in b) for s,b in zip(signs,moved)]
            assert trace_probe(*args)==val
            invariants+=1
    print('ELS7,19 six-face quotients and point/center invariance',count,invariants)


def oriented_poly():
    def line(n,f):
        return sum(f(i) for i in range(n)) if n>=0 else -sum(f(i) for i in range(n,0))
    def W(y,z,j,k,p,q):
        A=line(y,lambda t: (t+3)**j*(-2)**k)
        A+=line(z,lambda t: (y+3)**j*(t-2)**k)
        return A*(y+1)**p*(z-3)**q
    n=0
    for j,k,p,q in product(range(4),repeat=4):
        D=j+k+p+q+2
        for h,Y,Z in product([1,3,7],[-12,-4,0,3],[-5,0,3]):
            v=sum((-1)**i*comb(D,i)*W(Y+i*h,Z,j,k,p,q) for i in range(D+1))
            assert v==0
            n+=1
    print('ELS19 signed path moments',n)


def expq(x):
    r=np.linalg.norm(x,axis=-1,keepdims=True)
    return np.concatenate((np.cos(r),np.sinc(r/np.pi)*x),axis=-1)


def vecmul(x,y):
    v,w=x[...,1:],y[...,1:]
    a,b=x[...,:1],y[...,:1]
    return np.concatenate((a*b-(v*w).sum(axis=-1,keepdims=True),a*w+b*v+np.cross(v,w)),axis=-1)


def bar(x):
    return x*np.array([1.,-1.,-1.,-1.])


def adj(q,u):
    w=np.concatenate([np.zeros_like(u[...,:1]),u],axis=-1)
    return vecmul(vecmul(q,w),bar(q))[...,1:]


def moving_frame():
    # A 2^4 open box with the finite pseudoinverse. This tests the derivative
    # algebra, not decay for the infinite-grid inverse in the argument.
    E=[(v,v+2**i) for v in range(16) for i in range(4) if not(v>>i)&1]
    pairs={e:i for i,e in enumerate(E)}
    src,dst=np.array(E).T
    D=np.eye(16)[dst]-np.eye(16)[src]
    P=np.linalg.pinv(D)
    tree=[(v-(1<<(v.bit_length()-1)),v) for v in range(1,16)]
    # Assemble a batch of gauge frames, recomputing them after perturbations.
    def frame(U,lmb):
        g=np.zeros((len(U),16,4));g[:,0,0]=1
        for u,v in tree:
            g[:,v]=vecmul(g[:,u],U[:,pairs[u,v]])
        gauged=vecmul(vecmul(g[:,src],U),bar(g[:,dst]))
        a=gauged[...,1:]/lmb
        theta=P@a
        return vecmul(expq(lmb*theta),g)
    G=np.random.default_rng(177)
    A=G.normal(size=(len(E),3))/2
    b=G.normal(size=(len(E),3))
    eye=np.eye(3)
    ds=[]
    count=0
    for lmb in [1/16,1/32,1/64,1/128]:
        U=expq(lmb*A)
        g=frame(U[None],lmb)[0]
        basis=adj(bar(g[src])[:,None,:],eye[None])
        # Frozen directions on each edge, finite difference for div V.
        idx=np.repeat(np.arange(len(E)),3)
        u=basis.reshape(-1,3)
        edges=np.arange(len(idx))
        def displaced(dt):
            out=np.broadcast_to(U,(len(idx),)+U.shape).copy()
            out[edges,idx]=vecmul(expq(dt*lmb*u),U[idx])
            g2=frame(out,lmb)
            V=adj(bar(g2[edges,src[idx]]),b[idx])
            return np.sum(V*u,axis=1)
        small=2e-5
        each=(displaced(small)-displaced(-small))/(2*small)
        ds.append(np.linalg.norm(each))
        count+=len(each)
        # Exact first derivative of the Wilson action in a field-dependent frame.
        dg=adj(bar(g[src]),b)
        U0=vecmul(vecmul(g[src],U),bar(g[dst]))
        loops=[]
        for x in range(16):
            for j in range(4):
                for k in range(j+1,4):
                    if x&(1<<j) or x&(1<<k):
                        continue
                    y=x+(1<<j);z=x+(1<<k);w=x+(1<<j)+(1<<k)
                    loops.append([pairs[x,y],pairs[y,w],pairs[z,w],pairs[x,z]])
        loops=np.array(loops)
        def monodromy(L):
            a=L[loops[:,0]]
            for j in range(1,4):
                c=L[loops[:,j]]
                a=vecmul(a,c if j==1 else bar(c))
            return a
        def action(dt):
            p=monodromy(vecmul(expq(dt*lmb*dg),U))
            return .5*np.sum((p-np.array([1.,0,0,0]))**2,axis=1)/lmb**2
        direct=(action(small)-action(-small))/(2*small)
        x,y,z,w=loops.T
        m=vecmul(U0[x],U0[y])
        n=vecmul(m,bar(U0[z]))
        L=b[x]+adj(U0[x],b[y])-adj(n,b[z])-adj(monodromy(U0),b[w])
        check=np.sum(L*monodromy(U0)[:,1:]/lmb,axis=1)
        close(direct,check,6e-8)
        count+=len(loops)
    # Cancelling the O(lambda) part is essential. Without it the ratios
    # would approach 2.
    assert min(ds)>1e-6 and all(3.5<a/b<4.5 for a,b in zip(ds,ds[1:])),ds
    print('ELS12–17 score and moving-frame derivatives',count,'norm ratios',
          *(f'{a/b:.5f}' for a,b in zip(ds,ds[1:])))


def projector():
    # Verify the y,z multiplier directly on a 4-D torus.
    n=6
    axes=list(range(4))
    faces=list((i,j) for i in axes for j in axes if i<j)
    count=0
    for q in product(range(n),repeat=4):
        if not sum(q):
            continue
        g=np.exp(2j*np.pi*np.asarray(q)/n)-1
        den=np.vdot(g,g).real
        d=np.zeros((6,4),complex)
        for row,(i,j) in enumerate(faces):
            d[row,j]=g[i]
            d[row,i]=-g[j]
        proj=d@d.conj().T/den
        close(proj@proj,proj)
        close(d@g,0.)
        close(proj[5,5],np.vdot(g[2:],g[2:]).real/den)
        close(proj.trace(),3.)
        count+=1
    print('ELS5,20 Fourier fibers',count)


def gaussian():
    # Periodic comparison kernel with the harmonic mode removed.
    # Keep the squared fields at each time separate until the last step.
    n=48
    p=2*np.pi*np.fft.fftfreq(n)
    w=4*np.sin(p/2)**2
    m=(w[:,None]+w[None,:])
    r=np.arange(n)-n//2
    N=0
    for h in [2,4,6,8]:
        coarse=(r[:,None]**2+r[None,:]**2)/(h*.55)**2
        f=np.maximum(1-coarse,0.)**3
        f=f-2*np.roll(f,h,axis=0)+np.roll(f,2*h,axis=0)
        assert abs(f.sum())<1e-10
        Fhat=abs(np.fft.fftn(f))**2
        # A separate inverse in the plane of separation.
        spec=np.empty_like(m)
        for i in range(n):
            den=m[i,:,None,None]+m[None]
            quot=np.divide(m[None],den,out=np.zeros_like(den),where=den>0)
            spec[i]=np.mean(quot*Fhat[None],axis=(1,2))
        cov=np.fft.ifftn(spec).real
        t=np.arange(h)
        tt=t[:,None]-t[None,:]
        c=cov[0,tt];d=cov[h,tt]
        assert d.min()>0
        mat=np.block([[c,d],[d.T,c]])
        eig=np.linalg.eigvalsh(mat)
        assert eig.min()>-1e-10
        var=6*np.mean(c**2)
        cross=6*np.mean(d**2)
        assert 0<cross<var
        # Compare direct Wick sums with the diagonalized quadratic form.
        eig=np.linalg.eigvalsh(c)/h
        close(6*np.sum(eig**2),var)
        k4=48*3*np.sum(eig**4)+3*var**2
        assert k4<=15*var**2+1e-10
        coeff=Fhat*m
        z=0.
        for i in range(n):
            den=m[i,:,None,None]+m[None]
            term=np.divide(coeff[None],den,out=np.zeros_like(den),where=den>0)
            z+=np.mean(term)*np.cos(h*p[i])/n
        close(z,cov[h,0])
        N+=c.size+d.size
    print('ELS20–21 periodic same- and different-wall comparisons',N)


def contours():
    # Boundary replicas fixed. All interior swap masks on rectangles.
    count=0
    largest=0
    for n,w in [(2,2),(3,3),(4,4),(5,3)]:
        for bits in product([0,1],repeat=(n-1)*w):
            grid=[[0]*w]+[bits[i*w:(i+1)*w] for i in range(n-1)]+[[1]*w]
            edges=[]
            for i in range(n):
                for j in range(w):
                    if grid[i][j]!=grid[i+1][j]:
                        edges.append(((i,j-1),(i,j)))
            for i in range(1,n):
                for j in range(w-1):
                    if grid[i][j]!=grid[i][j+1]:
                        edges.append(((i-1,j),(i,j)))
            graph={}
            for a,b in edges:
                graph.setdefault(a,[]).append(b)
                graph.setdefault(b,[]).append(a)
            start={v for v in graph if v[1]==-1}
            end={v for v in graph if v[1]==w-1}
            assert len(start)%2==len(end)%2==1
            assert all(len(neighbors)%2==0 for v,neighbors in graph.items()
                       if v not in start|end)
            queue=list(start)
            distance={x:0 for x in start}
            for v in queue:
                for u in graph[v]:
                    if u not in distance:
                        distance[u]=distance[v]+1
                        queue.append(u)
            length=min(distance[x] for x in end if x in distance)
            assert length>=w
            largest=max(largest,length)
            count+=1
    print('ELS26 dual top-bottom paths',count,'longest shortest path',largest)


def corruption():
    # Exact low-dimensional labels and adaptive coordinate corruption.
    vals=(-1,0,1)
    count=0
    for a,b,c,d,p,q,r,s in product(vals,repeat=8):
        old=(a-b)*(c-d)
        new=(p-q)*(r-s)
        changed=(a!=p)+(b!=q)+(d!=r)+(c!=s)
        assert abs(old+new)<=8*changed
        count+=1
    # A parity test must keep the coordinates of each vector together.
    # Both unordered singleton reports are identical, but independently
    # swapping just the second coordinate erases the positive margin.
    X=np.array([[-1,-1],[1,1]])
    Y=np.array([[-1,-1],[1,1]])
    Z=Y.copy();Z[:,1]=Z[::-1,1]
    assert np.array_equal(np.sort(Z,axis=0),np.sort(Y,axis=0))
    assert (X[1]-X[0])@(Y[1]-Y[0])==8 and (X[1]-X[0])@(Z[1]-Z[0])==0
    print('ELS23–26 altered singleton pairs',count,'ungrouped margin 8 -> 0')


def exponents():
    n=0
    for den in range(7,100):
        for num in range(1,den//6+1):
            a=F(num,den)
            if not F(1,8)<a<F(1,6):
                continue
            e=(1/(6*a)-1)/2
            g=(1/(2*a*(1+e))-3)/2
            assert min(e,g)>0 and (3+g)*(1+e)*a<F(1,2)
            assert (3+4*e)*a<F(3,2)
            # The high order cutoffs can be fixed before h,k,beta.
            m=int(120*(1+e)/e)+1
            D=2*m+4
            assert (e/3)*m>30*(1+e) and (e/3)*D>50*(1+e)
            n+=1
    for h,R,k,L in product([3,7,13],[17,23],[201,603],[2,5]):
        W=F(k,h)
        M=F(R,h)**2*L
        d=F(k,R)**2/M
        assert W*d*L==F(k**3*h,R**4)
    print('ELS1–3,26 exact exponents',n,'density checks',24)


def rank_checks():
    # Exact fourth-trace identity on squared rational tables including zeros.
    count=0
    for dims in [(2,2),(2,3)]:
        n,m=dims
        for data in product(range(3),repeat=n*m):
            if not sum(data):
                continue
            L=np.array(data,dtype=np.int64).reshape(dims)
            P=L*L
            total=int(P.sum())
            gram=L@L.T
            trace=int(np.trace(gram@gram))
            direct=0
            bad=0
            for i,j,u,v in product(range(n),range(n),range(m),range(m)):
                direct+=int(L[i,u]*L[j,v]*L[i,v]*L[j,u])
                if (i-j)*(u-v)<=0:
                    bad+=int(P[i,u]*P[j,v])
            assert direct==trace
            assert trace**2<=4*bad*total**2
            count+=1
    print('ELS27,30 exact affinity tables',count)

    # Positive ordinary-rank, complex low-amplitude rank and PSD factorizations.
    rng=np.random.default_rng(257)
    def cmat(*shape):
        return rng.normal(size=shape)+1j*rng.normal(size=shape)
    count=0
    for n in [7,11,14]:
        for r in [1,2,4]:
            for t in range(20):
                P=np.eye(n)+rng.uniform(size=(n,n))*(.001+.03*t)/n
                P=P/P.sum()
                L=np.sqrt(P)
                op=np.linalg.svd(L,compute_uv=False)[0]
                def test(Q):
                    Q=Q/Q.sum()
                    aff=np.sum(np.sqrt(Q*P))
                    assert np.minimum(Q,P).sum()<=aff+2e-12
                    assert aff<=np.sqrt(r)*op+2e-12
                    return Q
                Y=rng.uniform(size=(n,r))@rng.uniform(size=(r,n))
                test(Y)
                test(abs(cmat(n,r)@cmat(r,n))**2)
                C=cmat(n,r,r);D=cmat(n,r,r)
                B=C@C.conj().transpose(0,2,1)
                H=D@D.conj().transpose(0,2,1)
                table=np.einsum('ijk,lkj->il',B,H).real
                assert table.min()>0
                test(table)
                # A positive table made using a signed factorization.
                a,b=rng.normal(size=(n,r)),rng.normal(size=(n,r))
                a[:,0]=b[:,0]=1.
                raw=a@b.T
                q=test(raw+max(0.,1-raw.min()))
                row,col=q.sum(axis=1),q.sum(axis=0)
                N=q/np.sqrt(row[:,None]*col[None,:])
                U,s,V=np.linalg.svd(N,full_matrices=False)
                assert s[0]<=1+1e-12 and max(s[r:])<1e-10
                A=(U**2)@s;T=(V.T**2)@s
                left=(row*A)**.25
                right=(col*T)**.25
                assert np.all(np.sqrt(q)<=left[:,None]*right[None,:]+1e-12)
                assert np.linalg.norm(left)*np.linalg.norm(right)<=np.sqrt(r)+1e-12
                count+=4
    print('ELS28 distinct low-rank models',count)


if __name__=='__main__':
    if sys.argv[1:] not in ([],['--lean']):
        raise SystemExit('usage: python3 -IB check.py [--lean]')
    cube_checks()
    oriented_poly()
    moving_frame()
    projector()
    gaussian()
    contours()
    corruption()
    exponents()
    rank_checks()
    if '--lean' in sys.argv:
        lean()
