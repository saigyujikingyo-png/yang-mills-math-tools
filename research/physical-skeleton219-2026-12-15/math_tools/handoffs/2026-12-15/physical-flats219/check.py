"""EXS. Reproducible finite checks; no Wilson sampling or external I/O."""
from argparse import ArgumentParser
from itertools import product, combinations
from math import log, log1p, cos, sin, pi, sqrt, exp, asinh, comb
from pathlib import Path
import os
import re
import subprocess

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

rng = np.random.default_rng(219269)
one = np.array([1., 0., 0., 0.])


def err(a, b, tol=1.e-10):
    r = np.max(np.abs(np.asarray(a)-b))
    assert r < tol, r
    return r


def norm(x):
    return np.sqrt((x*x).sum(axis=-1))


def unit(x):
    return x / norm(x)[..., None]


def qrand(*shape):
    return unit(rng.normal(size=shape+(4,)))


def mul(a, b):
    ar, br, av, bv = a[..., :1], b[..., :1], a[..., 1:], b[..., 1:]
    return np.concatenate([ar*br-(av*bv).sum(axis=-1, keepdims=True),
                           ar*bv+br*av+np.cross(av, bv)], axis=-1)


def inv(a):
    return a*np.array([1., -1., -1., -1.])


def field(a, axis=None):
    x = np.asarray(a)[..., None]
    if axis is None:
        axis = np.array([1., 0., 0.])
    return np.concatenate([np.cos(x), np.sin(x)*axis], axis=-1)


def distance(a, b):
    return norm(a-b)


def lift(u, g, axis):
    return mul(mul(g, u), inv(np.roll(g, -1, axis)))


def q8():
    # Exact signed basis product. Tree links and two non-tree chords.
    q = np.concatenate([np.eye(4), -np.eye(4)])
    rows = (q[:, None, :], q[None, :, :])
    m = mul(*rows)
    z = m.argmax(axis=-1)
    z = np.where(m.max(axis=-1) == 0., m.argmin(axis=-1)+4, z)
    assert np.array_equal(q[z], m)
    sizes = {2: 0, 4: 0, 8: 0}
    for a, b, c, d in product(range(8), repeat=4):
        solutions = [i for i in range(8) if z[a,i] == z[i,c] and z[b,i] == z[i,d]]
        if not solutions:
            continue
        fix = [i for i in range(8) if z[a,i] == z[i,a] and z[b,i] == z[i,b]]
        assert sorted(z[fix, solutions[0]]) == solutions
        sizes[len(fix)] += 1
    n = 0
    for a, b, h, w in product(range(8), repeat=4):
        s = [i for i in range(8) if z[a,i] == z[h,b]][0]
        t = [i for i in range(8) if z[a,i] == z[w,b]][0]
        iv = [0, 5, 6, 7, 4, 1, 2, 3]
        assert z[a,z[s,iv[t]]] == z[z[h,iv[w]],a]
        n += 1
    print("Q8 intertwiners by stabilizer size", sizes, "relative transports", n)


def profiles():
    vals = []
    for R in (2, 4, 8, 16, 32, 64, 128, 256, 512):
        v = np.arange(-R, R+1)
        f = 1.-np.log1p(np.maximum(abs(v[:, None]),abs(v[None,:])))/log1p(R)
        e = sum((np.diff(f,axis=i)**2).sum() for i in (0,1))
        r = np.arange(R)
        shape = ((8*r+4)*(np.log1p(1/(1+r))/log1p(R))**2).sum()
        err(e,shape)
        assert 2.5 < e*log1p(R) < 8.
        vals.append(e*log1p(R))
    print("square shells, log(R+1) times cost", len(vals), "%.9g"%vals[-1])


def norm_routes(u, axis, steps):
    v = np.take(u[...,axis,:], 0, axis=axis)
    for j in range(1,steps):
        v = mul(v, np.take(u[...,axis,:], j, axis=axis))
    return v


def face_data(u):
    a = {}
    for i,j in combinations(range(4),2):
        x, y = u[...,i,:], u[...,j,:]
        p = mul(x,np.roll(y,-1,i))
        q = mul(y,np.roll(x,-1,j))
        a[i,j] = .5*norm(p-q)**2
    return a


def lattice():
    edges = 0
    checked = []
    for k in (1,2):
        L, n, ny, nz = 4*k, 2*k, 8*k, 32*k
        shape = (L,L,ny,nz)
        y,z = np.indices((ny,nz))
        R = 3*k
        f = np.zeros((ny,nz))
        for x in (6*k, 19*k):
            d = np.maximum(np.abs(y-4*k),np.abs(z-x))
            f += np.maximum(1.-np.log1p(d)/log1p(R),0)
        for axis,h in ((0,L),(1,n)):
            u = np.broadcast_to(one,shape+(4,4)).copy()
            a = field(pi*f/h)
            if axis == 0:
                u[...,axis,:] = a
            else:
                u[:,:n,:,:,axis,:] = a
            g = qrand(*shape)
            if axis == 0:
                g[0] = one
            else:
                g[:,0] = g[:,n] = one
            for j in range(4):
                u[...,j,:] = lift(u[...,j,:], g, j)
            if axis == 0:
                checked.append(err(u[0,:n,:,:,1:,:], one))
            else:
                for j in (0,2,3):
                    checked.append(err(u[:,[0,n],:,:,j,:], one))
            pp=norm_routes(u,axis,h)
            checked.append(err(pp,field(pi*f)))
            vs=face_data(u)
            pred = L*h*sum((2*np.sin(.5*pi*(f-np.roll(f,-1,j))/h)**2).sum()
                           for j in (0,1))
            checked.append(err(sum(v.sum() for v in vs.values()),pred))
            for (i,j),v in vs.items():
                if i != axis or j not in (2,3):
                    checked.append(err(v,0))
            edges += 6*np.prod(shape)
    print("hypercubic signed bumps", edges, "plaquettes, max %.4g" % max(checked))


def transport():
    r = []
    z = 0
    for h in (1,2,3,7,16):
        u = qrand(101, h+1)
        a = mul(inv(u[:,0]),u[:,-1])
        theta = np.arctan2(norm(a[:,1:]),a[:,0])
        unit_axis = unit(a[:,1:])
        path = mul(u[:,0,None],field(theta[:,None]*np.arange(h+1)/h,unit_axis[:,None]))
        energy = .5*(norm(np.diff(path,axis=1))**2).sum(axis=1)
        r.append(err(energy,h*(1.-np.cos(theta/h))))
        assert (energy+.0000001 >= .5*norm(u[:,0]-u[:,-1])**2/h).all()
        assert (energy <= .5*(norm(np.diff(u,axis=1))**2).sum(axis=1)+1.e-11).all()
        for _ in range(h):
            a,b,p,q,s,t = qrand(6,101)
            c = mul(p,inv(s))
            d = mul(q,inv(t))
            v = distance(a,mul(mul(p,b),inv(q)))
            w = distance(a,mul(mul(s,b),inv(t)))
            assert (distance(mul(c,a),mul(a,d)) <= v+w+1.e-12).all()
            assert (abs(distance(p,s)-distance(q,t)) <= v+w+1.e-12).all()
            z += len(a)
    print("geodesics",505,"relative comparisons",z,"max %.3g"%max(r))


def scalar_boxes():
    n = 0
    hi=0.
    for k in (2,3,4,7,16,32,64,128):
        # Orthonormal cosine basis, free boundary.
        j=np.arange(k)
        u=np.sqrt(2/k)*np.cos(pi*(j[:,None]+.5)*j/k)
        u[:,0] /= sqrt(2)
        err(u.T @ u,np.eye(k))
        x=4*np.sin(pi*j/(2*k))**2
        d=np.diff(u,axis=0)
        err(d.T@d,np.diag(x))
        l=x[:,None]+x[None,:]
        l[0,0]=np.inf
        for i in (0,k//2,k-1):
            modes = u[i,:,None]*u[i,None,:]
            coeff = modes/l
            f = u@coeff@u.T
            en=sum((np.diff(f,axis=t)**2).sum() for t in (0,1))
            err(en,f[i,i]-f.mean())
            assert en < 4*log1p(k)
            hi=max(hi,en/log1p(k))
            n += k*k
    print("free-box cosine modes",n,"max scaled point resistance %.5g"%hi)


def adjoints():
    emax=0.
    small=[]
    for m in (4,5,6):
        n=m*m
        i=np.arange(n).reshape(m,m)
        links=qrand(m,m,2)
        for t in (.05,.15,.3):
            A=unit(one+links*t)
            E=np.zeros((2*n*3,n*3))
            for d in (0,1):
                target=np.roll(i,-1,d)
                for y,z in product(range(m),repeat=2):
                    u=A[y,z,d]
                    R=mul(mul(u,np.eye(4)[1:]),inv(u))[:,1:].T
                    a,b=3*i[y,z],3*target[y,z]
                    v=3*n*d+a
                    E[v:v+3,a:a+3]=np.eye(3)
                    E[v:v+3,b:b+3]=-R
            small.append(np.linalg.eigvalsh(E.T@E)[0])
            assert small[-1] > 0
            g=qrand(m,m)
            u=0.
            for d in (0,1):
                a=mul(g,A[...,d,:])
                b=mul(A[...,d,:],np.roll(g,-1,d))
                u+=(norm(a-b)**2).sum()
                u-=((g[...,0]-np.roll(g[...,0],-1,d))**2).sum()
            emax=max(emax,err(u,np.linalg.norm(E@g[...,1:].ravel())**2))
    print("adjoint real/imag split",len(small),"minimum %.6g"%min(small),"max %.3g"%emax)


def rough_row():
    # Transport axes on a nonflat prescribed row, including the two end stubs.
    shape=(8, 11, 24)
    n=4
    A=qrand(*shape,3)
    frames=qrand(*shape)
    cy,cz=(5,11)
    yy,zz=np.indices(shape[1:])
    error=0.
    trials=0
    for scale in (1.,.2,.05,.01):
        orig=unit(one+scale*A)
        for x in range(1,n):
            if x>1:
                frames[x,cy,cz]=mul(frames[x-1,cy,cz],orig[x-1,cy,cz,0])
            for y in range(cy+1,shape[1]):
                frames[x,y,cz]=mul(frames[x,y-1,cz],orig[x,y-1,cz,1])
            for y in range(cy-1,-1,-1):
                frames[x,y,cz]=mul(frames[x,y+1,cz],inv(orig[x,y,cz,1]))
            for z in range(cz+1,shape[2]):
                frames[x,:,z]=mul(frames[x,:,z-1],orig[x,:,z-1,2])
            for z in range(cz-1,-1,-1):
                frames[x,:,z]=mul(frames[x,:,z+1],inv(orig[x,:,z,2]))
        frames[0]=mul(frames[1],inv(orig[0,:,:,0]))
        frames[n]=mul(frames[n-1],orig[n-1,:,:,0])
        b=np.stack([mul(inv(frames),np.roll(frames,-1,d)) for d in range(3)],axis=-2)
        b[:n,:,:,0]=orig[:n,:,:,0]
        b[1:n,:,:,1:]=orig[1:n,:,:,1:]
        axis=mul(mul(inv(frames),np.eye(4)[1]),frames)
        for R in (2,3,4):
            val=np.maximum(0,1.-np.log1p(np.maximum(abs(yy-cy),abs(zz-cz)))/log1p(R))
            val=np.broadcast_to(val,shape)
            for steps in (4,8,17):
                w=field(pi*val/steps,axis[...,1:])
                v=np.broadcast_to(one, w.shape)
                for _ in range(steps):
                    v=mul(v,w)
                error=max(error,err(v,field(pi*val,axis[...,1:])))
                for d in range(3):
                    link=b[...,d,:]
                    cost=distance(mul(w,link),mul(link,np.roll(w,-1,d)))
                    res=distance(mul(axis,link),mul(link,np.roll(axis,-1,d)))
                    y=np.roll(val,-1,d)
                    upper=(pi/steps)*(abs(y-val)+y*res)
                    assert (cost<=upper+1.e-12).all()
                    if d==0:
                        error=max(error,err(res[[0,n-1]],0.))
                    trials+=cost.size
    print("transported axes on rough rows",trials,"edge tests, max %.4g"%error)


def hierarchy():
    n=0
    total=0
    win=0.
    for shape in ((4,8,32),(6,10,37),(7,11,25)):
        N=int(np.prod(shape))
        grid=np.arange(N).reshape(shape)
        tree=[[] for _ in range(N)]
        scales=np.zeros(shape+(3,),int)
        def split(lo,hi):
            length=max(b-a for a,b in zip(lo,hi))
            if length==1:
                return
            m=tuple((a+b)//2 for a,b in zip(lo,hi))
            active=[j for j in range(3) if hi[j]>lo[j]+1]
            for d in active:
                box=[slice(a,b) for a,b in zip(lo,hi)]
                box[d]=m[d]-1
                scales[tuple(box)+(d,)]=length
            for side in product(range(2),repeat=len(active)):
                begin,end=list(lo),list(hi)
                for i,d in enumerate(active):
                    if side[i]:
                        begin[d]=m[d]
                    else:
                        end[d]=m[d]
                if any(side):
                    d=active[side.index(1)]
                    old=begin.copy()
                    old[d]-=1
                    a,b=grid[tuple(old)],grid[tuple(begin)]
                    tree[a].append((b,d,1))
                    tree[b].append((a,d,-1))
                split(tuple(begin),tuple(end))
        split((0,0,0),shape)
        assert sum(map(len,tree))==2*(N-1)
        for d in range(3):
            box=[slice(None)]*3
            box[d]=-1
            assert (scales[tuple(box)+(d,)]==0).all()
            scales[tuple(box)+(d,)]=max(shape)
        assert scales.min()>=2
        assert np.mean(np.log(scales))<4.
        def fix(b):
            first=b.reshape(N,3,4)
            g=np.zeros((N,4))
            g[0]=one
            done={0}
            queue=[0]
            for a in queue:
                for v,d,j in tree[a]:
                    if v in done:
                        continue
                    h=first[a,d] if j==1 else inv(first[v,d])
                    g[v]=mul(g[a],h)
                    done.add(v)
                    queue.append(v)
            assert len(queue)==N
            g=g.reshape(shape+(4,))
            return np.stack([lift(b[...,j,:],g,j) for j in range(3)],axis=-2)
        for beta in (1.,8.,64.):
            b=unit(one+qrand(*shape,3)/sqrt(beta))
            c=fix(b)
            g=qrand(*shape)
            g[0,0,0]=one
            h=fix(np.stack([lift(b[...,j,:],g,j) for j in range(3)],axis=-2))
            win=max(win,err(c,h))
            assert (norm(c-one)<1.e-9).sum()==N-1
            f=0.
            for i,j in combinations(range(3),2):
                a,z=b[...,i,:],b[...,j,:]
                f+=(distance(mul(a,np.roll(z,-1,i)),mul(z,np.roll(a,-1,j)))**2).sum()
            weighted=((norm(c-one)**2)*scales.astype(float)**(-18)).sum()
            assert beta*weighted<=N+beta*f
            n+=N-1
            total+=2*N+1
    print("hierarchical gauge tree edges",n,"chords",total,"max %.4g"%win)


def entropy():
    def H(x):
        x=x[x>0]
        return -(x*np.log(x)).sum()
    seen=0
    gap=1e9
    for n,k in ((2,3),(3,4),(4,2)):
        for noise in (0.,.03,.13,.6,1.):
            label=rng.random(k)
            label=label/label.sum()
            Q=np.zeros((k,)*(n+1))
            for word in product(range(k), repeat=n+1):
                v=word[0]
                w=label[v]
                for a in word[1:]:
                    w*=noise/k+(1-noise)*(v==a)
                Q[word]=w
                seen+=1
            raw=Q.sum(axis=0)
            gap0=n*log(k)-H(raw)-(n-1)*H(label)
            for j in range(n):
                pair=Q.sum(axis=tuple(a+1 for a in range(n) if a!=j))
                gap0+=H(pair)-H(pair.sum(axis=0))
            gap=min(gap,gap0)
            assert gap0>=-1.e-11
    print("conditional label entropy",seen,"entries, min slack %.6g"%gap)


def signed_tail():
    # Unnormalized integer masses. For the clipped table compute the weighted
    # sum of squares with a common integer denominator r0*r1*c0*c1.
    rows=0
    clips=0
    for a,b,c,d in product((1,2,5,9),repeat=4):
        r,s,t,u=a+b,c+d,a+c,b+d
        m=r+s
        for w,x,y,z in product((-7,-1,0,1,7),repeat=4):
            er=abs(a-w)+abs(b-x)+abs(c-y)+abs(d-z)
            i,j=abs(w)+abs(x)<=2*r,abs(y)+abs(z)<=2*s
            k,l=abs(w)+abs(y)<=2*t,abs(x)+abs(z)<=2*u
            v,h,g,f=w*i*k,x*i*l,y*j*k,z*j*l
            rank=int(any((v,h,g,f)))+int(v*f!=h*g)
            numer=v*v*s*u+h*h*s*t+g*g*r*u+f*f*r*t
            assert numer<=4*rank*r*s*t*u
            for B in (1,2,4):
                large=a*(a*m>=B*r*t)+b*(b*m>=B*r*u)
                large+=c*(c*m>=B*s*t)+d*(d*m>=B*s*u)
                assert (large-4*er)*B <= 16*rank*m
                rows+=1
            clips+=(v,h,g,f)!=(w,x,y,z)
    print("integer signed tails",rows,"trimmed tables",clips)


def conditioned():
    # Distinct positive transfer factors, ordered with their real return.
    hi=0.
    count=0
    data=[]
    for temp in (0.4,1.5,4.):
        u=qrand(16)
        a=np.exp(temp*(u@u.T-1))
        v=np.linspace(-.25,.41,16)
        a*=np.exp(v[:,None]+v[None,:])
        a/=np.linalg.eigvalsh(a)[-1]
        eig=np.linalg.eigvalsh(a)[::-1]
        assert eig[-1]>0
        normal = np.trace(np.linalg.matrix_power(a,6))
        assert normal>1
        mask=(np.arange(16)%2)
        T=np.stack([np.ones(16),2*mask-1])
        blocks={}
        for p,q in product(range(2),repeat=2):
            k=(a*T[p])@a@(a*T[q,None].T)
            blocks[p,q]=k
            w=np.linalg.svd(k, compute_uv=False)
            # Absolute guard at the last singular values; a relative log
            # comparison of determinants near roundoff is ill-conditioned.
            lhs=np.cumprod(np.maximum(w-3.e-14,0.))
            rhs=np.cumprod(eig+3.e-14)**3
            assert (lhs<=rhs*(1.+1.e-9)).all()
            assert (w<=(eig.sum()/np.arange(1,17))**3+1.e-13).all()
        def cut(k,r):
            u,w,v=np.linalg.svd(k, full_matrices=False)
            return (u[:,:r]*w[:r])@v[:r]
        def slices(rank):
            out=[]
            for i,j in product(range(2),repeat=2):
                z=sum((2*i-1)**p*(2*j-1)**q*cut(k,rank)
                      for (p,q),k in blocks.items())/4
                if rank==16:
                    b=(a*(mask==i))@a@(a*(mask==j)[:,None])
                    nonlocal hi
                    hi=max(hi,err(z,b))
                out.append(z)
            return out
        full=slices(16)
        ret=np.linalg.matrix_power(a,3)
        for r in (1,2,4,8,16):
            low=slices(r)
            for d in (1,2):
                total=0.
                l1, tail, pos=0.,0.,0.
                for idx in product(range(4),repeat=d):
                    m=full[idx[0]]*(ret if d==1 else full[idx[1]]).T/normal
                    z=low[idx[0]]*(cut(ret,r) if d==1 else low[idx[1]]).T/normal
                    l1+=abs(m-z).sum()
                    total+=m.sum()
                    L=m*m.sum()/np.outer(m.sum(axis=1),m.sum(axis=0))
                    pos+=(m*L**.75).sum()
                    tail+=m[L>3].sum()
                    assert np.linalg.matrix_rank(z,tol=1.e-11)<=4**d*r*r
                    count+=m.size
                hi=max(hi,err(total,1.))
                assert tail<=4*l1+16*4**d*r*r/3
                if r==16:
                    hi=max(hi,err(l1,0.))
                    data.append(pos)
    print("ordered signed reconstructions",count,"entries, max %.3g"%hi,
          "moment range %.6g %.6g"%(min(data),max(data)))


def chart():
    # One scalar in each of two S^3 charts. Keep joint total degree.
    xx,w=np.polynomial.legendre.leggauss(40)
    w=w/2
    P=np.polynomial.legendre.legvander(xx,24)*np.sqrt(np.arange(25)*2+1)
    err(P.T@(w[:,None]*P),np.eye(25))
    n=0
    largest=0.
    for beta in (1.,4.,32.,256.):
        hh=.18/sqrt(beta)
        def spin(x,axis):
            v=np.stack([np.ones(x.shape),hh*x+.35, np.full(x.shape,-.15),
                        np.full(x.shape,.22)],axis=-1)
            u=(v*v).sum(axis=-1)
            return np.roll(v/np.sqrt(u)[...,None],axis,axis=-1), u**(-2)
        for s in (0,1):
            a,j=spin(xx,0)
            b,k=spin(xx,s)
            heat=beta*(a@b.T)
            h=heat.max()
            Q=np.exp(heat-h)*j[:,None]*k[None,:]
            v=P.T@(w[:,None]*Q*w[None,:])@P
            D=np.arange(25)
            res=[]
            for d in (2,4,8,12,20):
                K=(D[:,None]+D[None,:])<=d
                assert K.sum()==comb(d+2,2)
                a1=P@(K*v)@P.T
                res.append((w@abs(a1-Q)@w)/(w@Q@w))
                n+=Q.size
            largest=max(largest,res[-1])
            assert res[-1]<1.e-8
            z=xx+1j*np.sin(13*xx)
            f,j=spin(z,0)
            g,k=spin(z,s)
            A=np.exp(beta*(f@g.T).real-heat)
            assert A.max()<100
    print("chart total-degree grid",n,"degree-20 error %.3g"%largest)


def branch_decoders():
    # Joint labels can depend on the complete sample. Integrate them out
    # before computing the true two-output information density.
    terms=0
    for d in (2,3,4,5,7):
        m=d*d
        p=np.full((m,m),(1.-1./d)/m**2)+np.eye(m)/(d*m)
        err(p.sum(),1.)
        L=p*m*m
        err((p*L).sum(),1.+(m-1)/m)
        assert m*d==d**3 and d**3-d**2==d*d*(d-1)
        err(m/(d**3),exp(-log(d**3)/3))
    for m,k in ((2,3),(7,4),(13,9)):
        for _ in range(24):
            a=rng.lognormal(0.,2.,(m,m,k))
            a=a/a.sum()
            p=a.sum(axis=2)
            pi0=a.sum(axis=(0,1))
            L=p/np.outer(p.sum(axis=1),p.sum(axis=0))
            i,j=rng.integers(k,size=(2,m))
            si=np.array([a[:,:,b][np.ix_(i==b,j==b)].sum() for b in range(k)])
            for alpha in (.1,.5,.75,.96,1.):
                moment=(p*L**alpha).sum()
                assert (si**((1.+alpha)/(1.+2.*alpha))).sum()**(1.+2.*alpha)<=moment+1.e-12
                for threshold in pi0:
                    s=si[pi0<=threshold].sum()
                    assert s**(1.+2.*alpha)<=moment*threshold**alpha+1.e-12
                    terms+=1
    print("hidden-label threshold checks",terms,"sharp equal-letter tables",5)


def controls():
    a,b=0.,0.
    maxerr=0.
    def theta(x):
        return 1+2*sum(exp(-x*i*i) for i in range(1,1+int(12/sqrt(x))))
    for x in (.02,.1,.4,1.,2.,18.,850.):
        maxerr=max(maxerr,err(theta(x),sqrt(pi/x)*theta(pi*pi/x)))
    for j in (8,16,64,256,1024,4096):
        E=2*j*asinh(sin(pi/j**2))
        a,b=j*E,8*E
        err((1-exp(-a))**(-6),((1-exp(-a))**(-2))**3)
        assert 4*sin(pi/j)**2*log(j)<2
        level=.5/j
        assert level<1 and 0<1./j<.2
        t=exp(-.5)
        assert 3*t*(1-t)**2>0
    assert abs(a-2*pi)<1.e-9 and b<.013
    print("Maxwell cube %.12g tube %.9g compact max %.4g"%(a,b,maxerr))


def audit():
    here=Path(__file__).resolve().parent
    core=here.parents[3]/"VerifiedCore"
    name=(core/"lean-toolchain").read_text().strip()
    assert name=="leanprover/lean4:v4.32.0"
    src=(here/"Audit.lean").read_text()
    assert not re.search(r"\b(axiom|unsafe|sorry|admit|native_decide|set_option|opaque)\b",src)
    names=re.findall(r"^(?:theorem|def) (\w+)",src,re.M)
    assert len(set(names))==len(names)==91
    assert len(re.findall(r"^theorem ",src,re.M))==87
    assert re.findall(r"^#print axioms Flats219\.(\w+)$",src,re.M)==names
    paths=sorted((core/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    assert paths
    v=subprocess.run(["elan","run",name,"lean","-j2","-DwarningAsError=true",str(here/"Audit.lean")],
       text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
       env=dict(os.environ,LEAN_PATH=os.pathsep.join(map(str,paths))))
    print(v.stdout,end="")
    v.check_returncode()
    report=re.findall(r"'Flats219\.(\w+)' depends on axioms: \[([^\]]+)\]",v.stdout)
    report+=[(k,"") for k in re.findall(
        r"'Flats219\.(\w+)' does not depend on any axioms",v.stdout)]
    assert sorted(k for k,_ in report)==sorted(names)
    assert all(not a or set(a.split(", "))<={"propext","Classical.choice","Quot.sound"}
               for _,a in report)
    print("Lean declarations by name and axiom set",len(names))


def main():
    if not __debug__:
        raise RuntimeError("Assertions disabled")
    p=ArgumentParser()
    p.add_argument("--lean",action="store_true")
    args=p.parse_args()
    q8()
    transport()
    profiles()
    lattice()
    scalar_boxes()
    adjoints()
    rough_row()
    hierarchy()
    entropy()
    signed_tail()
    conditioned()
    chart()
    branch_decoders()
    controls()
    if args.lean:
        audit()


if __name__=="__main__":
    main()
