"""Finite USW tests. No production fields or writes to the Lean project."""
from fractions import Fraction as F
from itertools import product
import math
import os
from pathlib import Path
import random
import re
import subprocess
import sys

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"

import numpy as np


def near(x, y, tol=2e-10):
    np.testing.assert_allclose(x, y, rtol=tol, atol=tol)


def transport(weights, other, order, other_order):
    """Arbitrary dependent joining, masses in units 1/(sum(w)*sum(v))."""
    a, b = sum(weights), sum(other)
    u, v = [int(x)*int(b) for x in weights], [int(y)*int(a) for y in other]
    i = j = 0
    while i < len(order) and j < len(other_order):
        x, y = order[i], other_order[j]
        w = min(u[x], v[y])
        if w:
            yield x, y, w
        u[x] -= w
        v[y] -= w
        i += (u[x] == 0)
        j += (v[y] == 0)
    assert sum(u) == sum(v) == 0


def kernels(mats):
    result = {}
    for i in range(len(mats)):
        a = np.eye(len(mats[0]), dtype=np.int64)
        for j, m in enumerate(mats[i:], i+1):
            a = a @ m
            result[i, j] = a
    return result


def bridges():
    rng = random.Random(25711)
    hits = paths = joins = thresholds = 0
    for n, d in product((2, 3, 4), range(2, 6)):
        for repeat in range(14):
            mats = [np.array([[rng.randint(1, 7)+(i == j)*repeat*3
                               for j in range(n)] for i in range(n)])
                    for _ in range(d)]
            K = kernels(mats)
            a, ap = rng.sample(range(n), 2)
            b, bp = (a, ap) if repeat % 2 else rng.sample(range(n), 2)
            sets = []
            for first, last, otherfirst, otherlast in ((a,b,ap,bp), (ap,bp,a,b)):
                records = [(first, *p, last) for p in product(range(n), repeat=d-1)]
                mass = [math.prod(int(m[x,y]) for m,x,y in zip(mats,p,p[1:]))
                        for p in records]
                denom = int(K[0,d][first,last])
                assert sum(mass) == denom
                scores = []
                for p in records:
                    left = [F(int(K[0,j][otherfirst,p[j]]),
                              int(K[0,j][first,p[j]])) for j in range(1,d+1)]
                    right = [F(int(K[j,d][p[j],otherlast]),
                               int(K[j,d][p[j],last])) for j in range(d-1,-1,-1)]
                    scores.append(left+right)
                for j in range(2*d):
                    a_d = scores[0][d-1 if j < d else -1]
                    assert sum(w*r[j] for w,r in zip(mass,scores)) == denom*a_d
                for offset in (0,d):
                    maxima = [max(r[offset:offset+d])/r[offset+d-1] for r in scores]
                    for t in (F(1),F(4,3),F(2),F(3),F(8)):
                        assert t*sum(w for w,r in zip(mass,maxima) if r >= t) <= denom
                        hits += 1
                paths += len(records)
                sets.append((mass,scores))
            (w,r), (v,s) = sets
            R = F(int(K[0,d][a,bp])*int(K[0,d][ap,b]), sum(w)*sum(v))
            for rep in range(3):
                order = list(range(len(w)))
                other = list(range(len(v)))
                if rep == 0:
                    order.sort(key=lambda j: max(r[j]))
                    other.sort(key=lambda j: max(s[j]))
                elif rep == 1:
                    other.reverse()
                else:
                    rng.shuffle(order)
                    rng.shuffle(other)
                probs = []
                for x,y,wt in transport(w,v,order,other):
                    ratios = [a1*a2 for a1,a2 in zip(r[x],s[y])]
                    assert ratios[d-1] == ratios[-1] == R
                    probs.append((F(wt,sum(w)*sum(v)),max(ratios)))
                    joins += 1
                assert sum(p for p,_ in probs) == 1
                for t in (F(1,10), F(1), F(2), F(13)):
                    p = sum(wt for wt,z in probs if z >= t)
                    assert p*p*t <= 16*R
                    # Maximum conditional success envelope from USW7.
                    envelope = sum(float(x)*min(1,math.sqrt(z/t)) for x,z in probs)
                    h = 4*math.sqrt(R/t)
                    assert envelope <= (h*(1-math.log(h)) if h < 1 else 1)+1e-12
                    thresholds += 1
    for i in range(2,2050):
        r = F(1,i)
        K00 = 1+r**2+r**4/4
        K02 = r*r/2+r*r+r*r/2
        assert K00 == (1+r*r/2)**2
        R = (K02/K00)**2
        p = r*r/K00
        assert R == 4*p*p
    print("USW2–5,10  paths / stopping / joined atoms / envelopes / heat examples",
          paths,hits,joins,thresholds,2048)


def qmul(x, y):
    a, b = x[...,:1], x[...,1:]
    c, d = y[...,:1], y[...,1:]
    return np.concatenate((a*c-(b*d).sum(axis=-1,keepdims=True),
                           a*d+b*c+np.cross(b,d)),axis=-1)


def inv(x):
    return x*np.array([1,-1,-1,-1])


def ad(x,v):
    return qmul(qmul(x,v),inv(x))


def qexp(x):
    length = np.linalg.norm(x[...,1:], axis=-1,keepdims=True)
    return np.concatenate((np.cos(length),x[...,1:]*np.sinc(length/np.pi)),axis=-1)


def qrand(rng,*size):
    x = rng.normal(size=size+(4,))
    return x/np.linalg.norm(x,axis=-1,keepdims=True)


def qlog(x):
    v = np.copy(x)
    v[...,0] = 0.
    norm = np.linalg.norm(v,axis=-1,keepdims=True)
    return v*np.arctan2(norm,x[...,:1])/norm


def finite_group():
    # A two-step, two-edge strip. The two private time links are summed.
    # Q8 is a finite test group only. e^(beta*sum Re P) = 2^sum Re P.
    group = np.concatenate((np.eye(4,dtype=int), -np.eye(4,dtype=int)))
    mul = np.argmax(qmul(group[:,None],group[None])@group.T,axis=-1)
    rev = np.argmax(inv(group)@group.T,axis=-1)
    vec = group[:,0]
    z1,z2,t0,t1 = np.indices((8,8,8,8)).reshape(4,-1)
    rng = np.random.default_rng(25713)
    count = joins = 0
    for _ in range(36):
        l0,l1,r0,r1 = rng.integers(0,8,4)
        u,up,z,zp = rng.integers(0,8,(4,2))

        def weight(a,b,x,y):
            # wL_j V_{j+1} t_j^-1 V_j^-1, and t_j W_{j+1} wR_j^-1 W_j^-1.
            p = mul[mul[mul[l0,x],rev[t0]],rev[a[0]]]
            q = mul[mul[mul[t0,y],rev[r0]],rev[a[1]]]
            r = mul[mul[mul[l1,b[0]],rev[t1]],rev[x]]
            s = mul[mul[mul[t1,b[1]],rev[r1]],rev[y]]
            return 2**(4+vec[p]+vec[q]+vec[r]+vec[s])

        X,Y = mul[mul[rev[l1],z1],t1], mul[mul[rev[t1],z2],r1]
        W = np.stack((group[X],group[Y]),axis=1)
        p,q = weight(u,z,z1,z2),weight(up,zp,z1,z2)
        p0,q0 = weight(u,zp,z1,z2),weight(up,z,z1,z2)
        K = F(int(p0.sum())*int(q0.sum()), int(p.sum())*int(q.sum()))
        # Check the raw local changes from the transported penultimate layer.
        proj = (W*(group[z]-group[zp])).sum(axis=(1,2))
        assert np.array_equal(p0,p*2.**(-proj))
        assert np.array_equal(q0,q*2.**proj)
        beta = math.log(2)
        pbar,qbar = p/p.sum(), q/q.sum()
        mu,nu = pbar@proj,qbar@proj
        psi1 = math.log(pbar@np.exp(-beta*(proj-mu)))
        psi2 = math.log(qbar@np.exp( beta*(proj-nu)))
        near(-math.log(K),beta*(mu-nu)-psi1-psi2)
        assert min(psi1,psi2) >= -1e-12
        # Change both middle spatial links in the final frame. Keep time links.
        e,f = rng.integers(0,8,2)
        def transformed(a,b,left,right):
            x = mul[mul[l1,mul[left,X]],rev[t1]]
            y = mul[mul[t1,mul[right,Y]],rev[r1]]
            out = weight(a,b,x,y)
            assert len(np.unique(x+8*y+64*t0+512*t1)) == len(x)
            return out

        pt = transformed(u,zp,e,f)
        qt = transformed(up,z,rev[e],rev[f])
        assert int(pt.sum()) == int(p0.sum()) and int(qt.sum()) == int(q0.sum())
        C1,C2 = np.log(p/pt),np.log(q/qt)
        KL = pbar@np.log(pbar/(pt/pt.sum())) + qbar@np.log(qbar/(qt/qt.sum()))
        near(pbar@C1+qbar@C2,-math.log(K)+KL)
        assert KL >= -1e-12
        joined = list(transport(p.tolist(),q.tolist(),np.argsort(C1),np.argsort(C2)))
        i,j,mass = np.array(joined).T
        weights = mass/(p.sum()*q.sum())
        near(weights.sum(),1.)
        assert weights@np.exp(-0.5*(C1[i]+C2[j])) <= math.sqrt(K)+1e-12
        joins += len(joined)
        count += len(p)
    print("USW6–9,12,22  Q8 two-step strip, internal states / coupled atoms",count,joins)


def spatial_face(links, velocities, t):
    # Last two oriented edges in a face are inverse links.
    g = qmul(qexp(t*velocities),links)
    A = velocities.copy()
    A[...,2:,:] = -ad(inv(links[...,2:,:]),velocities[...,2:,:])
    g[...,2:,:] = inv(g[...,2:,:])
    P = np.zeros(g.shape[:-2]+(4,))
    P[...,0] = 1
    D = np.zeros_like(P)
    bracket = np.zeros_like(P)
    for i in range(4):
        new = ad(P,A[...,i,:])
        bracket += qmul(D,new)-qmul(new,D)
        D += new
        P = qmul(P,g[...,i,:])
    first = (D[...,1:]*P[...,1:]).sum(axis=-1)
    second = ((D[...,1:]*D[...,1:]).sum(axis=-1)*P[...,0]
              +(bracket[...,1:]*P[...,1:]).sum(axis=-1))
    return P[...,0],first,second


def smooth():
    rng = np.random.default_rng(25714)
    temporal = spatial = 0
    nodes, weights = np.polynomial.legendre.leggauss(24)
    for m in range(1,8):
        n = 36
        V = qrand(rng,2,n,m+1,4)
        # Verify the actual frame change, including opposite orientations.
        temp = qrand(rng,2,n,m,4)
        start,finish = np.array([0,1,3,0]),np.array([1,2,2,3])
        T = np.zeros_like(V)
        T[:,:,-1,:,0] = 1.
        for j in range(m-1,-1,-1):
            T[:,:,j] = qmul(T[:,:,j+1],inv(temp[:,:,j]))
        U = qmul(qmul(inv(T[...,start,:]),V),T[...,finish,:])
        old = qmul(qmul(qmul(temp[...,start,:],U[:,:,1:]),
                        inv(temp[...,finish,:])),inv(U[:,:,:-1]))
        P = qmul(V[:,:,1:],inv(V[:,:,:-1]))
        near(P[...,0],old[...,0])
        B = qlog(qmul(V[1,:,-1],inv(V[0,:,-1])))
        theta = np.linalg.norm(B,axis=-1)
        unit = B/theta[...,None]
        lam = rng.uniform(0.,1.,size=(n,m+1,4))
        lam[:,0] = 0.
        lam[:,-1] = 1.
        lam[:n//2] = np.arange(m+1)[None,:,None]/m
        signed = np.array([1.,-1.])[:,None,None,None,None]
        A = signed*lam[None,...,None]*B[None,:,None]
        changed = qmul(qexp(A),V)
        near(changed[:,:,-1],V[::-1,:,-1])
        near(qmul(qexp(-A),changed),V)
        new = qmul(changed[:,:,1:],inv(changed[:,:,:-1]))
        delta = np.diff(lam,axis=1)*theta[:,None,:]
        ss = (unit[None,:,None]*P).sum(axis=-1)
        actual = (P[...,0]-new[...,0]).sum(axis=0)
        formula = (1-np.cos(delta))*P[...,0].sum(axis=0)+np.sin(delta)*(ss[0]-ss[1])
        near(actual,formula)
        D = (delta**2).sum(axis=(1,2))
        diff = ((P[0]-P[1])**2).sum(axis=(1,2,3))
        assert np.all(actual.sum(axis=(1,2)) <= D+np.sqrt(D*diff)+1e-10)
        budget = (theta**2).sum(axis=-1)/m
        assert np.all(D >= budget-1e-10)
        near(D[:n//2],budget[:n//2])
        temporal += actual.size
        if m > 1:
            z,b = V[:,:,1:-1], A[:,:,1:-1]
            p0,linear,_ = spatial_face(z,b,0.)
            p1,_,_ = spatial_face(z,b,1.)
            integral = sum(w*(1-x)/4*spatial_face(z,b,(x+1)/2)[2]
                           for x,w in zip(nodes,weights))
            near(p0-p1,linear+integral,1e-9)
            spatial += p0.size
    print("USW12–15  transported electric pairs / noncommuting magnetic faces",
          temporal,spatial)


def angle_density():
    x,w = np.polynomial.legendre.leggauss(420)
    t = (1+x)*math.pi/2
    w *= math.pi/2
    checked = 0
    for h in (0.,.001,.2,1.,2.,5.,8.,15.,50.,200.,500.):
        den = np.dot(w,np.sin(t)**2*np.exp(h*(np.cos(t)-1)))
        for gamma in np.linspace(0,math.pi,39):
            z = h*np.sin(t)*math.sin(gamma)
            v = np.ones_like(z)
            np.divide(-np.expm1(-2*z),2*z,out=v,where=z>0)
            density = np.sin(t)**2*v*np.exp(h*(np.cos(t-gamma)-1))/den
            near(density@w,1,5e-10)
            assert density.max() <= 256*math.sqrt(1+h)
            checked += 1
    rng = np.random.default_rng(25718)
    X,Y,G = [qrand(rng,2048,4) for _ in range(3)]
    Z = qmul(qmul(G,Y),inv(np.roll(G,-1,axis=1)))
    area = lambda p: qmul(qmul(p[:,0],p[:,1]),qmul(p[:,2],p[:,3]))[:,0]
    near(area(Y),area(Z))
    delta = np.arccos(area(X))-np.arccos(area(Y))
    d = np.arccos((X*Z).sum(axis=2))
    assert np.all(delta**2 <= 4*(d*d).sum(axis=1)+1e-10)
    # The two-bin entropy bound for rational probabilities.
    count = 0
    for den in range(2,42):
        for i,j in product(range(1,den),range(den+1)):
            p,r = j/den, i/den
            kl = ((p*math.log(p/r) if p else 0.) +
                  ((1-p)*math.log((1-p)/(1-r)) if p<1 else 0.))
            assert kl >= -p*math.log(r)-math.log(2)-1e-12
            count += 1
    print("USW17–21  angular laws / gauge plaquettes / entropy cuts", checked,len(X),count)


def su2_step():
    # A genuine one-step SU(2) strip with two x-links and one private time link.
    # No magnetic plaquette. USW25 needs a wider strip and is checked separately.
    rng = np.random.default_rng(25723)
    beta = 1.3
    N = 120
    u,up,z,zp = [qrand(rng,N,2) for _ in range(4)]
    l,r = qrand(rng,N),qrand(rng,N)

    def inward(a,b):
        # v(h)=Re(l b0 h^-1 a0^-1)+Re(h b1 r^-1 a1^-1) is linear in h.
        L = qmul(inv(l),a[:,0])
        R = qmul(a[:,1],r)
        A = beta*(qmul(inv(L),b[:,0])+qmul(R,inv(b[:,1])))
        radius = (A*A).sum(axis=-1)
        # Integral of exp(A.h) on S^3, uniformly convergent for |A|<=2.6.
        term = np.ones_like(radius)
        mass = term.copy()
        derivative = term/2
        for j in range(1,29):
            term *= radius/(4*j*(j+1))
            mass += term
            derivative += term/(j+2)
        assert term.max() < 1e-44
        eh = A*(.5*derivative/mass)[:,None]
        W = np.stack((qmul(L,eh),qmul(inv(eh),R)),axis=1)
        return np.log(mass),W

    # A separate S^3 quadrature, with a linear field, checks mass and moments.
    t,w = np.polynomial.legendre.leggauss(48)
    ang = math.pi*(t+1)/2
    ldot = qmul(qmul(inv(u[:,0]),l),z[:,0])
    rdot = qmul(qmul(u[:,1],r),inv(z[:,1]))
    A = beta*(ldot+rdot)
    length = np.linalg.norm(A,axis=1)
    weights = w*np.sin(ang)**2*np.exp(length[:,None]*np.cos(ang))
    mass,W = inward(u,z)
    near(np.exp(mass),weights.sum(axis=1))
    eh = A*((weights@np.cos(ang))/weights.sum(axis=1)/length)[:,None]
    near(W[:,0],qmul(qmul(inv(l),u[:,0]),eh))
    near(W[:,1],qmul(inv(eh),qmul(u[:,1],r)))

    B = qlog(qmul(zp,inv(z)))
    value = (inward(u,z)[0]-inward(up,z)[0] -
             inward(u,zp)[0]+inward(up,zp)[0])
    response = np.zeros_like(B)
    for tau,wt in zip(t,w):
        y = qmul(qexp((tau+1)/2*B),z)
        moment = inward(u,y)[1]-inward(up,y)[1]
        J = qmul(moment,inv(y))
        J[...,0] = 0.
        response += wt*J/2
        # Point gauge tangent at the only interior x vertex.
        A = qrand(rng,N)
        A[:,0] = 0.
        tangent = np.stack((-ad(y[:,0],A),A),axis=1)
        near((J*tangent).sum(axis=(1,2)),0)
    near(-beta*(B*response).sum(axis=(1,2)),value,5e-10)
    print("USW23  SU(2) strip ratios / gauge tangent checks",N,N*len(t))


def gauge():
    # A single cycle, finite Haar Q8. At -1 use an independent, isotropic log.
    Q = np.concatenate((np.eye(4,dtype=int),-np.eye(4,dtype=int)))
    g = Q[np.indices((8,8,8,8)).reshape(4,-1).T]
    U = qmul(g,inv(np.roll(g,-1,axis=1)))
    code = np.argmax(U@Q.T,axis=-1)
    for i in range(4):
        for j in range(i):
            tab = np.bincount(8*code[:,i]+code[:,j],minlength=64)
            assert np.all(tab == len(g)//64)
    # Scale logs by 2/pi. Random tie at -1 contributes 4/3 per coordinate.
    B = U[...,1:].reshape(len(g),-1)
    assert not B.sum(axis=0).any()
    diag = np.repeat((code==4).sum(axis=0),3)
    assert np.array_equal(3*(B.T@B)+4*np.diag(diag), np.eye(12,dtype=int)*(5*len(g)//4))
    # Signed feature covariance and one-coordinate resampling.
    rng = np.random.default_rng(25726)
    traces = 0
    for n in range(2,9):
        x = np.array(list(product((-1.,1.),repeat=n)))
        for _ in range(12):
            A = rng.normal(size=(n,n))
            A = A.T@A+.1*np.eye(n)
            y = rng.normal(size=x.shape)
            const = rng.normal()
            y += ((const-(x*y).sum(axis=1))/n)[:,None]*x
            assert np.max(np.abs((x*y).sum(axis=1)-const)) < 1e-12
            centered = y-y.mean(axis=0)
            cov = centered.T@centered/len(x)
            assert const**2 <= np.trace(A)*np.trace(np.linalg.solve(A,cov))+1e-10
            assert abs(const) <= np.sqrt(np.maximum(np.linalg.eigvalsh(cov),0)).sum()+1e-10
            flips = 0.
            for j in range(n):
                other = np.arange(len(x))^(1 << (n-1-j))
                flips += np.abs(y[other,j]-y[:,j]).mean()/2
            assert abs(const) <= flips+1e-10
            traces += 1
    print("USW25–27  Q8 gauge assignments / covariance and resampling tests",
          len(g),traces)


def gaussian():
    rng = np.random.default_rng(25729)
    cases = 0
    for d,theta,beta in product(range(2,22),[0.,.005,.08,.2,.5],[1.,5.,19.]):
        sh = lambda t: math.sinh(t*theta) if theta else t
        D = 2*math.cosh(theta)
        a,ap,b,bp = rng.normal(size=4)
        mat = np.diag([D]*(d-1))
        mat -= np.eye(d-1,k=1)+np.eye(d-1,k=-1)
        G = np.linalg.inv(mat)
        for m in range(1,d):
            h,r = sh(1)/sh(m),sh(m-1)/sh(m)
            l,rho = sh(d-m)/sh(d),sh(m)/sh(d)
            near(G[m-1,0],l)
            near(G[m-1,-1],rho)
            near(G[m-1,m-1],sh(m)*sh(d-m)/(sh(1)*sh(d)))
            delta = l*(a-ap)+rho*(b-bp)
            gain = beta*sh(1)/sh(d)*(a-ap)*(b-bp)
            left = beta*delta*(h*(a-ap)+r*delta)-beta*r*delta**2
            near(left,gain+beta*h*l*(a-ap)**2)
            if m > 1:
                near(np.linalg.inv(mat[:m-1,:m-1])[-1,[0,-1]],np.array([h,r]))
            cases += 1
    for k in range(2,501):
        rho = 1-1/k**2
        near(-.5*math.log(1-rho*rho),math.log(k)-.5*math.log(2-1/k**2))
    print("USW28–30  harmonic bridge cases / entropy scales",cases,499)


def frames():
    """USW33–35,39 with clipped edge supports and two common walls."""
    rng = np.random.default_rng(25733)
    size = np.array([7,8,8])
    pts = np.indices(size).reshape(3,-1).T
    N = len(pts)
    wall = (pts[:,0] == 0) | (pts[:,0] == size[0]-1)
    planes = [np.arange(N), np.where(pts[:,0]==0)[0], np.where(pts[:,0]==size[0]-1)[0]]
    centers = np.concatenate(planes)
    a = pts[centers]
    b = 3
    dev = pts[:,None]-a[None]
    dev[...,1:] = (dev[...,1:]+4)%8-4
    dx = pts[:,0]
    border = np.minimum(dx,size[0]-1-dx)
    theta = np.minimum(border,b)*np.pi/(2*b)
    blend = [np.sin(theta),np.where(dx<b,np.cos(theta),0),
             np.where(size[0]-1-dx<b,np.cos(theta),0)]
    arrays = []
    for j,slot in enumerate(np.split(dev,[len(planes[0]),len(planes[0])+len(planes[1])],axis=1)):
        weights = np.maximum(0.,1.-np.max(np.abs(slot[...,int(j>0):]),axis=-1)/b)
        arrays.append(blend[j][:,None]*weights/np.linalg.norm(weights,axis=1,keepdims=True))
    lam = np.concatenate(arrays,axis=1)
    near((lam*lam).sum(axis=1),1.)
    v,c = np.where(lam>0)
    # Only three coordinate moves, each up to b-1 edges.
    def vertex(x):
        return np.ravel_multi_index((x%size).T,size)
    def path(U,ac,delta):
        pos = ac.copy()
        V = np.zeros((len(ac),4))
        V[:,0] = 1
        for j in range(3):
            for k in range(b):
                sign = np.sign(delta[:,j])*(np.abs(delta[:,j])>k)
                pos[:,j] += np.minimum(sign,0)
                key = U[vertex(pos),j]
                H = np.where((sign>0)[:,None],key,inv(key))
                V = np.where((sign!=0)[:,None],qmul(V,H),V)
                pos[:,j] += np.maximum(sign,0)
        return V
    def translate(i,j):
        nxt = pts[i].copy()
        nxt[:,j] += 1
        return vertex(nxt)
    U = qrand(rng,2,N,3)
    U[1,wall,1:] = U[0,wall,1:]
    normal = rng.normal(size=(len(centers),4))
    F = []
    for A in U:
        P = path(A,a[c],dev[v,c])
        f = np.zeros((N,4))
        np.add.at(f,v,lam[v,c,None]*qmul(normal[c],P))
        F.append(f/np.linalg.norm(f,axis=1,keepdims=True))
    g = qmul(inv(F[0]),F[1])
    near(g[wall],np.tile([1,0,0,0],(int(wall.sum()),1)))
    count = total = 0
    for j in range(3):
        mask = (dx[v]<size[0]-1) if j==0 else (~wall[v])
        eidx,ctr = v[mask],c[mask]
        dd = dev[eidx,ctr]
        ee = dd.copy()
        ee[:,j] += 1
        end = translate(eidx,j)
        unique = np.unique(eidx)
        diff = lam[unique]-lam[translate(unique,j)]
        assert np.max((diff*diff).sum(axis=1))*b*b < 25
        # Compare coordinate paths via at most two strips of width one.
        direct = path(U[0],a[ctr],dd)
        target = path(U[0],a[ctr],ee)
        err = ((qmul(direct,U[0,eidx,j])-target)**2).sum(axis=1)
        costs = np.zeros_like(err)
        for t in range(j+1,3):
            orient = np.sign(dd[:,t])
            for s1 in range(b-1):
                key = a[ctr].copy()
                key[:,:t] += dd[:,:t]
                key[:,t] += np.where(orient>0,s1,-s1-1)
                index = vertex(key)
                part = qmul(U[0,index,j],U[0,translate(index,j),t])
                part2 = qmul(U[0,index,t],U[0,translate(index,t),j])
                costs += (np.abs(dd[:,t])>s1)*((part-part2)**2).sum(axis=1)
        assert np.all(err <= 2*b*costs+1e-10)
        total += len(err)
        for h in range(2):
            if h==0:
                x,y = U[0,unique,j],adjoin(U[1],g,unique,translate(unique,j),j)
            else:
                x = adjoin(U[0],F[0],unique,translate(unique,j),j)
                y = adjoin(U[1],F[1],unique,translate(unique,j),j)
            loss = ((x-y)**2).sum(axis=1)
            if h==0:
                orig = loss.copy()
            else:
                near(loss,orig)
        count += len(unique)
    print("USW33–35  contact paths / relative-frame edges / fixed wall vertices",
          total,count,int(wall.sum()))


def adjoin(U,g,v,end,j):
    return qmul(qmul(g[v],U[v,j]),inv(g[end]))


def color_transfer():
    # Q8, two parallel spatial bonds carrying one magnetic term.
    # Build the two gauge-averaged kernels independently by raw time-link sums.
    Q = np.concatenate((np.eye(4,dtype=int),-np.eye(4,dtype=int)))
    states = Q[np.indices((8,8)).reshape(2,-1).T]
    n = len(states)
    P = np.zeros((n,n))
    Pc = np.zeros((4*n,4*n))
    magnetic = 2.**((states[:,0]*states[:,1]).sum(axis=1)/2)
    M = np.zeros((4*n,n))
    for i in range(n):
        M[4*i:4*i+4,i] = states[i,0]
    for a,b in product(Q,repeat=2):
        U = qmul(qmul(a,states),inv(b))
        rot = qmul(qmul(a,np.eye(4)),inv(b)).T
        W = 2.**(states.reshape(n,8)@U.reshape(n,8).T)
        A = W*np.outer(magnetic,magnetic)/64
        P += A
        Pc += np.kron(A,rot)
    near(P,P.T)
    near(Pc,Pc.T)
    near(M.T@M,np.eye(n))
    la,B = np.linalg.eigh(P)
    eta,E = np.linalg.eigh(Pc)
    assert min(la[0],eta[0]) > -1e-10
    unit = la.max()
    la = np.where(la>1e-8,la/unit,0.)
    eta = np.maximum(eta/unit,0)
    weights = (E.T@M@B)**2
    vals = []
    for D in (4,6,10,22):
        one = None
        for j in range(1,D):
            raw = np.trace(np.linalg.matrix_power(P/unit,D-j)@M.T@
                           np.linalg.matrix_power(Pc/unit,j)@M)/(la**D).sum()
            exp = (eta**j)@weights@(la**(D-j))/(la**D).sum()
            near(raw,exp)
            if j == 1:
                one = exp
            assert 1+1e-10 >= raw >= one**j-1e-10
            assert 1-raw <= j*(1-one)+1e-10
            vals.append((raw,one**j))
    assert any(x>y+1e-5 for x,y in vals)
    print("USW37  Q8 neutral dimension / charged dimension / loop comparisons",n,4*n,len(vals))


def dyadic():
    # Quaternion-valued coefficient fields, least significant scale first.
    rng = np.random.default_rng(25745)
    size = (10,11,12)
    U = qrand(rng,*size,3)
    def step(f,i,t=1):
        for _ in range(t):
            f = qmul(np.roll(f,-1,axis=i),inv(U[...,i,:]))
        return f
    def H(f,i,t):
        return .5*(step(f,i,t)+f)
    def D(f,i,t):
        return (step(f,i,t)-f)/t
    def P(f,t,skip=None):
        for j in (2,1,0):
            if j!=skip:
                f = H(f,j,t)
        return f
    def comm(f,i,j,u,t):
        x = step(step(f,j,t),i,u)
        y = step(step(f,i,u),j,t)
        return (x-y)/(2*u)

    count = 0
    unit = np.zeros(size+(4,))
    unit[...,0] = 1.
    for t in (1,2,4):
        f = qrand(rng,*size)
        for i in range(3):
            near(D(H(f,i,t),i,t),D(f,i,2*t))
            exact = D(P(f,t),i,t)
            trial = P(D(f,i,2*t),t,skip=i)
            for j in range(3):
                if i == j:
                    continue
                u = t if j < i else 2*t
                tail = f
                for k in range(2,j,-1):
                    tail = H(tail,k,t)
                atom = comm(tail,i,j,u,t)
                near(atom,D(H(tail,j,t),i,u)-H(D(tail,i,u),j,t))
                defect = comm(unit,i,j,u,t)
                near((atom*atom).sum(axis=-1),
                     (defect*defect).sum(axis=-1)*(np.roll(
                         np.roll((tail*tail).sum(axis=-1),-u,axis=i),-t,axis=j)))
                for k in range(j-1,-1,-1):
                    if k != i:
                        atom = H(atom,k,t)
                trial += atom
                count += math.prod(size)
            near(exact,trial)

    # Explicit noncommuting paths. Compare ordered transport to insertion
    # of one binary displacement after another by swaps of rectangular sides.
    n = 256
    v = np.column_stack([rng.integers(0,L,n) for L in size])

    def move(pos,i,delta):
        at = pos.copy()
        prod = np.zeros((n,4))
        prod[:,0] = 1
        for t in range(int(np.max(np.abs(delta)))):
            sign = np.sign(delta)*(np.abs(delta)>t)
            at[:,i] += np.minimum(0,sign)
            bond = U[(*tuple((at%size).T),i)]
            part = np.where((sign>0)[:,None],bond,inv(bond))
            prod = np.where((sign!=0)[:,None],qmul(prod,part),prod)
            at[:,i] += np.maximum(0,sign)
        return at,prod

    def ordered(vec):
        at = v.copy()
        prod = np.zeros((n,4))
        prod[:,0] = 1
        for i in range(3):
            at,z = move(at,i,vec[:,i])
            prod = qmul(prod,z)
        return at,prod

    lifted = rng.integers(-4,5,(n,3))
    endpoint,word = ordered(lifted)
    price = np.zeros(n)
    area = np.zeros(n)
    for t in (1,2,4):
        for i in range(3):
            amount = t*rng.integers(0,2,n)
            endpoint,transport = move(endpoint,i,amount)
            word = qmul(word,transport)
            for j in range(i+1,3):
                tip = v.copy()
                tip[:,:j] += lifted[:,:j]
                p,A = move(tip,i,amount)
                _,B = move(p,j,lifted[:,j])
                q,C = move(tip,j,lifted[:,j])
                _,E = move(q,i,amount)
                price += np.linalg.norm(qmul(A,B)-qmul(C,E),axis=1)
                area += np.sqrt(amount*np.abs(lifted[:,j]))
            lifted[:,i] += amount
            end,target = ordered(lifted)
            assert np.array_equal(end,endpoint)
            assert np.all(np.linalg.norm(target-word,axis=1) <= price+1e-10)
            assert np.max(area) <= 3*math.sqrt(12)*(1+math.sqrt(2)+2)
    # Gating uses the coefficient norms, never realized Gaussian draws.
    scales = 2.**np.arange(9)
    sigma = rng.uniform(0,1,(2,5000,len(scales)))
    sigma[:,:,0] = 1
    angle = np.clip(.5-sigma,0,.25)*2*np.pi
    weights = np.cos(angle)
    for i in range(len(scales)):
        weights[:,:,i] *= np.sin(angle[:,:,i+1:]).prod(axis=-1)
    near((weights**2).sum(axis=-1),1)
    assert np.all((weights**2*sigma**2).sum(axis=-1) >= 1/16-1e-12)
    assert np.all(((weights[0]-weights[1])**2).sum(axis=1) <=
                  ((angle[0]-angle[1])**2).sum(axis=1)+1e-12)
    print("USW45–48  commutators / path comparisons / dyadic gates",count,9*n,len(angle[0]))


def wall_chart():
    # Q8. Time links T_j(v) transform by g_j T_j g_{j+1}^-1.
    # The final tree uses both orientations. All other faces retain the
    # real part of their original plaquettes. Every original link is recovered.
    Q = np.concatenate((np.eye(4,dtype=int),-np.eye(4,dtype=int)))
    mul = np.argmax(qmul(Q[:,None],Q[None])@Q.T,axis=-1)
    rev = np.argmax(inv(Q)@Q.T,axis=-1)
    rng = np.random.default_rng(25750)
    cases = rec = 0
    for d,A in product(range(1,7),range(2,16)):
        M = 90
        # A line of tree edges with alternating orientation, plus a second set.
        e = np.arange(A-1)
        v = np.r_[np.where(e%2,e+1,e),np.arange(A)]
        w = np.r_[np.where(e%2,e,e+1),(np.arange(A)+2)%A]
        T = rng.integers(0,8,(d,M,A))
        U = rng.integers(0,8,(d+1,M,len(v)))
        gauges = np.zeros((d+1,M,A),dtype=int)
        for j in range(d-1):
            gauges[j+1] = mul[gauges[j],T[j]]
        X = mul[mul[gauges[:-1],T],rev[gauges[1:]]]
        Y = mul[mul[gauges[:,:,v],U],rev[gauges[:,:,w]]]
        assert not X[:-1].any()
        P = mul[mul[mul[X[:,:,v],Y[1:]],rev[X[:,:,w]]],rev[Y[:-1]]]
        P0 = mul[mul[mul[T[:,:,v],U[1:]],rev[T[:,:,w]]],rev[U[:-1]]]
        assert np.array_equal(Q[P,0],Q[P0,0])
        # Reconstruct the final time layer using its root variable and tree faces.
        H = np.zeros_like(X[-1])
        H[:,0] = X[-1,:,0]
        for j in range(A-1):
            key = mul[P[-1,:,j],Y[-2,:,j]]
            if j%2:
                H[:,j+1] = mul[mul[key,H[:,j]],rev[Y[-1,:,j]]]
            else:
                H[:,j+1] = mul[mul[rev[key],H[:,j]],Y[-1,:,j]]
        assert np.array_equal(H,X[-1])
        target = U[0].copy()
        for j in range(d-1):
            target = mul[P[j],target]
            assert np.array_equal(target,Y[j+1])
        assert np.array_equal(mul[rev[gauges[-2]],H],T[-1])
        cases += M
        rec += d*M*len(v)
    info = 0
    for _ in range(350):
        prob = rng.integers(1,30,(2,3,4,5)).astype(float)
        prob /= prob.sum()
        # Axes a,b,G,w0. Compute information densities with all original marginals.
        proj = lambda keep: prob.sum(axis=tuple(i for i in range(4) if i not in keep),
                                     keepdims=True)
        def im(i,j,cond):
            return np.log(proj([i,j]+cond)*proj(cond)/(proj([i]+cond)*proj([j]+cond)))
        lhs = im(0,1,[2,3])
        rhs = im(0,1,[3])+im(0,2,[1,3])-im(0,2,[3])
        near(lhs,rhs)
        # Test reference domination and information-source replacement.
        q = rng.integers(1,30,(1,1,4,5)).astype(float)
        q /= q.sum(axis=2,keepdims=True)
        fee = np.log(prob/proj([0,1,3])/q)
        excess = np.maximum(fee-.25,0)
        assert (prob*np.maximum(lhs-.25,0)).sum() <= (
            (prob*im(0,1,[3])).sum()+(prob*excess).sum()+1+2/math.e)
        altr = proj([0,2,3])*proj([1,2,3])/proj([2,3])
        read = rng.uniform(0,1,prob.shape)
        assert (read*prob).sum() <= prob[lhs>.1].sum()+math.exp(.1)*(read*altr).sum()
        info += prob.size
    print("USW50–56  gauge reconstructions / plaquettes / information cells",cases,rec,info)


def tie_bound():
    rng = random.Random(25758)
    cells = 0
    for n,m,U in product(range(2,6),range(2,5),(1,2,5)):
        for _ in range(4):
            joint = [[rng.randint(1,20) for _ in range(m)] for _ in range(n)]
            K = [[rng.randint(1,6) for _ in range(m)] for _ in range(n)]
            a = [sum(row) for row in joint]
            b = [sum(col) for col in zip(*joint)]
            z = sum(a)
            f = [[F(z*joint[i][j],a[i]*b[j]) for j in range(m)] for i in range(n)]
            g = [[min(F(1),x/U) for x in row] for row in f]
            good = F(sum(joint[i][j] for i in range(n) for j in range(m)
                         if f[i][j]<=U),z)
            mean = sum(g[i][j]*a[i]*b[j] for i in range(n) for j in range(m))/z**2
            ties = total = 0
            rect = F(0)
            for i,k,j,l in product(range(n),range(n),range(m),range(m)):
                x = joint[i][j]*joint[k][l]
                y = joint[i][l]*joint[k][j]
                ties += x*(K[i][j]*K[k][l] <= K[i][l]*K[k][j])
                total += min(x,y)
                rect += g[i][j]*g[i][l]*g[k][j]*g[k][l]*a[i]*a[k]*b[j]*b[l]
                cells += 1
            assert F(2*ties,z*z) >= F(total,z*z) >= U**2*rect/z**4 >= U**2*mean**4
            assert F(2*ties,z*z)*U**2 >= good**4
    inc = 0
    for q in (2,3,5,7,11,13,17,19):
        x,y = np.indices((q,q)).reshape(2,-1)
        I = ((x[:,None]*x[None,:]+y[None,:]-y[:,None])%q==0).astype(np.int64)
        four = int(((I@I.T)**2).sum())
        assert four == 2*q**4-q**3
        inc += q**6
    print("USW57–60  weighted score quadruples / incidence pairs",cells,inc)


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3]/"VerifiedCore"
    release = (core/"lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    assert libs
    path = here/"Audit.lean"
    source = path.read_text()
    names = re.findall(r"^theorem (\w+)",source,re.MULTILINE)
    assert names and not re.search(r"\b(?:axiom|sorry|admit|unsafe)\b",source)
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str,libs)))
    proc = subprocess.run(["elan","run",release,"lean","-j2","-DwarningAsError=true",str(path)],
                          env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    print(proc.stdout,end="")
    proc.check_returncode()
    results = re.findall(r"'USwitch257\.(\w+)' depends on axioms: \[([^\]]+)\]",proc.stdout)
    results += [(n,"") for n in re.findall(
        r"'USwitch257\.(\w+)' does not depend on any axioms",proc.stdout)]
    assert sorted(n for n,_ in results) == sorted(names)
    assert all(not ax or set(ax.split(", ")) <= {"propext","Classical.choice","Quot.sound"}
               for _,ax in results)
    print("Lean 4.32.0, warnings as errors, audited declarations",len(results))


if __name__ == "__main__":
    if sys.argv[1:] not in ([],["--lean"]):
        raise SystemExit("usage: python3 -IB check.py [--lean]")
    bridges()
    finite_group()
    smooth()
    angle_density()
    su2_step()
    gauge()
    gaussian()
    frames()
    color_transfer()
    dyadic()
    wall_chart()
    tie_bound()
    if "--lean" in sys.argv:
        lean()
