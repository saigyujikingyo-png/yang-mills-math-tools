"""Finite checks for FLUX. Oriented SU(2) Hessian on the charged pair, plus neutral contact.

This is a finite algebra and floating-point audit. The asymptotic argument is in the text.
"""
from itertools import combinations, product
from math import cos, sin, pi, log, prod
import os
import sys

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import scipy.sparse as sp


def add(table, i, j, sign, power):
    if i is None or j is None:
        return
    key = i, j
    v = table.setdefault(key, {})
    v[power] = v.get(power, 0) + sign
    if not v[power]:
        del v[power]
    if not v:
        del table[key]


def matrix(terms, m, n, b=None, order=0):
    data = []
    for (i, j), poly in terms.items():
        v = sum(c * (p**order if b is None else np.exp(1j*p*b))
                for p, c in poly.items())
        if v != 0:
            data.append((i, j, v))
    if not data:
        return sp.csr_matrix((m, n))
    ii, jj, a = zip(*data)
    # At zero, store derivatives divided by i^order.
    return sp.coo_matrix((np.asarray(a, dtype=float if b is None else complex), (ii, jj)),
                         shape=(m, n)).tocsr()


def shift(x, i, k=1):
    y = list(x)
    y[i] += k
    return tuple(y)


def phase(x, i):
    return 2*x[0] if i == 1 else 0


def qmul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return np.array([a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
                     a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e])


def qexp(t):
    return np.array([cos(t), 0., 0., sin(t)])


def qmjet(v, b, e):
    c = qexp(b*phase(*e)/2)
    x = v.get(e, 0j)
    a = np.array([0., x.real, x.imag, 0.])
    return (c, qmul(a, c), -abs(x)**2*c)


def invjet(m):
    return tuple(a*np.array([1,-1,-1,-1]) for a in m)


def muljet(a, b):
    return (qmul(a[0], b[0]),
            qmul(a[1], b[0])+qmul(a[0], b[1]),
            qmul(a[2], b[0])+qmul(a[0], b[2])+2*qmul(a[1], b[1]))


def calc(n):
    sites = list(product(range(n+1), repeat=4))
    omega = {x:k for k,x in enumerate(product(range(1,n), repeat=4))}
    inner = {}
    offsets = [0]
    for j in range(4):
        for x in sites:
            if x[j]<n and all(k==j or 0<x[k]<n for k in range(4)):
                inner[x,j]=len(inner)
        offsets.append(len(inner))
    m, a = len(inner), len(omega)
    H, W, V, D, L, d = {}, {}, {}, {}, {}, {}
    for (x,i), e in inner.items():
        p = phase(x,i)
        y = shift(x,i)
        add(d,e,omega.get(x),-1,0)
        add(d,e,omega.get(y),1,p)
    cols=[[] for _ in omega]
    rows=[[] for _ in inner]
    for (i,j), pp in d.items():
        for p,c in pp.items():
            rows[i].append((j,c,p))
            cols[j].append((i,c,p))
    for rel,table,sign in ((cols,W,1),(rows,D,-1)):
        for lst in rel:
            for i,c,p in lst:
                for j,f,q in lst:
                    add(table,i,j,c*f,sign*(p-q))

    for (x,i),e in inner.items():
        for k in range(4):
            if k==i:
                diag = int(x[i]>0) + int(x[i]<n-1)
            else:
                diag = 2
            add(L,e,e,diag,0)
            y = shift(x,k)
            p = phase(x,k)
            f = inner.get((y,i))
            add(L,e,f,-1,p)
            add(L,f,e,-1,-p)
    rng = np.random.default_rng(415017+n)
    vel = (rng.standard_normal(m)+1j*rng.standard_normal(m))/np.sqrt(m)
    orbit = dict(zip(inner,vel))
    angle = .137
    exact = 0.
    methods=0
    for x in sites:
        for i,j in combinations(range(4),2):
            if x[i]>=n or x[j]>=n:
                continue
            a0=(x,i)
            a1=(shift(x,i),j)
            a2=(shift(x,j),i)
            a3=(x,j)
            s=int(i==0 and j==1)
            edges=(a0,a1,a2,a3)
            if n<=5:
                jets=[qmjet(orbit,angle,e) for e in edges]
                exact-=muljet(muljet(jets[0],jets[1]),
                           muljet(invjet(jets[2]),invjet(jets[3])))[2][0]
                methods+=1
            inds = [inner.get(e) for e in edges]
            signs=[1,1,-1,-1]
            h=[0,phase(*a0),phase(*a3)+2*s,2*s]
            for l,I in enumerate(inds):
                for r,J in enumerate(inds):
                    sig=signs[l]*signs[r]
                    base=h[r]-h[l]
                    for T in (H,W):
                        if r==l:
                            add(T,I,J,sig/2,s)
                            add(T,I,J,sig/2,-s)
                        else:
                            add(T,I,J,sig,base+(1 if r<l else -1)*s)
                    if s:
                        add(V,I,J,sig*(2*(int(r>=2)-int(l>=2))
                             +int(r<l)-int(l<r)),0)
            if s:
                I,J=inner.get((x,i)),inner.get((shift(shift(x,i),j,-1),j))
                add(V,I,J,-2,0)
                add(V,J,I,2,0)
    if methods:
        h=matrix(H,m,m,angle)
        e=abs(np.vdot(vel,h@vel)-exact)
        assert e < 3e-13,(n,e,exact)
        dv=matrix(d,m,a,angle)
        assert abs((h@dv)).max()<2e-13
        assert abs((matrix(W,m,m,angle)-h-dv@dv.conj().T)).max()<2e-13
        assert abs((matrix(D,a,a,angle)-dv.conj().T@dv)).max()<2e-13
    ws = [matrix(W,m,m,order=k) for k in range(3)]
    ls = [matrix(L,m,m,order=k) for k in range(3)]
    ds = [matrix(D,a,a,order=k) for k in range(3)]
    v = matrix(V,m,m)
    assert (ws[0] - ls[0]).nnz==0
    assert (ws[1] - ls[1]-v).nnz==0
    assert (v+v.T).nnz==0
    # build inverses in the natural lexicographic order by the sine and cosine bases
    def inverse(j):
        mats=[]
        freqs=[]
        for i in range(4):
            if i==j:
                k=np.arange(n)
                b=(np.arange(n)+.5)[:,None]
                u=np.cos(pi*b*k/n)*np.sqrt(2/n)
                u[:,0]/=np.sqrt(2)
            else:
                k=np.arange(1,n)
                u=np.sin(pi*k[:,None]*k/n)*np.sqrt(2/n)
            freqs.append(4*np.sin(.5*pi*k/n)**2)
            mats.append(u)
        lam=sum(np.meshgrid(*freqs,indexing='ij',sparse=True)).ravel()
        basis=np.array([[1.]])
        for z in mats:
            basis=np.kron(basis,z)
        return (basis/lam)@basis.T
    def logsecond(mats,invs,blocks):
        out=0.
        for i,(a0,U) in enumerate(zip(blocks,invs)):
            sl=slice(a0,a0+len(U))
            assert np.max(abs(mats[0][sl,sl]@U-np.eye(len(U))))<3e-12
            out-=np.sum(mats[2][sl,sl].multiply(U.T))
            for j,(b0,T) in enumerate(zip(blocks,invs)):
                ss=slice(b0,b0+len(T))
                M=mats[1][sl,ss]
                if M.nnz==0:
                    continue
                z=M@T
                # -Tr(G iM G iM) = -Tr(G M G M^T)
                out-=np.sum((U@z)*M.toarray())
        return out
    wlist=[inverse(i) for i in range(4)]
    aW=logsecond(ws,wlist,offsets)
    aL=logsecond(ls,wlist,offsets)
    aD=logsecond(ds,[inverse(-1)],[0])
    spin=logsecond([ls[0],v,sp.csr_matrix(v.shape)],wlist,offsets)
    contact = (n-1)**4/4+(n-1)**3/3
    assert abs(aW-aL-spin+2*contact)<1e-8
    # The neutral U(1) block is diagonal in colour. Only cos(b) on 01 changes.
    return np.array([aW-2*aD-contact,aL-2*aD,spin,aW-aL-spin,-contact])/n**4


if __name__=='__main__':
    print('total, orbital, spin, charged contact, neutral contact')
    previous = None
    for n in range(2,8 if '--full' in sys.argv else 6):
        y=calc(n)
        slopes=None if previous is None else (y-previous)/log(n/(n-1))
        print(n, np.round(y,9), None if previous is None else np.round(slopes,6))
        previous=y
    print('dimensionless limits for slopes',
          8*np.array([-11,1,-12,0,0])/(24*pi*pi))
