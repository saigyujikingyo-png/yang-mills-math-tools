"""Check VE1 in right-invariant frames on S^3 x S^3, using integer polynomial jets.

Tests the Hessian commutations including the diagonal curvature and drift.
No Wilson-law simulation or numerical approximation of the weak limit.
"""
import numpy as np

# D_i acts by X -> e_i X. The nonzero entries for each row are +/- one.
B = np.array([
    [[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]],
    [[0,0,-1,0],[0,0,0,1],[1,0,0,0],[0,-1,0,0]],
    [[0,0,0,-1],[0,0,-1,0],[0,1,0,0],[1,0,0,0]]
], dtype=np.int64)
O = np.zeros((6,6,6),dtype=np.int64)
for i in range(6):
    k=3*(i//3)
    O[i,k:k+3,k:k+3] = -B[i%3,1:,1:]

# Monomials use a sorted tuple of variable indices. Work in ambient R^8,
# differentiating only along fields tangent to the unit spheres.
table = []
for i in range(6):
    offset=4*(i//3)
    t={}
    for x in range(4):
        col,=np.nonzero(B[i%3,x])[0]
        t[x+offset]=(int(col)+offset,int(B[i%3,x,col]))
    table.append(t)


def derive(p,i):
    q={}
    for key,w in p.items():
        for l,x in enumerate(key):
            if x in table[i]:
                y,c=table[i][x]
                a=tuple(sorted(key[:l]+(y,)+key[l+1:]))
                q[a]=q.get(a,0)+w*c
    return {m:c for m,c in q.items() if c}


def add(p,q,scale=1):
    for key,v in q.items():
        p[key]=p.get(key,0)+scale*v


def mult(p,q):
    r={}
    for a,w in p.items():
        for b,v in q.items():
            key=tuple(sorted(a+b))
            r[key]=r.get(key,0)+w*v
    return r


def jets(p,order):
    # Evaluate at the pair (1,1). J[i,j] = D_i D_j p.
    out=[np.zeros((6,)*k,dtype=np.int64) for k in range(order+1)]
    def recurse(q,index):
        out[len(index)][index]=sum(v for key,v in q.items() if all(x in (0,4) for x in key))
        if len(index)<order:
            for i in range(6):
                recurse(derive(q,i),(i,)+index)
    recurse(p,())
    return out


def hess(df,ddf):
    return ddf.T+np.einsum('jik,k->ij',O,df)


def comm(i,t):
    return O[i]@t-t@O[i]


def trial(rng):
    def poly():
        p={}
        for _ in range(18):
            k=int(rng.integers(1,5))
            key=tuple(sorted(int(x) for x in rng.integers(8,size=k)))
            p[key]=p.get(key,0)+int(rng.integers(-3,4))
        return p
    f,W=poly(),poly()
    beta=int(rng.integers(1,20))
    sigma=int(rng.integers(0,10))
    g={}
    add(g,f,sigma)
    for i in range(6):
        df=derive(f,i)
        add(g,derive(df,i),-1)
        add(g,mult(derive(W,i),df),-beta)
    _,dg,ddg=jets(g,2)
    answer=hess(dg,ddg)
    _,h,f2,f3,f4=jets(f,4)
    _,u,w2,w3=jets(W,3)
    H=hess(u,w2)
    T=hess(h,f2)
    assert np.array_equal(T,T.T) and np.array_equal(H,H.T)
    lt=np.zeros_like(T)
    nhH=np.zeros_like(T)
    for i in range(6):
        dt=hess(f2[i],f3[i])
        ddt=hess(f3[i,i],f4[i,i])
        lt-=ddt+2*comm(i,dt)+comm(i,comm(i,T))
        lt-=beta*u[i]*(dt+comm(i,T))
        nhH+=h[i]*(hess(w2[i],w3[i])+comm(i,H))
    rt=np.zeros_like(T)
    drift=np.zeros_like(T)
    eye=np.eye(3,dtype=np.int64)
    for a in (slice(3),slice(3,6)):
        rt[a,a]=np.trace(T[a,a])*eye-T[a,a]
        pair=np.outer(u[a],h[a])
        drift[a,a]=2*(u[a]@h[a])*eye-pair-pair.T
    got=lt+(4+sigma)*T-2*rt-beta*(H@T+T@H+nhH+drift)
    assert np.array_equal(got,answer),got-answer
    return np.array([np.any(rt),np.any(drift),np.any(T[:3,3:])],dtype=np.int64)


if __name__=='__main__':
    rng=np.random.default_rng(529004)
    counts=sum(trial(rng) for _ in range(32))
    print('VE1: 32 exact 6x6 checks. Nonzero curvature, drift, mixed blocks:',counts)
    assert min(counts)>0
