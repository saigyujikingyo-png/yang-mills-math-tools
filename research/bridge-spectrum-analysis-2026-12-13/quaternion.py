"""Exact 1^3 x 16 Wilson transfer over Q8. All sectors. No eigensolver."""
from itertools import product, combinations
from fractions import Fraction as F
from math import prod
import numpy as np
from finite import quat


def sectors(b,full=None):
    # Matrix paid with integers. The common scalar is b^12 * 8^4 on the transfer.
    assert isinstance(b,int) and 1<b<=12
    m,iv,u=quat()
    u=u.astype(int)
    group=range(8)
    def orbit(z):
        return min(tuple(m[m[t,list(z)],iv[t]]) for t in group)
    states=list(product(group,repeat=3))
    index={z:orbit(z) for z in states}
    reps=sorted(set(index.values()))
    assert len(reps)==176
    size={x:i for i,x in enumerate(reps)}
    multiplicity=[sum(y==x for y in index.values()) for x in reps]
    v=np.array(reps)
    cs=np.zeros(len(v),int)
    for i,j in combinations(range(3),2):
        a,c=v[:,i],v[:,j]
        cs+=1-u[m[m[a,c],iv[m[c,a]]]]
    D=np.asarray(multiplicity)*b**(6-cs)
    G=np.zeros((len(v),len(v)),int)
    for z in group:
        w=m[m[z,v],iv[z]]
        ce=(1-u[m[v[:,None,:],iv[w][None,:,:]]]).sum(-1)
        G+=b**(6-ce)
    assert np.array_equal(G.T,G)
    M=(G*D).astype(object)
    if full is not None:
        full.update(M=M,reps=reps)
    signs=list(product([0,1],repeat=3))
    shift=[[size[index[tuple(x^(4*t) for x,t in zip(row,tau))]] for tau in signs]
           for row in reps]
    count=0
    check=[]
    for mask in signs:
        phase=[(-1)**sum(x*y for x,y in zip(mask,tau)) for tau in signs]
        # One signed column for each compatible orbit under Z2^3.
        ix,columns=[],[]
        for j,y in enumerate(shift):
            if min(y)!=j:
                continue
            col=dict(zip(y,phase))
            if any(col[x]!=s for x,s in zip(y,phase)):
                continue
            ix.append(j)
            columns.append([col.get(i,0) for i in range(len(reps))])
        S=np.asarray(columns,dtype=object).T
        W=S.T@(D[:,None]*S)
        d=W.diagonal().copy()
        assert np.array_equal(W,np.diag(d)) and min(d)>0
        A=M[ix,:]@S
        assert np.array_equal(M@S,S@A)
        assert np.array_equal(d[:,None]*A,A.T*d)
        count+=len(ix)
        # Product of scalar parts, one factor for each selected spatial link.
        obs=np.array([prod(int(u[x]) for x,q in zip(row,mask) if q) for row in v],
                     dtype=object)
        assert np.array_equal(S@obs[ix],obs)
        check.append(A.trace())
        yield A,d,obs[ix]
    # Independent 1^4 plaquette sum.
    direct=sum(b**int(sum(1+u[m[m[x,y],iv[m[y,x]]]] for x,y in combinations(row,2)))
               for row in product(group,repeat=4))
    assert count==len(reps) and sum(check)==direct


def invert(H):
    n=len(H)
    X=[[F(int(x)) for x in row]+[F(int(i==j)) for j in range(n)]
       for i,row in enumerate(H)]
    for j in range(n):
        p=X[j][j]
        assert p>=0
        if p==0:
            return None
        X[j]=[x/p for x in X[j]]
        for i in range(n):
            if i!=j:
                X[i]=[u-X[i][j]*v for u,v in zip(X[i],X[j])]
    return np.array([row[n:] for row in X],dtype=object)


def scale(q):
    return int(q*10**10//1)


def optimal(table,boost=None):
    """Select disjoint consecutive blocks. table[j][i] = captured mass at i,
    normalized before inserting j. The maximization keeps exact rationals."""
    best=[F(1)]
    path=[[]]
    for j,v in enumerate(table):
        candidates=[]
        for k in range(j+1):
            if k==j:
                t=v[j]**(2**j) if boost is None else boost[j]
            else:
                e=(2**k)*(1-v[k])+sum(2**(l-1)*(1-v[l]) for l in range(k+1,j+1))
                t=max(F(0),(1-e)/(1+e))
            candidates.append((best[k]*t,path[k]+[[k,j]]))
        value,blocks=max(candidates)
        best.append(value)
        path.append(blocks)
    return best[-1],path[-1]


def experiments(b):
    z=y=0
    blocks=[]
    sizes=[]
    for A,d,w in sectors(b):
        sizes.append(len(w))
        B=A
        for _ in range(4):
            B=B@B
        z+=B.trace()
        y+=(B*B.T).sum()
        h=[]
        v=w
        for _ in range(28):
            h.append(int((w*d)@v))
            v=A@v
        blocks.append(h)
    assert all(type(x) is int for x in (y,z))
    def plan(r,ranks):
        # Ranks per sector at s=16,8,4,2,1.
        E=[F(z)]*5
        roots=[]
        sizes=[0]*5
        sums=[F(0) for _ in range(5)]
        pair=[F(0) for _ in range(5)]
        saved=[[F(0) for _ in range(i+1)] for i in range(5)]
        for h in blocks:
            invs={}
            def H(a,l):
                return np.asarray([[h[2*r+a+i+j] for j in range(l)] for i in range(l)],dtype=object)
            for k in range(1,max(ranks)+1):
                R=invert(H(0,k))
                if R is None:
                    break
                invs[k]=R
            rr=[min(l,len(invs)) for l in ranks]
            for j,l in enumerate(rr):
                sizes[j]+=l
                kept=(H(16,l)*invs[l]).sum()
                E[j]-=kept
                saved[4][j]+=kept
            B=H(1,rr[-1])
            pair[4]+=(B@invs[rr[-1]]@H(15,rr[-1])@invs[rr[-1]]).trace()
            for i in range(4,0,-1):
                l=rr[i-1]
                raw=B@invs[rr[i]]@B
                powered=raw
                for _ in range(i-1):
                    powered=powered@invs[rr[i]]@powered
                sums[i-1]+=(powered*invs[rr[i]]).sum()
                for j in range(i):
                    a=rr[j]
                    saved[i-1][j]+=(powered[:a,:a]*invs[a]).sum()
                B=raw[:l,:l]
                if i>1:
                    rest=raw
                    for _ in range(i-2):
                        rest=rest@invs[rr[i]]@rest@invs[rr[i]]@raw
                    pair[i-1]+=(B@invs[l]@rest[:l,:l]@invs[l]).trace()
                else:
                    pair[0]+=(B*invs[l]).sum()
            roots.append(B[0,0]*invs[1][0,0])
        e=[x/z for x in E]
        assert all(0<=a<=1 for a in e)
        assert all(a>=b for a,b in zip(e,e[1:]))
        eps=sum(q*a for q,a in zip([1,1,2,4,8],e))
        floor=max(F(0),(1-eps)/(1+eps))
        retained=sum(roots)/z
        purity=F(y,z*z)
        model=sum(a*a for a in roots)/sum(roots)**2
        lower=floor**2*model
        sums[4]=F(z)
        table=[[a/s for a in row] for row,s in zip(saved,sums)]
        for j,v in enumerate(table):
            assert (sums[j-1] if j else sum(roots))/sums[j]<=v[j]<=1
            assert v[j]**(2**j)<=(sums[j-1] if j else sum(roots))/sums[j]
        improved,path=optimal(table)
        triple=[v[j]*(f/s/v[j])**(2**j-1)
                for j,(v,f,s) in enumerate(zip(table,pair,sums))]
        for j,(u,f,s) in enumerate(zip(triple,pair,sums)):
            assert table[j][j]**2<=f/s<=table[j][j]
            assert table[j][j]**(2**j)<=u<=(sums[j-1] if j else sum(roots))/s
        fifth,path2=optimal(table,triple)
        assert improved<=fifth<=retained
        extra=improved**2*model
        assert 0<=floor<=improved<=retained<=1 and extra<=purity
        assert 0<=lower<=purity and sum(a*a for a in roots)<=y
        return dict(r=r,ranks=sizes,leak=[scale(a) for a in e],
                    eps=scale(eps),retained=scale(retained),compressed=scale(model),
                    certified=scale(lower),adaptive=scale(extra),plan=path,two=scale(fifth**2*model),plan2=path2,exact=scale(purity))
    rows=[plan(r,rank) for r in (1,2,3) for rank in ((1,)*5,(1,2,3,3,3))]

    assert all(a["certified"]<c["certified"] for a,c in zip(rows[::2],rows[1::2]))
    return dict(b=b,dimensions=sizes,Z16=str(z),Z32=str(y),rows=rows)


def verify():
    return [experiments(10),experiments(12)]


if __name__=="__main__":
    for run in verify():
        print(run["b"],run["dimensions"])
        for row in run["rows"]:
            print(row)
