"""Checks of (25), (29)-(34) with full gauge projection and all nonzero charges."""
from itertools import product,permutations
import math
import numpy as np
from sectors import qmul, q8, purity


def diagonal_cut():
    # Q8 on a two-edge oriented circle with vertices at both ends.
    # Basis = characters on holonomy, stored as integers with common norm 8.
    def ch(t,x):
        if t==4:
            return 2 if x==0 else -2 if x==4 else 0
        return (-1)**((t & (x%4)).bit_count())
    a = np.array([[[ch(t,qmul(x,y)) for y in range(8)] for x in range(8)] for t in range(5)],dtype=np.int64)
    flat=a.reshape(5,-1)
    assert np.array_equal(flat@flat.T,64*np.eye(5))
    # Compress a literal swap of the first edge into two gauge invariant copies.
    basis=np.einsum('ixy,juv->ijxyuv',a,a).reshape(25,-1)
    perm=basis.reshape(25,8,8,8,8).transpose(0,3,2,1,4).reshape(25,-1)
    comp=perm@basis.T
    target=np.zeros_like(comp)
    for t in range(5):
        target[6*t,6*t]=4096//(1 if t<4 else 4)
    assert np.array_equal(comp,target)
    return comp.size


def info(M,dims,S):
    pos = [i for i in range(len(dims)) if i in S]
    neg = [i for i in range(len(dims)) if i not in S]
    A=M.reshape(dims).transpose(pos+neg).reshape(math.prod(dims[i] for i in pos),-1)
    x = np.linalg.svd(A,compute_uv=False)**2
    z=x[x>1e-21]
    return -np.dot(z,np.log(z))


def geometry():
    zc=qc=rc=0
    cases = [(q8(e,m),[8,8]) for e,m in ((2,2),(4,4))]
    rng=np.random.default_rng(1573)
    for _ in range(2):
        U=rng.integers(1,8,size=(8,10))
        cases.append((U@U.T,[2,2,2]))
    for T,L in cases:
        M=np.array(T@T,dtype=float)
        M /= np.linalg.norm(M)
        k=len(L)
        all_sets = list(product([0,1],repeat=2*k))
        ent={s:info(M,L+L,{i for i,x in enumerate(s) if x}) for s in all_sets}
        for order in permutations(range(k)):
            def word(i,j):
                return tuple(int(v in order[:i]) for v in range(k))+tuple(int(v in order[:j]) for v in range(k))
            mat=np.array([[ent[word(i,j)] for j in range(k+1)] for i in range(k+1)])
            mixed=-np.diff(np.diff(mat,axis=0),axis=1)
            assert mixed.min()>-1e-11
            assert abs(mixed.sum()-2*mat[-1,0])<1e-11
            qc+=mixed.size
            Z=np.array([[purity(M,L+L,[i for i,v in enumerate(word(u,w)) if v])
                     for w in range(k+1)] for u in range(k+1)])
            # b(A) Gram needs S_{A^c}, not just the reversed index.
            H=np.array([[purity(M,L+L,[i for i,v in enumerate(word(u,w)) if v!=(i<k)])
                     for w in range(k+1)] for u in range(k+1)])
            Bg=(Z-H)/2
            p=Z[0,-1]
            assert np.linalg.eigvalsh(Bg).min()>-1e-11
            assert abs(np.trace(Bg[np.ix_([0,k],[0,k])])-(1-p))<1e-11
            assert np.diag(Bg).max()<=(1-p)/2+1e-11
            d=np.sqrt(np.maximum(0,np.diag(Z)[1:]+np.diag(Z)[:-1]-2*np.diag(Z,1)))
            assert d.sum()+1e-11>=math.sqrt(2*(1-p))
            zc+=1
            for grid in [np.arange(k),np.arange(k)**2,np.zeros(k,dtype=int)]:
                w=grid[-1]
                for delta in (1,2,7):
                    u=0.
                    cost=[0.,0.,0.]
                    for t in range(-delta,w+delta):
                        i,j,h=[int((grid<=s).sum()) for s in (t,t-delta,t+delta)]
                        u+=(Bg[i,i]+Bg[j,j]-2*Bg[i,j])/2
                        cost[0]+=mat[i,i]
                        cost[1]+=mat[i,j]
                        cost[2]+=mat[i,h]
                    assert (1-p)*delta*delta/(w+delta)-1e-11<=u<=(w+delta)*(1-p)+1e-11
                    if delta==w:
                        assert u<=w*(1-p)+1e-11
                    expected=(mixed*np.maximum(delta-np.abs(grid[:,None]-grid[None,:]),0)).sum()/2
                    assert abs((cost[1]+cost[2])/2-cost[0]-expected)<1e-10
                    rc+=1
    return dict(gram=zc,cmi=qc,line_integrals=rc)



def strips():
    rng=np.random.default_rng(26598)
    count=0
    for n in range(28):
        dims=(2,3,2,2,5)
        a=rng.normal(size=dims)
        a/=np.linalg.norm(a)
        def h(*args):
            return info(a,dims,set(args))
        S=h(0,1,2,3)
        losses=[]
        for i in range(2):
            A,B,C,D = [(i+j)%4 for j in range(4)]
            penalty=h(A,B,C)+h(A,C,D)-h(A,C)-S
            assert penalty>=-1e-10
            losses.append(h(A,B,C)-h(D)+h(A,C,D)-h(B)+h(A)+h(C)-h(A,C)-penalty-S)
        assert abs(sum(losses)) < 1e-11
        if abs(losses[0])>1e-5:
            count+=1
        y=np.linalg.svd(a.reshape(24,-1),compute_uv=False)**2
        for d in (1,16,128):
            low=sum(np.dot(y,(1-y)**j)/j for j in range(1,d+1))
            assert low<=S+1e-12 and S-low<=len(y)/(d+1)+1e-12
            for t in (.25,.5,.75):
                assert S-low<=(((1-t)/math.e)**(1-t))*sum(y**t)/((1-t)*d**(1-t))+1e-12
    return count


def collision():
    from fractions import Fraction as F
    # True two-state kernel with eigenvalues 1 and (1/4)^3.
    a=10**4
    v=(a,1)
    u=(1,-a)
    T=[[F(v[i]*v[j],1+a*a)+F(u[i]*u[j],64*(1+a*a)) for j in range(2)] for i in range(2)]
    K=T[0][0]+T[1][1]
    D=F(1)
    k=4
    M=2
    moment=F(1)
    for i in (1,1,0,0):
        z=sum(x*x for x in T[i])
        D*=T[i][i]/z
        p=[x*x/z for x in T[i]]
        m=sum(p[j]**2*K/T[j][j] for j in range(2))
        assert m <= K*T[i][i]/z
        moment*=1+(m-1)/M
    wrong=D*((1+(K-1)/M)**k-1)
    exact=D*((1+(K-1)/M)**k-(1-F(1,M))**k)
    upper=D*((1+K/M)**k-1)
    assert 2*wrong<moment-1<=exact<=upper
    return [int(q*1000) for q in (wrong,moment-1,exact,upper)]

def run():
    return dict(collision=collision(),swap_entries=diagonal_cut(),asymmetric=strips(),**geometry())


if __name__=="__main__":
    print(run())
