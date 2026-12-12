"""Third overlap of independent homology-matched walk soups, integer series."""
from mag import *
from visits import LIMIT
from walks import geometry
N=LIMIT//2+1
from pairs import E,V,series,PARITY,signmask,group,MINUS,UNSIGNED
from itertools import combinations
from audit import check_three
from math import comb
from time import monotonic

@lru_cache(None)
def classes(nu):
    # One of the three ordered marks is pinned by translation to an axis edge.
    seen=set()
    out={}
    def canonical(a,b,c):
        return a%3,*sorted((3*MINUS[b//3][a//3]+b%3,3*MINUS[c//3][a//3]+c%3))
    for a in range(3):
        for b,c in combinations([j for j in range(192) if j!=a],2):
            if (a,b,c) in seen:
                continue
            orbit={canonical(x,y,z) for v,e in group(nu)
                       for x,y,z in [(e[a],e[b],e[c]),(e[b],e[a],e[c]),(e[c],e[a],e[b])]}
            assert not orbit & seen and len(orbit)%3==0
            out[a,b,c]=len(orbit)*64//3
            seen.update(orbit)
    assert sum(out.values())==comb(192,3)
    return out


def three(nu):
    """No repeated edges, no vertices deleted."""
    bits=2+max(((2*i)**3*c).bit_length() for i,c in enumerate(UNSIGNED))
    lower=(1<<bits)-1
    half=1<<(bits-1)
    bias=sum(half<<(bits*i) for i in range(N))
    modulus=(1<<(bits*N))-1
    P=[[0]*64 for _ in V]
    Z=series(nu,(),packed=P,width=bits)[0]
    for i in range(64):
        for j in range(i):
            P[j][i]=P[i][j]
    terms=[((i,j,s),(j,i,s)) for (i,j,d),s in zip(E,signmask(nu))]
    def green(u,v):
        i,j,s=u
        h,k,w=v
        p=PARITY[i]^PARITY[h]
        return (w*P[j][h]<<((1-p)*bits))-((P[j][k]+s*w*P[i][h])<<bits)+(s*P[i][k]<<((2-p)*bits))
    # All Green numerators omit the denominator 1−z².
    diag=[4*(green(u,u)+(1<<bits)) for u,v in terms]
    @lru_cache(None)
    def blocks(a,b):
        return [(green(u,v),PARITY[u[0]]^PARITY[v[0]]) for u in terms[a] for v in terms[b]]
    @lru_cache(None)
    def cycles(a,b):
        U,V=blocks(a,b),blocks(b,a)
        return 2*sum((U[i][0]*V[j][0])<<(U[i][1]*bits) for i,j in ((0,0),(1,2),(2,1),(3,3)))
    def trace(a,b,c):
        U,V,W=blocks(a,b),blocks(b,c),blocks(c,a)
        return sum((((u*v)&modulus)*w)<<((x+y+z)//2*bits) for i in range(2) for j in range(2)
                for k in range(2) for u,x in [U[2*i+j]] for v,y in [V[2*j+k]] for w,z in [W[2*k+i]])
    poly=sum(sum(Z[j]*comb(i-j+2,2) for j in range(i+1))<<(i*bits) for i in range(N))
    for (a,b,c),sz in classes(nu).items():
        raw=((((diag[a]*diag[b])&modulus)+cycles(a,b))*diag[c]+cycles(a,c)*diag[b]+cycles(b,c)*diag[a]+
             2*(trace(a,b,c)+trace(a,c,b)))
        num=((raw&modulus)*poly)+bias
        seq=[((num>>(j*bits))&lower)-half for j in range(N)]
        assert all(abs(x)<=(2*j)**3*UNSIGNED[j] for j,x in enumerate(seq))
        if seq[2] and len({a%3,b%3,c%3})==2:
            assert seq[2]==4
            seq[2]=0
        yield (a,b,c),sz,seq


@lru_cache(None)
def third():
    W=[[0]*N for _ in range(N)]
    A=[0]*N
    adj=geometry()
    for nu in (0,1,3,7):
        sums=[0]*N
        for (a,b,c),sz,row in three(nu):
            sums=[x+sz*y for x,y in zip(sums,row)]
            scale=sz*comb(3,nu.bit_count())
            if b in adj[a] and c in adj[a] and c in adj[b]:
                A=[y+x*scale for y,x in zip(A,row)]
            for i,x in enumerate(row):
                if x:
                    a=scale*x
                    for j in range(2,i+1):
                        W[i][j]+=a*row[j]
        check_three(nu,sums)
    for i in range(N):
        for j in range(i+1):
            v=W[i][j]
            assert v>=0 and v%8==0
            W[i][j]=W[j][i]=v//8
    assert all(x>=0 for x in A)
    return W,[F(x,8*192) for x in A]


if __name__=='__main__':
    tic=monotonic()
    for nu in (0,1,3,7):
        print(nu,len(classes(nu)),round(monotonic()-tic,3),flush=True)
    W,A=third()
    assert W[2][2]==3072 and A[2]==0
    print('diag',*[W[i][i] for i in range(2,7)],'took',round(monotonic()-tic,3))

