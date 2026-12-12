"""An exact fourth moment restricted to two disjoint adjacent pairs of edges."""
from interpolate import F
from functools import lru_cache
from itertools import combinations,permutations
from math import comb
from pairs import E,V,MINUS,PARITY,signmask,group,series
from time import monotonic


def wedges():
    incidence=[[] for i in V]
    for a,(i,j,d) in enumerate(E):
        incidence[i].append(a)
        incidence[j].append(a)
    out=[[(i,*q) for q in combinations(row,2)] for i,row in enumerate(incidence)]
    assert len(out)==64 and all(len(x)==15 for x in out)
    return out


@lru_cache(None)
def classes(nu):
    def reduce(p,q):
        i,a,b=p
        j,c,d=q
        def shift(x):
            return 3*MINUS[x//3][i]+x%3
        return (*sorted((shift(a),shift(b))),MINUS[j][i],*sorted((shift(c),shift(d))))
    W=wedges()
    seen=set()
    out=[]
    for _,a,b in W[0]:
        for row in W:
            for j,c,d in row:
                if len({a,b,c,d})<4 or (a,b,j,c,d) in seen:continue
                part=set()
                for v,e in group(nu):
                    p=v[0],e[a],e[b]
                    q=v[j],e[c],e[d]
                    part.add(reduce(p,q))
                    part.add(reduce(q,p))
                assert not seen&part
                seen.update(part)
                out.append(((a,b,c,d),32*len(part)))
    assert sum(m for q,m in out)==comb(960,2)-192*comb(10,2)
    return out


def cycles4():
    subsets=[]
    for p in permutations(range(4)):
        left=set(p)
        q=[]
        while left:
            j=min(left)
            cycle=[]
            while j in left:
                left.remove(j)
                cycle.append(j)
                j=p[j]
            q.append(tuple(cycle))
        subsets.append(tuple(q))
    return subsets


def fourth(nu,limit,perms):
    N=limit//2+1
    unsigned=series(0,(),limit)[0]
    bits=2+max(((2*i)**4*v).bit_length() for i,v in enumerate(unsigned))
    low=(1<<bits)-1
    half=1<<(bits-1)
    bias=sum(half<<(bits*i) for i in range(N))
    mask=(1<<(bits*N))-1
    P=[[0]*64 for _ in V]
    Z=series(nu,(),limit,packed=P,width=bits)[0]
    for i in range(64):
        for j in range(i):
            P[j][i]=P[i][j]
    poly=sum(sum(Z[j]*comb(i-j+3,3) for j in range(i+1))<<(i*bits) for i in range(N))
    terms=[((i,j,s),(j,i,s)) for (i,j,d),s in zip(E,signmask(nu))]
    def green(u,v):
        i,j,s=u
        h,k,w=v
        p=PARITY[i]^PARITY[h]
        g=((w*P[j][h]<<((1-p)*bits))-((P[j][k]+s*w*P[i][h])<<bits)
              +(s*P[i][k]<<((2-p)*bits)))
        if u==v:g+=1<<bits
        return (g<<((p&PARITY[i])*bits))&mask
    @lru_cache(None)
    def matrix(a,b):
        return tuple(green(u,v) for u in terms[a] for v in terms[b])
    def mul(M,T):
        a,b,c,d=M
        e,f,g,h=T
        return ((a*e+b*g)&mask,(a*f+b*h)&mask,(c*e+d*g)&mask,(c*f+d*h)&mask)
    @lru_cache(20000)
    def factor(word):
        m=matrix(word[-1],word[0])
        for a,b in zip(word,word[1:]):m=mul(m,matrix(a,b))
        return (2*(m[0]+m[3]))&mask
    for q,sz in classes(nu):
        raw=0
        for part in perms:
            val=1
            for word in part:
                val=(val*factor(tuple(q[k] for k in word)))&mask
            raw+=val
        num=((raw&mask)*poly)+bias
        seq=[((num>>(j*bits))&low)-half for j in range(N)]
        assert all(abs(x)<=(2*j)**4*unsigned[j] for j,x in enumerate(seq))
        if seq[2] and len({a%3 for a in q})==2:
            assert seq[2]==4
            seq[2]=0
        yield q,sz,seq


@lru_cache(None)
def price(limit):
    N=limit//2+1
    costs=[[0]*N for _ in range(N)]
    perms=cycles4()
    for nu in (0,1,3,7):
        sums=[0]*N
        for q,sz,z in fourth(nu,limit,perms):
            for i,x in enumerate(z):
                if not x:continue
                sums[i]+=sz*x
                y=sz*comb(3,nu.bit_count())*x
                for j in range(2,i+1):
                    costs[i][j]+=y*z[j]
        check_low(nu,sums)
    for i in range(N):
        for j in range(i+1):
            val=costs[i][j]
            assert val>=0 and val%8==0
            costs[i][j]=costs[j][i]=val//8
    assert costs[2][2]==2*48*16
    return costs


def check_low(nu,values):
    # For any simple n-cycle each unordered pair of disjoint adjacent turns
    # is counted once. Winding four-cycles only are retained.
    assert values[2]==4*16*2*(3-2*nu.bit_count())
    assert values[3]==9*series(nu,(),6)[0][3]


if __name__=='__main__':
    start=monotonic()
    M=price(34)
    print('classes',*[len(classes(nu)) for nu in (0,1,3,7)])
    print('fourth diagonal',*[M[j][j] for j in range(2,6)])
    print('time',monotonic()-start)
