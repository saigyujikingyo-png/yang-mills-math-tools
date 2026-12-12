"""Unrestricted fourth electric occupancy moment with adjacency split."""
from interpolate import F
from functools import lru_cache
from itertools import combinations,permutations
from math import comb
from pairs import E,V,MINUS,PARITY,signmask,group,series
from time import monotonic
from matching import grid_checks
from triple import three
from wedges import price as matched



def classes(nu):
    shift=[[3*MINUS[x//3][i]+x%3 for x in range(192)] for i in range(64)]
    seen=bytearray(3*192**3)
    count=0
    group_maps=[m for v,m in group(nu)]
    for a in range(3):
        for b,c,d in combinations([e for e in range(192) if e!=a],3):
            if seen[((192*a+b)*192+c)*192+d]:continue
            hits=0
            for e in group_maps:
                f,g,h,k=e[a],e[b],e[c],e[d]
                for x,y,z,w in ((f,g,h,k),(g,f,h,k),(h,f,g,k),(k,f,g,h)):
                    row=shift[x//3]
                    i,j,l=sorted((row[y],row[z],row[w]))
                    key=((192*(x%3)+i)*192+j)*192+l
                    if not seen[key]:
                        hits+=1
                        seen[key]=1
            assert hits>0
            count+=hits*16
            yield (a,b,c,d),hits*16
    assert count==comb(192,4)==16*sum(seen)


def marked(nu,limit,power):
    N=limit//2+1
    unsigned=series(0,(),limit)[0]
    bits=2+max(((2*i)**power*v).bit_length() for i,v in enumerate(unsigned))
    low=(1<<bits)-1
    half=1<<(bits-1)
    bias=sum(half<<(bits*i) for i in range(N))
    mask=(1<<(bits*N))-1
    P=[[0]*64 for _ in V]
    Z=series(nu,(),limit,packed=P,width=bits)[0]
    for i in range(64):
        for j in range(i):
            P[j][i]=P[i][j]
    terms=[((i,j,s),(j,i,s)) for (i,j,d),s in zip(E,signmask(nu))]
    def green(u,v):
        i,j,s=u
        h,k,w=v
        p=PARITY[i]^PARITY[h]
        g=((w*P[j][h]<<((1-p)*bits))-((P[j][k]+s*w*P[i][h])<<bits)
              +(s*P[i][k]<<((2-p)*bits)))
        if u==v:g+=1<<bits
        if i==k and j==h:g-=s
        return (g<<((p&PARITY[i])*bits))&mask
    @lru_cache(None)
    def matrix(a,b):
        return tuple(green(u,v) for u in terms[a] for v in terms[b])
    def mul(M,T):
        a,b,c,d=M
        e,f,g,h=T
        return ((a*e+b*g)&mask,(a*f+b*h)&mask,(c*e+d*g)&mask,(c*f+d*h)&mask)
    def trace(U,V):
        return (U[0]*V[0]+U[1]*V[2]+U[2]*V[1]+U[3]*V[3])&mask
    return N,unsigned,bits,low,half,bias,mask,Z,matrix,mul,trace


def fourth(nu,limit):
    N,unsigned,bits,low,half,bias,mask,Z,matrix,mul,trace=marked(nu,limit,4)
    poly=sum(sum(Z[j]*comb(i-j+3,3) for j in range(i+1))<<(i*bits) for i in range(N))
    diag=[2*(matrix(a,a)[0]+matrix(a,a)[3]) for a in range(192)]
    @lru_cache(None)
    def pair(a,b):
        return 2*trace(matrix(a,b),matrix(b,a))
    @lru_cache(20000)
    def part(a,b,c):
        return mul(matrix(a,b),matrix(b,c))
    @lru_cache(20000)
    def triangle(a,b,c):
        return 4*trace(part(a,b,c),matrix(c,a))
    for q,sz in classes(nu):
        a,b,c,d=q
        aa,bb,cc,dd=diag[a],diag[b],diag[c],diag[d]
        raw=aa*bb*cc*dd
        for i,j,k,l in ((a,b,c,d),(a,c,b,d),(a,d,b,c)):
            ij,kl=pair(i,j),pair(k,l)
            raw+=ij*(kl+((diag[k]*diag[l])&mask))+kl*((diag[i]*diag[j])&mask)
        raw+=aa*triangle(b,c,d)+bb*triangle(a,c,d)+cc*triangle(a,b,d)+dd*triangle(a,b,c)
        raw+=4*(trace(part(a,b,c),part(c,d,a))
                +trace(part(a,b,d),part(d,c,a))+trace(part(a,c,b),part(b,d,a)))
        num=((raw&mask)*poly)+bias
        seq=[((num>>(j*bits))&low)-half for j in range(N)]
        assert all(abs(x)<=(2*j)**4*unsigned[j] for j,x in enumerate(seq))
        if seq[2] and len({a%3 for a in q})==2:
            assert seq[2]==4
            seq[2]=0
        yield q,sz,seq


def faces():
    adj,loops=grid_checks(True)
    P=[l for l in loops[4] if len({x%3 for x in l})==2]
    area={}
    rim={}
    assert len(P)==192
    for p in P:
        rim[p]=set().union(*(adj[e] for e in p))-p
        assert len(rim[p])==28
        for a,b in combinations(p,2):
            assert (a,b) not in area
            area[a,b]=area[b,a]=p
    return area,rim


@lru_cache(None)
def evaluate(limit):
    N=limit//2+1
    costs=[[[0]*N for _ in range(N)] for _ in range(7)]
    test=[[0]*N for _ in range(N)]
    area,rim=faces()
    mixed={(a,k-a):[0]*N for k in (3,4) for a in range(2,k+1)}
    def add(q,z,scale):
        cells={area[e] for e in combinations(q,2) if e in area}
        for p in cells:
            i=len(p.intersection(q))
            j=len(rim[p].intersection(q))
            if i+j==len(q):
                w=mixed[i,j]
                for k,x in enumerate(z[:N]):w[k]+=x*scale
    adj=[{b for b,e in enumerate(E) if set(e[:2])&set(f[:2])} for f in E]
    for nu in (0,1,3,7):
        sums=[0]*N
        multiplicity=comb(3,nu.bit_count())
        for q,sz,z in three(nu):
            add(q,z,sz*multiplicity)
        for q,sz,z in fourth(nu,limit):
            add(q,z,sz*multiplicity)
            a,b,c,d=q
            h=int(b in adj[a] and d in adj[c])+int(c in adj[a] and d in adj[b])+int(d in adj[a] and c in adj[b])
            degree=sum(b in adj[a] for a,b in combinations(q,2))
            W=costs[degree]
            for i,x in enumerate(z):
                if not x:continue
                sums[i]+=sz*x
                y=sz*comb(3,nu.bit_count())*x
                for j in range(2,i+1):
                    W[i][j]+=y*z[j]
                    if h:test[i][j]+=h*y*z[j]
        assert sums[2]==4*16*(3-2*nu.bit_count())
        assert sums[3]==15*series(nu,(),6)[0][3]
    for W in costs:
        for i in range(N):
            for j in range(i+1):
                val=W[i][j]
                assert val>=0 and val%8==0
                W[i][j]=W[j][i]=val//8
    assert sum(W[2][2] for W in costs)==48*16
    other=matched(limit)
    assert all(test[i][j]==8*other[i][j] for i in range(N) for j in range(i+1))
    assert all(x>=0 and x%(8*192)==0 for seq in mixed.values() for x in seq)
    return costs,{k:[x//(8*192) for x in seq] for k,seq in mixed.items()}


def price(limit):
    return evaluate(limit)[0]


if __name__=='__main__':
    start=monotonic()
    M=price(32)
    print('classes',*[sum(1 for _ in classes(nu)) for nu in (0,1,3,7)])
    print('fourth diagonal',*[sum(W[j][j] for W in M) for j in range(2,6)])
    print('time',monotonic()-start)
