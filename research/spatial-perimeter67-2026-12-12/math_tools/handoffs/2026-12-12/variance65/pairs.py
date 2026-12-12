"""Signed second derivatives with zero, one or two deleted vertices."""
from collections import Counter
from functools import lru_cache
from itertools import permutations,product,combinations
from fractions import Fraction as F
from walks import V,E,DIR,signmask,ceilq,floorq,change_sign,geometry,kernel
from visits import LIMIT,series,penalty

LENGTH=LIMIT//2+1
UNSIGNED=series(0,())[0]
WIDTH=2+max((18336*(2*k)**2*v).bit_length() for k,v in enumerate(UNSIGNED))
PAD=1<<(WIDTH-1)
MASK=(1<<WIDTH)-1
BIAS=sum(PAD<<(j*WIDTH) for j in range(LENGTH))
PARITY=[sum(a)%2 for a in V]
INDEX={x:i for i,x in enumerate(V)}
MINUS=[[INDEX[tuple((a-b)%4 for a,b in zip(x,y))] for y in V] for x in V]
ALL=tuple(combinations(range(192),2))


def reduce_pair(a,b):
    return a%3,3*MINUS[b//3][a//3]+b%3


def rotation(perm,s):
    v=[INDEX[tuple(s[j]*x[perm[j]]%4 for j in DIR)] for x in V]
    es=[]
    for i,j,d in E:
        new=perm.index(d)
        es.append(3*v[i if s[new]==1 else j]+new)
    return v,es


@lru_cache(None)
def group(nu):
    return [rotation(p,s) for p in permutations(DIR)
            if all((nu>>p[d])%2==(nu>>d)%2 for d in DIR)
            for s in product((-1,1),repeat=3)]


@lru_cache(None)
def orbits(nu):
    reduced={}
    for i in DIR:
        for j in range(192):
            if i==j:
                continue
            reduced[i,j]=min(reduce_pair(e[a],e[b]) for v,e in group(nu)
                            for a,b in ((i,j),(j,i)))
    key={pair:reduced[reduce_pair(*pair)] for pair in ALL}
    count=Counter(key.values())
    assert sum(count.values())==18336
    return key,count


def deleted_orbits(nu):
    yield (),1
    yield (0,),64
    # Count *ordered* distinct deleted pairs by translation and signed axis permutations.
    reps=Counter(min(v[i] for v,e in group(nu)) for i in range(1,64))
    for j,n in sorted(reps.items()):
        yield (0,j),64*n


def stabilizer(nu,A):
    assert A and A[0]==0
    for v,e in group(nu):
        for a in A:
            offset=v[a]
            if set(A)=={MINUS[v[k]][offset] for k in A}:
                yield [3*MINUS[b//3][offset]+b%3 for b in e]


def configurations(nu,A):
    key,count=orbits(nu)
    if not A:
        for pair,z in count.items():
            yield pair,pair,z
        return
    stab=list(stabilizer(nu,A))
    ok=[i not in A and j not in A for i,j,d in E]
    seen=set()
    for a,b in ALL:
        if not ok[a] or not ok[b] or (a,b) in seen:
            continue
        part={(e[a],e[b]) if e[a]<e[b] else (e[b],e[a]) for e in stab}
        orbit=key[a,b]
        assert all(key[t]==orbit for t in part)
        seen.update(part)
        yield orbit,(a,b),len(part)
    assert len(seen)==sum(ok)*(sum(ok)-1)//2


def derivative_sums(nu,A):
    pack=[[0]*64 for _ in V]
    z=series(nu,A,packed=pack,width=WIDTH)[0]
    # Packed Z(t) / (1-t^2)^2.
    mult=sum(sum(z[j]*(k-j+1) for j in range(k+1))<<(k*WIDTH) for k in range(LENGTH))
    for i in range(64):
        for j in range(i):
            pack[j][i]=pack[i][j]
    terms=[((i,j,s),(j,i,s)) for (i,j,d),s in zip(E,signmask(nu))]
    def green(u,v):
        i,j,s=u
        h,k,w=v
        p=PARITY[i]^PARITY[h]
        return ((w*pack[j][h]<<((1-p)*WIDTH))
                -((pack[j][k]+s*w*pack[i][h])<<WIDTH)
                +(s*pack[i][k]<<((2-p)*WIDTH)))
    diag=[4*(green(u,u)+(1<<WIDTH)) for u,v in terms]
    out=Counter()
    for orbit,(a,b),m in configurations(nu,A):
        u=terms[a][0]
        t=diag[a]*diag[b]
        for v in terms[b]:
            p=PARITY[u[0]]^PARITY[v[0]]
            t+=(4*green(u,v)*green(v,u))<<(p*WIDTH)
        out[orbit]+=m*t
    for key in out:
        num=out[key]*mult+BIAS
        val=[((num>>(j*WIDTH))&MASK)-PAD for j in range(LENGTH)]
        assert all(abs(x)<=18336*(2*j)**2*UNSIGNED[j] for j,x in enumerate(val))
        out[key]=val
    return out


@lru_cache(None)
def second_moments(nu):
    key,count=orbits(nu)
    accum={k:[[0]*LENGTH for _ in range(3)] for k in count}
    for A,weight in deleted_orbits(nu):
        sums=derivative_sums(nu,A)
        for k,vs in sums.items():
            dest=accum[k][len(A)]
            for j,c in enumerate(vs):
                dest[j]+=weight*c
    for k,rows in accum.items():
        s=count[k]
        block=[]
        for j,(a,b,c) in enumerate(zip(*rows)):
            assert a%s==b%s==c%s==0
            n=2*j-64
            block.append((a//s,(n*a+b)//s,(n*n*a+(2*n+1)*b+c)//s))
        accum[k]=block
    return accum


def axis_map(nu):
    p=tuple(sorted(DIR,key=lambda j:0 if nu&(1<<j) else 1))
    return (1<<nu.bit_count())-1,rotation(p,(1,1,1))[1]


@lru_cache(None)
def exact_pair(h):
    maps=[axis_map(nu) for nu in range(8)]
    result={}
    for a,b in orbits(h)[1]:
        table=[]
        for nu,(m,e) in enumerate(maps):
            k=orbits(m)[0][tuple(sorted((e[a],e[b])))]
            table.append((change_sign(nu,h),second_moments(m)[k]))
        row=[]
        for j in range(LENGTH):
            vals=tuple(sum(s*r[j][k] for s,r in table) for k in range(3))
            assert all(v>=0 and v%8==0 for v in vals)
            x,y,z=(w//8 for w in vals)
            n=2*j
            assert x*z>=y*y and max(0,n-64)*x<=y and z<=max(0,n-4)*y
            row.append((x,y,z))
        result[a,b]=row
    return result


def pair_caps(t,rho,h):
    amount={}
    for pair,row in exact_pair(h).items():
        allw=sum((ceilq(kernel(t,nu)[2][pair]) if change_sign(nu,h)>0
                  else -floorq(kernel(t,nu)[2][pair])) for nu in range(8))/8
        head=sum(c[0]*t**(2*j) for j,c in enumerate(row))
        cap=sum(penalty(c,2*j,rho)*t**(2*j) for j,c in enumerate(row))
        assert allw>=head>=cap
        amount[pair]=ceilq(cap+(allw-head)*rho**(LIMIT+2-64))
    return amount


def close_far(t,rho,h):
    adj=geometry()
    amount=pair_caps(t,rho,h)
    return tuple(max(v for (i,j),v in amount.items() if (j in adj[i])==c) for c in (True,False))


if __name__=='__main__':
    from costs import constants
    from time import monotonic
    print('width',WIDTH,flush=True)
    for nu in (0,1,3,7):
        start=monotonic()
        print('sign',nu,'orbits',len(orbits(nu)[1]),'deleted groups',len(list(deleted_orbits(nu))),flush=True)
        second_moments(nu)
        print('done',round(monotonic()-start,2),flush=True)
    for b in map(F,['.736','.746','.75','.755']):
        t,rho,ts=constants(b)
        for h in (0,1,3,7):
            c,d=close_far(t,rho,h)
            print(float(b),h,'C,D',float(c),float(d),flush=True)
