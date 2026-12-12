"""First two moments of N-V by exact signed deletion series."""
from itertools import product
from functools import lru_cache
from fractions import Fraction as F
from walks import V,E,DIR,signmask,change_sign,ceilq,kernel,degrees

LIMIT=78


def series(nu,deleted,limit=LIMIT,packed=None,width=None):
    assert limit%2==0
    gone=set(deleted)
    # Pack each integer row of P_n in balanced base 2^bits.
    # |P_n(i,j)| <= 7^n by the recurrence 6*7+5 <= 7^2.
    bits=3*limit+2
    mask=(1<<bits)-1
    pad=1<<(bits-1)
    def get(row,j):
        return ((row>>(bits*j))&mask)-pad
    adj=[[] for i in V]
    dirs=[[] for _ in DIR]
    for (i,j,d),s in zip(E,signmask(nu)):
        if i in gone or j in gone:
            continue
        adj[i].append((j,s))
        adj[j].append((i,s))
        dirs[d].append((i,j,s))
    bias=sum(pad<<(bits*i) for i in range(64))
    previous=[0]*64
    current=[1<<(bits*i) for i in range(64)]
    rec=[(i,len(r)-1,r) for i,r in enumerate(adj) if i not in gone]
    cross=[[] for _ in DIR]
    diag=[[] for _ in DIR]
    if packed is not None:
        parity=[sum(p)%2 for p in V]
        cols=[[j for j in range(i+1) if parity[i]^parity[j]==p] for p in (0,1) for i in range(64)]
    # Record P_n at odd off-diagonal and even diagonal slots.
    for n in range(limit):
        padded=[a+bias for a in current]
        if packed is not None:
            off=width*(n//2)
            for i,a in enumerate(padded):
                row=packed[i]
                for j in cols[64*(n%2)+i]:
                    row[j]+=get(a,j)<<off
        if n%2:
            for d,r in enumerate(dirs):
                cross[d].append(sum(s*get(padded[i],j) for i,j,s in r))
        else:
            c=[get(a,i) for i,a in enumerate(padded)]
            for d,r in enumerate(dirs):
                diag[d].append(sum(c[i]+c[j] for i,j,s in r))
        nxt=[0]*64
        for i,d,r in rec:
            nxt[i]=sum(current[j] if s==1 else -current[j] for j,s in r)-d*previous[i]
        previous,current=current,nxt
    # Directional log derivative, then ordinary generating functions.
    L=[[0] for _ in DIR]
    total=[1]
    moments=[[0] for _ in DIR]
    for m in range(1,1+limit//2):
        for d in DIR:
            v=cross[d][m-1]-diag[d][m-1]+(cross[d][m-2] if m>=2 else len(dirs[d]))
            L[d].append(L[d][-1]+4*v)
            moments[d].append(sum(L[d][m-k]*a for k,a in enumerate(total)))
        z,r=divmod(sum(row[m] for row in moments),2*m)
        assert r==0
        total.append(z)
    return [total]+moments


@lru_cache(None)
def moments(nu):
    assert nu in (0,1,3,7)
    base=series(nu,())
    single=series(nu,(0,))
    pair=[[0]*len(row) for row in base]
    for v in product(range(3),repeat=3):
        if v==(0,0,0):
            continue
        tab=series(nu,(0,V.index(v)))
        scale=2**v.count(1)
        for dst,src in zip(pair,tab):
            for j,w in enumerate(src):
                dst[j]+=w*scale
    plain,dirs=degrees(nu,LIMIT)
    assert base[0]==plain[::2]
    assert base[1:]==[[64*y for y in row[::2]] for row in dirs]
    out=[]
    for j in range(4):
        row=[]
        for k,u in enumerate(base[j]):
            v,w=64*single[j][k],64*pair[j][k]
            n=2*k-64
            row.append((u,n*u+v,n*n*u+(2*n+1)*v+w))
        out.append(row)
    return out


def representative(nu):
    order=sorted(DIR,key=lambda j:0 if nu&(1<<j) else 1)
    return (1<<nu.bit_count())-1,[0]+[1+order.index(j) for j in DIR]


@lru_cache(None)
def exact(h):
    ans=[]
    for d in range(4):
        rows=[]
        for nu in range(8):
            rep,order=representative(nu)
            rows.append((change_sign(nu,h),moments(rep)[order[d]]))
        col=[]
        for i in range(1+LIMIT//2):
            c=tuple(sum(s*r[i][k] for s,r in rows) for k in range(3))
            assert all(t>=0 and t%8==0 for t in c)
            a,b,v=(t//8 for t in c)
            n=2*i
            assert v*a>=b*b and b>=max(0,n-64)*a and v<=max(0,n-4)*b
            col.append((a,b,v))
        ans.append(col)
    return ans


def penalty(row,n,rho):
    a,b,c=row
    l=max(0,n-64)
    u=b-l*a
    v=c-2*l*b+l*l*a
    if u==0:
        assert v==0
        return a*rho**l
    k=v//u
    assert k>=1 and v>=k*u
    # Match masses at l, l+k, l+k+1.
    w=F((k+1)*u-v,k)
    z=F(v-k*u,k+1)
    assert a>=w+z and min(w,z)>=0
    return rho**l*(a-w-z+w*rho**k+z*rho**(k+1))


def paid(t,rho,h):
    # M and max direction E.  Use the unweighted determinant for the remaining tail.
    full=[]
    for nu in range(8):
        z,d1,d2=kernel(t,nu)
        full.append([z-1]+[64*k for k in d1])
    upper=[]
    for d,row in enumerate(exact(h)):
        allw=sum(change_sign(nu,h)*r[d] for nu,r in enumerate(full))/8
        head=sum(c[0]*t**(2*j) for j,c in enumerate(row[1:],1))
        cap=sum(penalty(c,2*j,rho)*t**(2*j) for j,c in enumerate(row[1:],1))
        tail=allw-head
        assert tail>=0 and cap<=head
        upper.append(ceilq(cap+tail*rho**(LIMIT+2-64)))
    return upper[0],ceilq(max(upper[1:])/64)


if __name__=='__main__':
    from costs import constants
    from walks import caps
    for b in map(F,['.726','.736','.746']):
        t,rho,ts=constants(b)
        for j,(M,E0,C,D) in enumerate(caps(t)):
            h=(1<<j)-1
            m,e=paid(t,rho,h)
            print(float(b),h,'M,E',*[round(float(k),6) for k in (M,E0,m,e,m/M,e/E0)],flush=True)
