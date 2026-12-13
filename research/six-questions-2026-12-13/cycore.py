"""Integer interval proof for a fractional real-axis consistency test. No floats."""
from fractions import Fraction as F
from math import isqrt
from hashlib import sha256
from functools import lru_cache

# All integer arguments and results in the interval solver are scaled by Q.
Q=1<<184

def floor(x):
    return (x*Q).__floor__()
def ceil(x):
    return (x*Q).__ceil__()
def prod(a,b):
    return a*b//Q
def mul(a,b):
    return (a*b+Q-1)//Q
def div(a,b):
    return (a*Q+b-1)//b

@lru_cache(maxsize=160000)
def power(x,n):
    """x^(n/16), for x >= 0, both enclosures."""
    if x<0 or not 0<=n<=48:
        raise ValueError((x,n))
    a=b=Q
    lo=hi=x
    for j in range(n//16):a,b=prod(a,x),mul(b,x)
    for j in (8,4,2,1):
        if not (n%(2*j)):break
        lo=isqrt(lo*Q)
        hi=isqrt(hi*Q)+1
        if n&j:a,b=prod(a,lo),mul(b,hi)
    return a,b

def phi(d,z,j,upper):
    """[1−(1−d)^j−(z+d)^j+z^j]/(j d), j in sixteenths."""
    if not 0<d<Q or z<0:raise ArithmeticError("phi domain")
    num=Q-power(Q-d,j)[not upper]-power(d+z,j)[not upper]+power(z,j)[upper]
    den=d*j
    return (num*16*Q+(den-1 if upper else 0))//den

# Fractions of the auxiliary period. 32/16 is the reference column.
DEFAULT=(17,18,19,20,21,22,23,24,25,26,28,30,32,36,40)
class Triangles:
    def __init__(self,L,V,d0,D,tails,js=DEFAULT):
        if not 0<L<=V<=1 or not 0<d0<D<1 or 32 not in js or not all(
                16<j<48 and j in tails and tails[j]>=0 for j in js):
            raise ValueError("initial enclosure")
        self.start=(floor(L),ceil(V),floor(d0),ceil(D))
        self.js=js
        self.mass={j:ceil(w) for j,w in tails.items()}
        self.small={j:power(self.mass[16],j)[1] for j in js}
        # Ratios d_i/d. 1−(1−d)^a≥min(a,1)d. Upper ratios from convexity.
        self.low={i:(Q if i==32 else min(Q,Q*(i*i-256)//(32*i))) for i in js}
        self.high={i:max(Q,Q*(i-16)//16) for i in js}
        if self.start[2]<=0 or not self.low:raise ValueError('precision')

    def reject(self,l,u,h,t,stages=3):
        J=self.js
        a,b=self.low,self.high
        left={i:power(l,i)[0] for i in J}
        right={i:power(u,i)[1] for i in J}
        for stage in range(stages):
            R={i:prod(h,a[i]) for i in J}
            S={i:mul(t,b[i]) for i in J}
            if min(R.values())<=0 or max(S.values())>=Q:
                raise ArithmeticError("invalid range for d_i")
            lo={};hi={};pos={};neg={}
            for i in J:
                p=self.small[i]
                z=right[i]+S[i]
                for j in J:
                    if i==j:continue
                    lo[i,j]=max(0,phi(S[i],right[i],j,False))
                    hi[i,j]=phi(R[i],left[i],j,True)
                    if hi[i,j]<=0:
                        # Discard only nonphysical ranges with a separate proof; do not use this here.
                        return None
                    pos[i,j]=mul(power(z+p,j-16)[1],p)
                    neg[i,j]=mul(power(z,j-16)[1],self.mass[i])
            # E[i,j] bounds the positive error in A_ij * r_i - A_ji * r_j,
            # multiplied by the real i. r_i=d_i/(i*d).
            E={(i,j):div(pos[i,j]+(i*neg[j,i]+j-1)//j,h) for i,j in lo}
            # Actual directed ratios are bounded below. A product >1 around a
            # closed path is impossible, regardless of the unknown common scale.
            H={(i,j):max(0,lo[i,j]-div(E[i,j],a[i]))*Q//hi[j,i] for i,j in lo}
            for i in J:
                for j in J:
                    if j<=i:continue
                    for k in J:
                        if k<=i or j==k:continue
                        if H[i,j]*H[j,k]*H[k,i]>Q**3:
                            return (stage,i,j,k)
            # In a second elimination, keep the same unknown tail across two outgoing powers.
            if stage+1 == stages:
                zlo={i:max(0,left[i]+R[i]-self.mass[i]) for i in J}
                upC={};lowC={};U0={}
                for i,j in lo:
                    U0[i,j]=lo[i,j]-div(pos[i,j],R[i])
                    lowC[i,j]=max(0,power(zlo[i],j-16)[0]-(16*power(self.mass[i],j-16)[1]+j-1)//j)
                    upC[i,j]=power(right[i]+S[i]+self.small[i],j-16)[1]
                # Within each vertex, use monotonicity of the ratio of divided differences.
                near={};far={};ok={}
                for i in J:
                    ok[i]=2*S[i]+right[i]<=Q
                    if ok[i]:
                        for j in J:
                            if j==i:continue
                            near[i,j]=phi(R[i],left[i],j,False)
                            far[i,j]=phi(S[i],right[i],j,True)
                def frac(i,j,k):
                    num=lo[i,j]
                    den=hi[i,k]
                    base=num*Q//den
                    if ok[i] and min(j,k)<=32:
                        if j<k:base=max(base,num*Q//far[i,k])
                        if j>k:base=max(base,near[i,j]*Q//den)
                    lk=lo[i,k]
                    den1=lk if lk>0 else den
                    if not lk:base=0
                    u0=max(U0[i,j]*Q//den,base-div(div(pos[i,j],R[i]),den1))
                    if u0<=0:return 0
                    bn=den1*R[i]*u0+self.mass[i]*lowC[i,j]*Q
                    bd=R[i]*den1+self.mass[i]*upC[i,k]
                    return min(u0,bn//bd)
                for i in J:
                    for j in J:
                        if j<=i:continue
                        for k in J:
                            if k<=i or k==j:continue
                            if frac(i,j,k)*frac(j,k,i)*frac(k,i,j)>Q**3:
                                return (stage,-i,j,k)
            aa=a.copy()
            bb=b.copy()
            for i,j in lo:
                # All bounds on d_i/d are updated simultaneously, with directed rounding.
                aa[j]=max(aa[j],(prod(lo[i,j],a[i])-E[i,j])*j*Q//(i*hi[j,i]))
                if lo[i,j]:
                    w=(mul(b[j],hi[j,i])*i+j-1)//j+E[i,j]
                    bb[i]=min(bb[i],div(w,lo[i,j]))
            if any(aa[i]>bb[i] for i in J):
                return (stage,0,0,0)
            a,b=aa,bb
        return None

    def prove(self,maxleaves=50000,stages=3):
        pieces=[(*self.start,0)]
        hits={}
        largest=0
        tape=sha256()
        while pieces:
            l,u,h,t,depth=pieces.pop()
            largest=max(largest,depth)
            reason=self.reject(l,u,h,t,stages)
            if reason:
                tape.update((str(reason)+';').encode('ascii'))
                hits[reason]=hits.get(reason,0)+1
                if sum(hits.values())>maxleaves:
                    raise ArithmeticError("leaf budget")
                continue
            if depth>=58 or u-l<2 or t-h<2:
                raise ArithmeticError(("failed",*[str(F(i,Q)) for i in (l,u,h,t)]))
            # A common endpoint belongs to both children. When the entire d
            # range is tiny relative to v, refining v alone usually suffices.
            if (t*100<prod(l,l) and t*20<prod(prod(l,l),l)) or u*u*h**3>l*l*t**3:
                tape.update(b'v')
                b=(l+u)//2
                pieces.extend([(b,u,h,t,depth+1),(l,b,h,t,depth+1)])
            else:
                tape.update(b'd')
                b=isqrt(h*t)
                if not h<b<t:raise ArithmeticError("split point")
                pieces.extend([(l,u,b,t,depth+1),(l,u,h,b,depth+1)])
        return dict(tree_sha256=tape.hexdigest(),coupled=sum(c for z,c in hits.items() if z[1]<0),leaves=sum(hits.values()),depth=largest,
            iterations={str(n):sum(c for z,c in hits.items() if z[0]==n) for n in range(stages)},
            ratio_conflicts=sum(c for z,c in hits.items() if z[1]==0),
            cycles=sum(c for z,c in hits.items() if z[1]!=0))
