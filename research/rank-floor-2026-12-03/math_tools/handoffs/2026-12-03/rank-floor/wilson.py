"""Local S3 ordering observables, exact lower-floor constants and finite-grid fixtures."""
from fractions import Fraction as Q
from itertools import permutations,product
from math import ceil, factorial, comb, sqrt
from random import Random
import json
from capacity import rat,serial,protected


def exp_and_haar(t):
    # Positive series including terms 0...96 with geometric tail.
    t=rat(t)
    if not 0<t<=32:
        raise ValueError("series range")
    def enclosure(term,ratio):
        total=term
        for n in range(1,97):
            term*=ratio(n)
            total+=term
        r=ratio(97)
        assert 0<r<1
        return total,total+term*r/(1-r)
    return enclosure(Q(1),lambda k:t/k),enclosure(Q(1),lambda k:t*t/(4*k*(k+1)))


def dyadic_exponent(x):
    if not 0<x<=1:
        raise ValueError("expected a unit fraction")
    r=x.denominator.bit_length()-x.numerator.bit_length()
    r=max(r,0)
    if Q(1,1<<r)>x:
        r+=1
    assert Q(1,1<<r)<=x and (r==0 or x<Q(2,1<<r))
    return r


def constants(beta,n):
    b=rat(beta)
    if b<1 or not isinstance(n,int) or n<1:
        raise ValueError("requires beta >= 1 and an integer number of steps")
    (e0,e1),(z0,z1)=exp_and_haar(6*b)
    upper=ceil(e1/z0)
    recip=ceil(e1*z1)
    assert upper*z0>=e1 and recip>=e1*z1
    small=Q(1,12*upper)
    c=1/(1536*b*recip**2)
    out=dict(beta=b,n=n,density_upper=upper,reciprocal_density_lower=recip,
             separation=small,leakage_coefficient=c)
    for key,overlap,degr in (("E",small/4,11),("sign",small**3/2,33)):
        step=(overlap/2**degr)**2
        al=step**n
        out[key]=dict(one_step_lower=step,exponents={label:dyadic_exponent(x) for label,x in
           (("A",al),("H2",al**2),("K",c*al**3),("omitted",c*al**2))})
    return out


def zero_momentum(beta,n,L):
    """Rank the three plane means after summing over all spatial sites."""
    a=constants(beta,n)
    V=L**3
    N=3*V
    h=a["density_upper"]
    q=a["reciprocal_density_lower"]
    t=Q(1,12*V*h*h)
    c=1/(768*rat(beta)*N*q**N)
    z=dict(separation=t,links=N)
    for key,m,degr in (("E",t/4,11),("sign",t**3/2,33)):
        al=(m/2**degr)**(2*n)
        z[key]={label:dyadic_exponent(x) for label,x in
                (("A",al),("H2",al**2),("K",c*al**3),("omitted",c*al**2))}
    return z


def upper(p0,g):
    p=rat(p0)
    if p<=protected(1,1,1,g=g):
        return Q(1)
    lo,hi=0,10**12
    while hi-lo>1:
        i=(hi+lo)//2
        if p>protected(1,1,Q(i,10**12),g=g):
            hi=i
        else:
            lo=i
    return Q(hi,10**12)


def thermal_cost(p0,q,N,t="9/50"):
    # S^N period, raw correlation at one and two S steps. ||sign||_infty=1.
    p,q,t=map(rat,(p0,q,t))
    if not (0<p<=1 and 0<=q<=1 and 0<=t<=1 and N>=4 and t*q*(N-2)<=N-3):
        raise ValueError("invalid monotonicity region")
    return (1/p-1)*q**(N-3)*(1-t*q)


def mul(x,y):
    a,b,c,d=x
    e,f,g,h=y
    return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)


def inv(x):
    return (x[0],-x[1],-x[2],-x[3])


def plus(x,i,L):
    return tuple((v+int(i==j))%L for j,v in enumerate(x))


def faces(links,L,anchor=(0,0,0)):
    """Positive elementary faces through the anchor. keys are (site,axis)."""
    vals=[]
    for i in range(3):
        j,k=(i+1)%3,(i+2)%3
        a=mul(links[anchor,j],links[plus(anchor,j,L),k])
        b=mul(links[anchor,k],links[plus(anchor,k,L),j])
        vals.append(mul(a,inv(b))[0])
    return tuple(vals)


def plane_means(links,L):
    ps=list(zip(*(faces(links,L,x) for x in product(range(L),repeat=3))))
    return tuple(sum(p)/L**3 for p in ps)


def ranks(p):
    """Ranks -1,0,1 and the alternating sign. No silent tie-breaking."""
    if len(p)!=3 or len(set(p))!=3:
        raise ValueError("three distinct plaquette traces required")
    q=sorted(p)
    x=tuple(q.index(v)-1 for v in p)
    return x,1 if (p[0]-p[1])*(p[1]-p[2])*(p[2]-p[0])>0 else -1


def words(p):
    (a,b,c),s=ranks(p)
    return ((a-b)/sqrt(2),(a+b-2*c)/sqrt(6),s)


def pairs(left,right):
    """Unbiased orientation averages of the two diagonal blocks."""
    x,s=ranks(left)
    y,t=ranks(right)
    return Q(sum(a*b for a,b in zip(x,y)),2),s*t


def frame(slices,n):
    """Same-frame G0, G1, G2, and signed sign-channel row. Periodic neutral circle."""
    if n<1 or len(slices)<4*n:
        raise ValueError("at least four short steps required")
    matrices=[]
    for k in range(3):
        xy=[pairs(x,slices[(j+k*n)%len(slices)]) for j,x in enumerate(slices)]
        matrices.append(tuple(Q(sum(a),len(slices)) for a in zip(*xy)))
    return matrices,matrices[2][1]-Q(9,50)*matrices[1][1]


def tests():
    rows=[]
    for p in permutations((-1,0,1)):
        (x,y,z),s=ranks(p)
        rows.append((x-y,x+y-2*z,s))
        assert pairs(p,p)==(1,1)
    assert [sum(a) for a in zip(*rows)]==[0,0,0]
    gram=[[Q(sum(x[i]*x[j] for x in rows),6) for j in range(3)] for i in range(3)]
    assert gram==[[2,0,0],[0,6,0],[0,0,1]]
    # Repeated coordinate derivatives, the whole spatial volume does not enter.
    factors=[sum(comb(k,j)**2*factorial(j) for j in range(k+1)) for k in range(4)]
    assert factors==[1,2,7,34] and all(c<=4**k for k,c in enumerate(factors))
    assert 2**11==2*4**3*2**4 and 2**33==(2*4**3)**3*2**12
    rng=Random(763451)
    def unit():
        v=[rng.gauss(0,1) for _ in range(4)]
        return tuple(a/sqrt(sum(b*b for b in v)) for a in v)
    counts=0
    for L in (3,6):
        sites=list(product(range(L),repeat=3))
        slices=[]
        for j in range(4*L):
            f={(x,i):unit() for x in sites for i in range(3)}
            p=faces(f,L)
            slices.append(p)
            g={x:unit() for x in sites}
            new={(x,i):mul(mul(g[x],v),inv(g[plus(x,i,L)])) for (x,i),v in f.items()}
            assert max(abs(a-b) for a,b in zip(p,faces(new,L)))<1e-13
            assert ranks(p)==ranks(faces(new,L))
            if j<3:
                allp=plane_means(f,L)
                assert ranks(allp)==ranks(plane_means(new,L))
                shift={(plus(x,j,L),k):v for (x,k),v in f.items()}
                assert ranks(allp)==ranks(plane_means(shift,L))
            for perm in permutations(range(3)):
                def act(x):
                    return tuple(x[perm.index(i)] for i in range(3))
                z={(act(x),perm[i]):v for (x,i),v in f.items()}
                assert ranks(faces(z,L))==ranks(act(p))
                if j==0:
                    assert ranks(plane_means(z,L))==ranks(act(allp))
            for i in range(3):
                center={(x,k):tuple(-t for t in v) if k==i and x[i]==0 else v
                        for (x,k),v in f.items()}
                assert faces(center,L)==p
            counts+=1
        mat,diff=frame(slices,L)
        assert mat[0]==(1,1) and diff==mat[2][1]-Q(9,50)*mat[1][1]
    result={}
    for n,b,p in ((3,"2.299188","0.663819475"),(6,"2.510363","0.625738540")):
        row=constants(b,n)
        row["zero_momentum_exponents"]=zero_momentum(b,n,n)
        sign=upper(p,1)
        E=upper(p,2)
        assert (sign,E)[1]<Q(4,5)
        row["conditional_upper"]={"E":E,"sign":sign}
        row["hypothetical_neutral_16step_wrap_ceiling_1e12"]=ceil(thermal_cost(p,sign,16)*10**12)
        result[n]=row
    return dict(unscaled_gram=gram,derivative_bounds=factors,synthetic_gauge_frames=counts,
                matched=result,no_new_Wilson_samples=True)


if __name__=="__main__":
    print(json.dumps(tests(),indent=2,default=serial))
