"""Exact finite matrix series and high precision checks for the contact comparison."""
from fractions import Fraction as F
from functools import lru_cache
import json
import mpmath as mp
from circle import matrix


def resolvents():
    # Exact scalar rank-one perturbation plus a positive diagonal.
    ntests=0
    for k in range(1,22):
        n=5+k%7
        c=[F(1+(i+2*k)%11,5) for i in range(n)]
        d=[F((i+2)*(k+1),13) for i in range(n)]
        x=[F(1+(i+5*k)**2,3) for i in range(n)]
        y=[a*b+p*sum(q*r for q,r in zip(c,x)) for a,b,p in zip(d,x,c)]
        ratio=[a/b for a,b in zip(y,x)]
        def quadratic(v,w):
            return sum(a*b for a,b in zip(v,w))
        def pv(v):
            z=quadratic(c,v)
            return [a*b+p*z for a,b,p in zip(d,v,c)]
        for s in [F(1,999),F(2,5),F(1),F(17),F(3456)]:
            def inv(v):
                w=[a/(b+s) for a,b in zip(v,d)]
                m=[a/(b+s) for a,b in zip(c,d)]
                z=quadratic(c,w)/(1+quadratic(m,c))
                return [a-b*z for a,b in zip(w,m)]
            z=[a/(b+s) for a,b in zip(x,ratio)]
            v=[a*b-p for a,b,p in zip(z,ratio,pv(z))]
            lift=quadratic(z,v)
            left=quadratic(x,inv(x))-quadratic(x,z)
            assert 0<lift<left==lift+quadratic(v,inv(v))<=lift+quadratic(v,v)/s
            assert 2*lift==sum(c[i]*c[j]*x[i]*x[j]*(z[i]/x[i]-z[j]/x[j])**2
                               for i in range(n) for j in range(n))
            ntests+=1
    return ntests


def truncate(x):
    return int(mp.floor(x*mp.mpf(10)**15))


def bits(base):
    t,_=matrix(base)
    n=t.shape[0]
    H=mp.matrix(t.tolist())
    eigen=mp.eigsy(H,eigvals_only=True)
    assert eigen[0]>0
    scale=eigen[n-1]
    H/=scale
    eigen=[v/scale for v in eigen]
    @lru_cache(None)
    def K(k):
        return H**k
    @lru_cache(None)
    def Z(k):
        s=mp.fsum(v**k for v in eigen)
        if type(k)==int:
            assert abs(s-mp.fsum(K(k)[i,i] for i in range(n)))<mp.mpf('1e-50')
        return s
    def S(k):
        return mp.log(Z(k))
    def expect(a,b):
        return mp.fsum(i*j for i,j in zip(a,b))
    def logv(k):
        return [mp.log(a) for a in K(k)]
    cases=0
    sample=[]
    prefix=[]
    for R in (8,12):
        E=-mp.fsum(v**R*mp.log(v) for v in eigen)/Z(R)
        half=[v*v/Z(R) for v in K(R//2)]
        pi=[K(R)[i,i]/Z(R) for i in range(n)]
        per=[v*w for v in pi for w in pi]
        inf=lambda law: expect(law,[mp.log(v/w) for v,w in zip(law,per)])
        I0=inf(half)
        assert S(R)<I0<S(R)+R*E
        for b in range(1,R//2):
            u=2*b
            q=[v*v/Z(u) for v in K(b)]
            p=[v*w/Z(R) for v,w in zip(K(b),K(R-b))]
            d=S(u)-S(R)-(R-u)*E
            j=S(u)+S(2*R-u)-2*S(R)
            ell=[mp.log(v/w) for v,w in zip(p,q)]
            d0=expect(p,ell)
            upper=S(u)-S(R)+expect(half,[v-w for v,w in zip(logv(R//2+R-u),logv(R//2))])
            assert 0<d0<d<upper<j
            Ib=inf(p)
            direct=expect(p,[mp.log(v/mp.sqrt(r)/k) for v,r,k in zip(p,per,K(b))])
            assert 0<direct and abs(Ib-S(R)-(R-u)*E-(d-d0+2*direct))<mp.mpf('1e-49')
            epsilon=(R-u)*(S(R-2)-S(R)-2*E)/2
            assert d-epsilon<Ib-I0+d0<d+(1-mp.mpf(u)/R)*(S(R)+R*E-I0)
            if b in (1,R//2-1):
                D=R//2-b
                A=K(D)
                V0=K(D+b)
                V1=K(D+R-b)
                total=mp.mpf(0)
                cost1=mp.mpf(0)
                cost2=mp.mpf(0)
                ratios=[v-w for v,w in zip(logv(R-b),logv(b))]
                for y in range(n):
                    for z in range(n):
                        p0=[A[y,i]*K(b)[i,z]/V0[y,z] for i in range(n)]
                        p1=[A[y,i]*K(R-b)[i,z]/V1[y,z] for i in range(n)]
                        assert abs(mp.fsum(p0)-1)+abs(mp.fsum(p1)-1)<mp.mpf('1e-50')
                        mass=V0[y,z]**2/Z(R)
                        for u0 in range(0,n,8):
                            X0=p0[u0:u0+8]
                            X1=p1[u0:u0+8]
                            u0sum=mp.fsum(X0)
                            u1sum=mp.fsum(X1)
                            a=mp.log(u0sum/u1sum)
                            cost1+=mass*u0sum*a
                            # Read X in two consecutive groups of bits.
                            ratio=mp.log(V1[y,z]/V0[y,z])
                            cost2+=mass*mp.fsum(x*(ratio-a-ratios[i*n+z])
                                               for i,x in enumerate(X0,u0))
                total=cost1+cost2
                assert min(cost1,cost2)>0 and abs(total-(upper-d0))<mp.mpf('1e-48')
                prefix.append([base,R,u,*map(truncate,(Ib,I0,d-d0,cost1,cost2))])
            assert abs(mp.fsum(v*v/w for v,w in zip(p,q))-mp.exp(j))<mp.mpf('1e-49')
            for num in (1,2,3,5,6,7,8,9,10,11,12):
                a=mp.mpf(num)/4
                spectral=(S(u+(R-u)*a)-a*S(R)-(1-a)*S(u))/(a-1)
                pair=mp.log(mp.fsum(v*mp.exp((a-1)*l) for v,l in zip(p,ell)))/(a-1)
                if a==2:
                    assert abs(pair-spectral)<mp.mpf('1e-49')
                else:
                    assert (pair-spectral)*(a-2)>0
                cases+=1
            if R==8 and b in (1,3):
                lo=mp.mpf(0)
                hi=mp.mpf(0)
                h=mp.mpf(0)
                B=K(b)
                P=K(R-2*b)
                # mpmath matrix iterator is row-major. Recompute each column independently.
                logs=[mp.log(K(R-b)[i,k]/B[i,k]) for i in range(n) for k in range(n)]
                cache={}
                for z in range(n):
                    for i in range(n):
                        for k in range(i):
                            val=abs(logs[n*i+z]-logs[n*k+z])
                            if val<mp.mpf('1e-44'):
                                continue
                            key=truncate(val*10**20)
                            if key not in cache:
                                low=val/mp.tanh(val/2)-2
                                cache[key]=low,2*mp.cosh(val)-2-low
                            lower,higher=cache[key]
                            mass=B[i,z]*B[k,z]*P[i,k]/Z(R)
                            lo+=mass*lower
                            hi+=mass*higher
                            h+=2*mass*val*val
                assert lo<d-d0<hi
                sample.append([base,R,u,*map(truncate,(d0,d,upper,j,lo,hi,h))])
    return cases,sample,prefix


def rare(n):
    v=mp.exp(-mp.mpf(1)/n)
    R=2*n*n
    def a(j):
        return v**j
    def K(j,x):
        return (1+x*a(j))/2
    def z(j):
        return 1+a(j)
    def pair(x):
        return 2*K(1,x)*K(R-1,x)/z(R)
    def l(x):
        return mp.log(K(R-1,x)/K(1,x)*z(2)/z(R))
    d=mp.log(z(2)/z(R))-(R-2)*a(R)/z(R)/n
    d0=sum(pair(x)*l(x) for x in (-1,1))
    square=4*K(1,1)*K(1,-1)*K(R-2,-1)/z(R)*(l(1)-l(-1))**2
    return [n,truncate(d),truncate(d0),truncate(square)]


def extremal(x):
    # log(N) ~= R-b+sqrt(R). Keep small differences before division.
    table=[]
    for R in [64,1024,16384,2**24]:
        b=R*x
        N=mp.ceil(mp.exp(R-b+mp.sqrt(R)))
        delta=(N-1)*mp.exp(-R)
        q=(1+(N-1)*mp.exp(-b))*(1+(N-1)*mp.exp(b-R))/(N*(1+delta))
        i=q*mp.log(N*q)+(1-q)*(mp.log1p(-q)-mp.log1p(-1/N))
        ratio=(i-mp.log1p(delta))*(1+delta)/(R*delta)
        assert ratio>1-2*x
        table.append([R,truncate(ratio)])
    assert ratio<1-2*x+mp.mpf('0.0006')
    return table


def check():
    with mp.workdps(64):
        tab=[bits(b) for b in (2,3)]
        rare_table=[rare(n) for n in (4,64,1024,16384,2**22,2**36)]
        assert rare_table[-1][1]>693147180000000 and max(rare_table[-1][2:])<10**8
        return dict(exact_resolvents=resolvents(),decimal_places=15,
                    precision=64,renyi_checks=sum(k for k,*_ in tab),
                    saturation=[extremal(mp.mpf(k)/8) for k in range(1,5)],
                    two_bridges=[x for _,_,u in tab for x in u],
                    rows=[x for _,u,_ in tab for x in u],two_states=rare_table)


if __name__=='__main__':
    print(json.dumps(check(),sort_keys=True))
