"""Two alignments of field rates on one reversible chain and one exact projected state."""
from fractions import Fraction as Q
from itertools import product
from math import prod
import json

UNIT=1<<480


def power(x,n):
    """Outward rational bound for x^n, including n larger than 10^30."""
    assert 0<=x<=1 and n>=0
    a,b=UNIT,UNIT
    l=(UNIT*x.numerator)//x.denominator
    h=l+int(x*UNIT!=l)
    while n:
        if n%2:
            a,b=a*l//UNIT,(b*h+UNIT-1)//UNIT
        l,h=l*l//UNIT,(h*h+UNIT-1)//UNIT
        n//=2
    return Q(a,UNIT),Q(b,UNIT)


def block(d,c):
    p=Q(c,d)
    rates=[1-Q(1,d*d),Q(1,2)]
    masses=[1-p,p]
    m=sum(r*t for r,t in zip(rates,masses))
    A=sum(r*r*t for r,t in zip(rates,masses))
    T=p*rates[1]**2*(1-rates[1])**2
    lam=A/m
    assert 0<T<A<m<1 and 0<lam<1
    return rates,masses,m,A,T,lam


def small_matrix():
    # Two signal signs, one local wall sign and the visible marker.
    checks=0
    for d,c in ((9,2),(19,4),(101,2)):
        rates,pi,m,A,T,lam=block(d,c)
        bits=list(product((-1,1),repeat=2))
        states=list(product(range(2),(-1,1),bits))
        mu=[pi[i]/8 for i,a,x in states]
        wall=[None,-1,1]
        def channel(i,a,x,u):
            return 1-rates[i] if u is None else rates[i]*int((prod(x) if i else a)==u)
        L=[[channel(i,a,x,u) for u in wall] for i,a,x in states]
        rho=[sum(w*r[j] for w,r in zip(mu,L)) for j in range(len(wall))]
        assert sum(rho)==1 and min(rho)>0
        K=[[mu[j]*sum(a*b/p for a,b,p in zip(r,t,rho)) for j,t in enumerate(L)] for r in L]
        psi=[rates[i]*(prod(x) if i else a) for i,a,x in states]
        marker=(A-m*m)/(m*(1-m))
        assert sum(row[i] for i,row in enumerate(K))==1+lam+marker
        for i,row in enumerate(K):
            assert min(row)>0 and sum(row)==1
            assert sum(v*y for v,y in zip(row,psi))==lam*psi[i]
            assert sum(v*r[1] for v,r in zip(row,states))==pi[0]*rates[0]*psi[i]/m
            assert all(mu[i]*v==mu[j]*K[j][i] for j,v in enumerate(row))
            checks+=1
        # At a reveal the local edge half-label specifies a uniform sign pair of the given parity.
        extended=[None]+bits
        def full(i,a,x,u):
            if u is None:return 1-rates[i]
            return rates[i]*int(x==u) if i else rates[i]*int(prod(u)==a)/2
        H=[[full(i,a,x,u) for u in extended] for i,a,x in states]
        for i,row in enumerate(H):
            for j,u in enumerate(wall):
                assert sum(v for v,y in zip(row,extended) if (prod(y) if y else None)==u)==L[i][j]
        var=Q(0)
        for i,t in product(range(2),(-1,1)):
            for j,k in product(range(len(extended)),repeat=2):
                w=[mu[a]*H[a][j]*H[a][k]*int(r==i and s==t) for a,(r,s,x) in enumerate(states)]
                p=sum(w)
                if not p:continue
                var+=sum(a*b**2 for a,b in zip(w,psi))-sum(a*b for a,b in zip(w,psi))**2/p
                assert sum(w[z] for z,(r,s,x) in enumerate(states) if x[0]==1 and x[1]==1)*p==prod(
                    sum(w[z] for z,(r,s,x) in enumerate(states) if x[e]==1) for e in range(2))
                checks+=1
        assert var==T
    return checks


def bounds(t):
    # Print rational intervals with endpoints rounded out, in decimal units of 1e-14.
    a,b=t
    U=10**14
    assert 0<=a<=b
    return [float((a*U).__floor__()/U),float((b*U).__ceil__()/U)]


def case(n):
    assert n>=64
    d=n**6
    # For beta=2 log n, Z(2 beta) >= n^4/(24 e beta^(3/2)).
    # n^2/beta^(3/2) increases for n>=64. 2 log 64 < 9, e < 3.
    assert 64**2 > 48*3*27 and Q(27,10)**9>64**2
    alpha=(Q(1,n*n),Q(2,n+1))
    b=[block(d,c) for c in (2,4)]
    assert b[0][-1]>b[1][-1]
    v=[power(z[-1],2*d) for z in b]
    w=[((1-y)**2,(1-x)**2) for x,y in [power(z[-1],4*d) for z in b]]
    # Projecting T^j (psi_1+psi_2) away from (I-T)(psi_1+psi_2) leaves a fixed line.
    # psi_i here are the unit-normalized eigenvectors.
    r0=w[1][0]/(w[1][0]+w[0][1])
    r1=w[1][1]/(w[1][1]+w[0][0])
    mix=[(r0,r1),(1-r1,1-r0)]
    total=[sum(2*d*m[i]*t[i]*z[-2]/z[-3] for m,t,z in zip(mix,v,b)) for i in (0,1)]
    kinetics=[sum(2*d*m[i]*t[i]*(1-z[-1]**2) for m,t,z in zip(mix,v,b)) for i in (0,1)]
    assert 0<total[0]<=total[1]<kinetics[0]
    actual=[1-sum(m[1-i]*t[1-i]**2 for m,t in zip(mix,v)) for i in (0,1)]
    assert kinetics[1]<actual[0]
    def value(p):
        q=power(1-p,n)
        half=power(1-p/2,n)
        return ([total[j]*(1-q[1-j]) for j in (0,1)],
                [total[j]*(1-2*half[1-j]+q[j]) for j in (0,1)])
    low,mlow=value(alpha[0])
    high,mhigh=value(alpha[1])
    assert low[1]<=total[1]/n and high[0]>Q(3,50) and mhigh[0]>Q(29,1000)
    assert 0<mlow[0]<=mlow[1]<low[0]<high[0] and mhigh[1]<high[0]
    u=power(1-Q(1,n),n)
    s=[total[i]*(1-u[1-i])**2 for i in (0,1)]
    return dict(k=n,d=str(d),two_d_B=bounds(total),same_uniform_square=bounds(s),
                low_alignment=bounds(low),high_alignment=bounds(high),
                two_colour_low=bounds(mlow),two_colour_high=bounds(mhigh),
                full_four_d_loss=bounds(actual),two_step_ceiling=bounds(kinetics))


def finite_old_controls():
    # Independent specialization of the one-coordinate terms in the archived 162-state controls.
    # No multi-column experiment is inferred from their 17 observables.
    out={}
    for side,slow,W,c,s in [
            (4,Q('.76'),Q('.056336'),Q('20.02474'),Q('13.70227')),
            (6,Q('.68'),Q('.056290'),Q('19.99680'),Q('13.55744'))]:
        t=[Q(1,10),slow]
        mass=[W*Q(99,100),W/100]
        price=c/(Q('.2402907280')*(c+s))
        hit=sum(1/(price+v) for v in (Q(-1,25),Q(1,25)))/2
        u=sum(a*x**8*(1-x**4) for a,x in zip(mass,t))/sum(a*(1-x**4)**2 for a,x in zip(mass,t))
        g=[x**8-u*(1-x**4) for x in t]
        N=sum(a*b*b for a,b in zip(mass,g))
        D=[2*hit*sum(mass[i]*t[i]**2*g[i]**2 for i in range(j))/N for j in (1,2)]
        assert D[0]<Q(1,4)<D[1]
        out[side]=dict(norm=float(N),full_field=list(map(float,D)),order_at_least_two=[0,0])
    return out


if __name__=='__main__':
    print(json.dumps(dict(transition_checks=small_matrix(),
                          cases=[case(n) for n in (64,256,4096,10**6,10**12)],
                          earlier_projected_wave=finite_old_controls()),indent=2))
