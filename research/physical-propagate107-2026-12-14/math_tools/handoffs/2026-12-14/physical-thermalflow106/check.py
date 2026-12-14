"""Exact arithmetic for the thermal-flow inequalities. Python 3.10+, read only."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement as multi
from math import comb, factorial
from sys import argv

# Spatial exponents in base two. Dxyab keeps spectator exponents x,y
# and changes the unequal pair a,b to a+1,b-1 (always b=a+2).
COSTS = {
    'window': ('235', F(3527,495), (F(1678,495), F(2159,330), F(133,15), F(163,45), F(1)),
             """C0000 481/55 C0001 481/165 C0010 481/66 C0011 481/198
             C0110 8929/990 C0111 7451/990 C0112 3356/495 C0220 7/15
             C0221 1/5 C0222 1/15 C1110 962/165 C1220 31/90 C1330 14/45
             D0402 3356/495 D0413 1 D1402 481/165 D2402 14/15 D3502 3356/495"""),
    'cross': ('235', F(29,20), (F(25,36), F(196,135), F(367,180), F(1)),
             """C0000 3/2 C0001 1/2 C0010 5/4 C0011 5/12 C0110 311/180
             C0111 811/540 C0112 25/18 C0122 173/540 C0220 3/5 C0221 1/5
             C1110 1 C1220 97/540 C1330 2/5 D0313 1/5 D0402 25/18
             D1402 1/2 D3502 25/18"""),
    'long': ('235', F(1647, 4784), (F(1,4), F(3,8), F(7,16), F(15,32)),
             """C0000 1123/4784 C0010 7861/28704 C0110 4493/9568
             C0111 3791/7176 C0112 2387/4784 C0131 3885/9568
             C0220 225/4784 C0221 75/4784 C0231 35/4784 C0232 15/4784
             C0233 5/4784 C1110 1123/7176 C1130 1123/14352
             C1220 375/9568 C1230 1123/9568 C1330 75/2392
             D0402 2387/4784 D3502 2387/4784"""),
    'spectrum': ('235', F(123,55), (F(474,385), F(243,110), F(3), F(1)),
             """C0000 837/385 C0001 279/385 C0010 279/154 C0011 93/154
             C0110 63/22 C0111 1999/770 C0112 948/385 C0220 3/5 C0221 1/5
             C1110 558/385 C1220 1/2 C1330 2/5 D0313 1/5 D0402 948/385
             D1402 279/385 D3502 948/385"""),
    'short': ('235', F(69,208), (F(1,4), F(3,8), F(7,16)),
             """C0000 7/26 C0010 49/156 C0110 49/104 C0111 329/624
             C0112 1/2 C1110 7/39 C1130 11/624 C1230 23/208
             D0402 1/2 D1302 45/208 D3502 1/2"""),
    'small': ('125', F(175,268), (F(1,4), F(3,8), F(7,16)),
             """C0000 75/134 C0001 75/268 C0002 25/268 C0010 25/67
             C0011 25/201 C0110 175/402 C0111 75/268 C0121 325/1608
             C0122 303/1072 C0123 109/268 C0221 11/536 C0222 33/1072
             C0230 77/1072 C1110 25/67 C1340 77/1608 C2240 25/268
             D0413 1099/3216 D1502 25/268 D2402 25/201""")
}
# Positive representation of V-F/64. The digit 6 means infinity only in P,S.
PRESSURE = {
    'short': """P0000 C0000 S0002 C0010 C0020 C0021 C0022 P0024 C0030 P0042
    S0042 S0043 S0044 P0054 S0060 P0065 S0110 C0110 C0111 C0112 C0120 C0121
    C0130 S0160 P0165 P0235 P0253 S0253 S0254 S0260 P0265 P0352 S0352 S0353
    S0354 P0553 S0560 P0565 S1110 S1111 S1121 S1122 S1123 P1155 S1160 P1165
    C1223 C1230 C1231 C1232 S1234 C1241 S1260 P1265 R2350 R2351 R2352 P2354
    S2354 S2360 P2365 P2553 S2560 P2565 P4565 P4665 S5560 S5561 S5562 S5563
    S5664 S6664 D0402 D1513 D3502 D5502""",
    'small': """P0000 S0000 C0000 C0001 C0002 C0010 C0011 C0021 C0030 C0110
    C0120 C0123 P0125 C0130 C0131 C0132 C0220 C0221 C0222 C0230 C1110 C1111
    C1112 C1113 C1120 S1124 C1141 C1220 C1222 C1232 R1250 R1251 R1252 P1254
    S1260 P1265 C1332 C1333 C1340 C1341 P1354 P1452 S1452 S1453 S1454 P1554
    C2220 C2221 C2231 C2232 C2233 C2240 C2241 C2332 C2333 C2341 S3351 S3561
    S3562 P3565 P4565 P4665 S5561 S5562 S5563 S5664 S6664 D0413 D1502 D1524
    D2402 D3513"""
}
# Local identities. In LEFT and RIGHT all digits are finite. The leading
# digit in a RIGHT code is a simultaneous shift of the row that follows it.
LEFT = {
    'short': """C2223 C2243 C2244 C2251 C2341 C2442 C2443 C2453 C2454 C2455
    C3445 C4443 C4452 C4463 C4563 C4564 C4565""",
    'small': """C1112 C1113 C1132 C1141 C1232 C1234 C1242 C1243 C1332 C1333
    C1340 C1341 C2352 C2353 C2354 C3332 C3342 C3344 C3442 D2224 D3435"""
}
RIGHT = {
    'short': """0D3502 0C2350 0C2351 0C2352 1D0402 1D1302 1D3502 1C2350
    1C2351 1C2352 2C0000 2C0010 2C0110 2C0111 2C0112 2C1110 2C1130 2C1230
    2D0402 2D1302 2D3502 2C2350 2C2351 2C2352 3C0000 3C0010 3C0110 3C0111
    3D0402 3D1302 4C0010 4C0110 4C0111""",
    'small': """0D0413 0D1502 0D2402 0C1250 0C1251 0C1252 1C0000 1C0010
    1C0011 1C0110 1C0111 1C1110 1D0413 1D1502 1D2402 1C1250 1C1251 1C1252
    2C0000 2C0001 2C0002 2C0010 2C0011 2C0110 2C0111 2C0121 2C0122 2D0413
    2D2402"""
}
FULL = '--full' in argv


def shift(t, h):
    return tuple(i+h for i in t)


def name(t):
    return ''.join(map(str, t))


def add(x, y, a=1):
    for k,v in y.items():
        x[k] += a*v
        if x[k] == 0:
            del x[k]


def row(key, move=0, pressure=False):
    typ=key[0]
    i,j,k,a=map(int,key[1:])
    if typ=='D':
        assert k+2==a and i<=j
        raw={tuple(sorted((i,j,k,a))):1,tuple(sorted((i,j,k+1,a-1))):-1}
    else:
        assert i<=j<=k
        if typ=='P':
            assert pressure and a<6
            terms=[(a,1),(6,-2**a)]
        elif typ=='S':
            assert pressure and a<5
            r=F(1,2) if k==6 else F(1)
            terms=[(a,r),(a+1,-1),(6,2**a*(2-r))]
        else:
            assert typ in 'CR' and (typ!='R' or pressure)
            sign=1 if typ=='C' else -1
            terms=[(a+h,sign*v) for h,v in enumerate((2,-3,1))]
        raw={tuple(sorted((i,j,k,b))):v for b,v in terms}
    if pressure:
        assert move==0 and max(max(t) for t in raw)<=(6 if typ in 'PS' else 5)
        raw.pop((6,6,6,6),None)
    return {shift(t,move):F(v) for t,v in raw.items()}


def solve(cols,rhs):
    ks=sorted(set(rhs).union(*cols))
    n=len(cols)
    M=[[F(c.get(k,0)) for c in cols]+[F(rhs.get(k,0))] for k in ks]
    for j in range(n):
        i=next(i for i in range(j,len(M)) if M[i][j])
        M[i],M[j]=M[j],M[i]
        piv=M[j][j]
        M[j]=[v/piv for v in M[j]]
        for r in range(len(M)):
            if r==j or not M[r][j]:
                continue
            mult=M[r][j]
            M[r]=[u-mult*v for u,v in zip(M[r],M[j])]
    assert all(all(v==0 for v in a) for a in M[n:])
    weights=[M[j][-1] for j in range(n)]
    check=Counter()
    for c,w in zip(cols,weights):
        add(check,c,w)
    add(check,rhs,-1)
    assert not check
    return weights


def potential(tag):
    s,c,a,words=COSTS[tag]
    pos=words.split()
    amounts={k:F(v) for k,v in zip(pos[::2],pos[1::2])}
    assert min(amounts.values())>0 and 2*len(amounts)==len(pos)
    raw=Counter()
    for j,p in enumerate(a):
        add(raw,row('C'+s+str(j)),p)
    if tag not in ('spectrum','cross','window'):
        T=2**(len(a)+1)
        assert raw==Counter({
            tuple(sorted((*map(int,s),0))):F(1,2),
            tuple(sorted((*map(int,s),len(a)))):-F(T-1,T),
            tuple(sorted((*map(int,s),len(a)+1))):F(T-2,2*T)})
    for key,p in amounts.items():
        add(raw,row(key),-p)
    V=Counter()
    for t,v in raw.items():
        for i in range(7-t[-1]):
            V[shift(t,i)]-=v/c
    V={t:v for t,v in V.items() if v}
    assert max(t[-1] for t in V)<=5
    assert sum(V.values())==1 and sum(2**sum(t)*v for t,v in V.items())==0
    add(raw,V,c)
    add(raw,{shift(t,1):v for t,v in V.items()},-c)
    assert not raw
    print(tag,'normalization', c,'positive rows',len(amounts),'potential nodes',len(V))
    if FULL:
        print('  V',' '.join(name(t)+'='+str(v) for t,v in sorted(V.items())))
    return V


def pressure_and_closure(tag,potentials):
    s,c,a,words=COSTS[tag]
    keys=PRESSURE[tag].split()
    assert {k for k in keys if k[0]=='R'}=={'R'+s+str(i) for i in range(3)}
    rhs=Counter(potentials[tag])
    rhs[(0,0,0,0)]-=F(1,64)
    pw=solve([row(k,pressure=True) for k in keys],rhs)
    assert min(pw)>0
    print(tag,'pressure columns',len(pw),'smallest',min(pw))
    if FULL:
        print('  pressure',' '.join(k+'='+str(v) for k,v in zip(keys,pw)))
    # Ten target curvatures plus all LEFT rows, minus all RIGHT rows.
    # Positive LEFT weights are needed. RIGHT coefficients can have either sign.
    b=2 if tag=='short' else 1
    target=Counter()
    for abc in multi(range(3),3):
        add(target,row('C'+name(abc)+'0',b))
    left=LEFT[tag].split()
    right=RIGHT[tag].split()
    paid=set(words.split()[::2])|{'C'+s+str(i) for i in range(3)}
    assert all(k[1:] in paid and int(k[0])<=2*b for k in right)
    cols=[{p:-a for p,a in row(k).items()} for k in left]
    cols.extend(row(k[1:],int(k[0])) for k in right)
    weights=solve(cols,target)
    assert min(weights[:len(left)])>0
    print(tag,'local identity',len(left),len(right),'smallest left',min(weights[:len(left)]))
    if FULL:
        print('  local',' '.join(k+'='+str(v) for k,v in zip(left+right,weights)))
    def norm(t):
        return shift(t,-t[0])
    def extend(paid,targets):
        known={norm(x) for x in multi(range(3),4)}
        depth=0
        while not targets<=known:
            extra=set()
            for k in paid|set(left):
                tri=[norm(t) for t in row(k)]
                missing=[t for t in tri if t not in known]
                if len(missing)==1:
                    extra.add(missing[0])
            assert extra-known, sorted(targets-known)
            known.update(extra)
            depth+=1
        return depth
    need={norm(t) for t in potentials[tag]}
    print(tag,'potential alone',extend(paid,need))
    need.update(norm(tuple(sorted((*map(int,s),j)))) for j in (0,1))
    print(tag,'recovery depth',extend(paid,need))
    if tag=='short':
        for other in ('spectrum','long','cross'):
            need.update(norm(t) for t in potentials[other])
        print('extended recovery depth',extend(paid|{'C2353'},need))


def spectral(tag, k):
    # Use x=exp(-w/2); all real w are allowed. Divide by x^2(1-x)^2.
    a=COSTS[tag][2]
    scale=COSTS[tag][1] if tag=='spectrum' else F(1)
    q=[F(0)]*65
    q[2]=k/2
    q[32]=-k*31/32
    q[64]=k*15/32
    for i,b in zip((2,4,8,16),a):
        q[i]-=2*b/scale
        q[2*i]+=3*b/scale
        q[4*i]-=b/scale
    p=q[2:]
    for _ in range(2):
        for i in range(1,len(p)):
            p[i]+=p[i-1]
        assert p.pop()==0
    n=len(p)-1
    def taylor(left,h):
        return [sum(p[i]*comb(i,j)*left**(i-j)*h**j for i in range(j,n+1))
                for j in range(n+1)]
    assert min(taylor(F(1),F(1)))>=0

    def parts(left,right,depth):
        # x = left + (right-left) y/(1+y), multiply through by (1+y)^n.
        t=taylor(left,right-left)
        coeff=[sum(c*comb(n-j,h-j) for j,c in enumerate(t[:h+1])) for h in range(n+1)]
        if min(coeff)>=0:
            return 1
        assert depth<15
        mid=(left+right)/2
        return parts(left,mid,depth+1)+parts(mid,right,depth+1)
    count=parts(F(0),F(1),0)
    print(tag,'exponential rows',k,'positive intervals',count+1)


def knots():
    for T in (16,32):
        for b in sorted({F(1),F(2),F(4),F(8),F(16),F(32),F(T+1,2)}):
            z=lambda t:max(F(0),F(t)-b)
            mid=(z(1)+z(T))/2-z(F(T+1,2))
            low=z(1)/2+F(T-2,2*T)*z(T)-F(T-1,T)*z(T//2)
            assert 0<=low<=mid<=F(T,T-2)*low
            if T==32:
                # Supremum of the physical-row comparison with the uncentered tariff.
                c,a=COSTS['spectrum'][1:3]
                cost=sum(v*(2*z(x)-3*z(2*x)+z(4*x))
                         for v,x in zip(a,(1,2,4,8)))/c
                assert 0<=cost<=F(880,287)*low
    # Small-argument slope gap. exp(z) <= 1/(1-z) for 0 <= z < 1.
    assert F(25909,10000)<F(2591,1000)
    assert F(2591,1000)/(1-F(32,15)*F(1,100))<1/COSTS['long'][1]
    print('convex knots at 16 and 32, spectral cap 880/287')


def exp_minus(x):
    # Rigorous enclosure in units 2^-100, by repeated squaring.
    n=1<<48
    scale=1<<100
    if x>=64:
        return 0,scale>>64
    p,q=x.numerator,n*x.denominator
    left=scale*(q-p)//q
    right=(scale*q+q+p-1)//(q+p)
    for _ in range(48):
        left=(left*left)//scale
        right=(right*right+scale-1)//scale
    return left,right


def crossing():
    r=F(4001,1000)
    B=1<<100
    grid=800
    def total(v):
        lo=0
        for j in range(-6,4):
            l,u=exp_minus(v*r**j)
            lo += 2*l*B**3-3*u*u*B**2+l**4
        return F(lo,B**4)
    value=min(total(1+(r-1)*i/grid) for i in range(grid+1))
    value-=60*((r-1)/grid)**2/8
    assert value>F(491,1000)
    assert r**(-6)>F(1,10000) and r**4<1000
    print('one-root crossing lower bound',value.numerator*10**7//value.denominator,'/ 10^7')

    # Combine simultaneous and shifted adjacent curvature rows.
    for tag in ('short','small','long','cross','window'):
        s,c,a,text=COSTS[tag]
        weights=Counter()
        t=text.split()
        for key,v in zip(t[::2],t[1::2]):
            if key[0]=='C':
                i,j,k,r0=map(int,key[1:])
                weights[((j-i,k-i),r0-i)]+=F(v)
        total_weight=sum(weights.values())
        paired=F(0)
        for key in sorted(weights):
            sh,j=key
            nxt=(sh,j+1)
            if nxt in weights:
                p=min(weights[key],weights[nxt])
                paired+=p
                weights[key]-=p
                weights[nxt]-=p
        assert 2*paired+sum(weights.values())==total_weight
        k=F(19103,5000) if tag=='cross' else 1
        result=(c+paired+F(491,1000)*sum(weights.values()))/k
        if tag=='cross':
            assert result>F(1811,1000)
        if tag=='window':
            assert result==F(3626819,110000)
            result=(result+F(1168,1000))/F(17016,1000)
            assert result>F(2006,1000)
        print(tag,'paired',paired,'single',sum(weights.values()),'threshold',result)



def residual(k=F(3403,200),m=128):
    # k=17.015, target basis x=exp(-w)
    a=COSTS['window'][2]
    q=Counter({1:k/2,16:-k*31/32,32:k*15/32})
    for t,v in zip((1,2,4,8,16),a):
        q[t]-=2*v;q[2*t]+=3*v;q[4*t]-=v
    p=[q[i] for i in range(1,65)]
    for _ in range(2):
        for i in range(1,len(p)):
            p[i]+=p[i-1]
        assert p.pop()==0
    n=len(p)-1
    def taylor(left,h):
        return [sum(p[i]*comb(i,j)*left**(i-j)*h**j for i in range(j,n+1))
                for j in range(n+1)]
    def parts(left,right,depth):
        t=taylor(left,right-left)
        coeff=[sum(c*comb(n-j,h-j) for j,c in enumerate(t[:h+1])) for h in range(n+1)]
        if min(coeff)>0:
            return 1
        assert depth<20
        mid=(left+right)/2
        return parts(left,mid,depth+1)+parts(mid,right,depth+1)
    leaves=parts(F(0),F(1),0)
    assert sum(abs(v) for v in q.values())<44
    scale=1<<100
    def lower(w):
        l,u=exp_minus(w)
        values={}
        for t in (1,2,4,8,16,32,64):
            values[t]=(l,u)
            l=l*l//scale
            u=(u*u+scale-1)//scale
        return sum(v*values[t][v<0] for t,v in q.items())/scale
    pts=[F(m+j,m)*F(2)**i for i in range(-12,5)for j in range(m)]+[F(32)]
    jump=2*m+1
    assert 1-F(1,2*m)<F(4000,4001)
    lows=[lower(w) for w in pts]
    err=sum(abs(v) for v in q.values())/(8*m*m)
    cost=[max(F(0),min(a,b)-err) for a,b in zip(lows,lows[1:])]+[F(0)]
    dst=[F(0)]*len(cost)
    for i in range(len(cost)-2,-1,-1):
        dst[i]=min(dst[j]+cost[j] for j in range(i+1,min(i+jump+1,len(cost))))
    assert dst[0]>F(1168,1000)
    print('residual',leaves,'strict intervals,',len(cost)-1,'bins, jump',jump,
          'fee above',dst[0].numerator*10**7//dst[0].denominator,'/ 10^7')
    return dst[0]



def rank_constants():
    # STAR (26), (27), (30)-(32).
    lam=100000
    eta=F(105,1000)
    eps=F(181,1000)
    assert 2*3528**2<5000**2
    assert 3*2**3*2==48
    assert sum(F(14**i,1) / factorial(i) for i in range(40))>10**6
    assert F(1,6)-F(15,lam)-eps/(3*(1-F(1,1000))**2)>eta
    a=5
    mult=6*F(7,5)**3
    assert (1-F(5,12))/(F(5,6)-F(5,12))==F(7,5)
    assert a*mult==F('82.32')
    # Coefficients of log X and d after replacing log K_1 by log X - d.
    d0=4*6-a*6
    d1=3*a+4-d0
    x0=4*6-2*a*6
    x1=2*(a+2)-x0
    assert (d0,d1,x0,x1)==(-6,25,-36,50)
    assert a*mult+d0+d1*F(1,2)==F('88.82')
    assert 2*a*mult+x0+x1*F(1,2)==F('153.64')
    assert F('88.82')/eta<850 and F('153.64')/eps<850
    assert lam*a/eta<850*(10**6-10)
    assert 1/eta<10
    print('rank coefficients',F('88.82')/eta,F('153.64')/eps,'< 850')


def record_constants():
    # RECORD (43)-(51). h, d, M_1, M_2, H_perp, D, chi.
    # Verify the two entropy identities and the shared shift on a basis.
    for e in range(7):
        h,d,m1,m2,hp,D,chi=[F(e==i) for i in range(7)]
        s,l=h-d,h-2*d
        hp2=4*h-2*(s+m1)-6*hp+4*(l+2*m2)
        assert hp2==6*h-2*(m1-d)-8*(d-m2)-6*hp
        lp=3*D+2*chi-8*m2
        assert (hp2+lp)/2==3*s-3*hp+F(3,2)*D-m1+chi
    # Linear bounds in d/h on [0,1/2].
    for d in (F(0),F(1,2)):
        s=1-d
        assert 9*d+3*s<=6 and 12*d+6*s<=9
        assert s+2*d<=F(3,2)
    assert F(13,6)-F(343,125)+F(7,12)==F(3,500)
    assert 5*(F(1,5)+13)==66
    assert F(1,8)**2+4*F(1,8)+1>F(3,2)
    # z^2 <= 2(1-sqrt(13/16)) < 1/5; lower quadratic coefficients.
    assert F(13,16)>(1-F(1,10))**2
    assert F(15,4)-F(1,8)**2/4>=F(37,10)
    assert 1-F(1,5)/4==F(19,20)
    assert 4*F(19,20)-F(1,2)-F(3,2)-2*F(1,8)>0
    assert 4*(F(37,10)-1)*F(19,20)>9
    # sqrt(11)-1 < 7/sqrt(8).
    assert F(49,8)+1<11 and 4*F(49,8)>(11-F(49,8)-1)**2
    assert (1-F(1,6))**2/6>F(1,12)
    # f_infty - b_0 and the loss bound in powers of sqrt(y).
    assert F(1)-F(2,6)==F(2,3)
    assert F(-4,3)==-2*F(2,3) and F(1,2)+F(1,6)==F(2,3)
    assert 6*6==36
    print('cube entropy coefficients 6 and 36, common root shift and tail margins verified')


def finite_wilson():
    # One spatial point in each direction. Temporal lengths double from 4 through 128.
    # The defining real 2D representation of S3 has trace #{fixed points}-1.
    from itertools import permutations, product
    group=list(permutations(range(3)))
    def mult(g,h):
        return group.index(tuple(group[g][group[h][j]] for j in range(3)))
    inv=[next(h for h in range(6) if mult(g,h)==0) for g in range(6)]
    conj=[[mult(mult(g,h),inv[g]) for h in range(6)] for g in range(6)]
    twice=[3-sum(x==i for i,x in enumerate(g)) for g in group]
    relative=[[twice[mult(x,inv[y])] for y in range(6)] for x in range(6)]
    orbits={}
    for x in product(range(6),repeat=3):
        key=min(tuple(a[j] for j in x) for a in conj)
        orbits[key]=orbits.get(key,0)+1
    states=list(orbits)
    n=len(states)
    def magnetic(x):
        return sum(relative[conj[x[i]][x[j]]][x[j]] for i in range(3) for j in range(i))
    def entries(x,y):
        b=magnetic(x)
        e=[sum(relative[a[j]][i] for i,j in zip(x,y)) for a in conj]
        vals=[orbits[y]*(1<<(24-b-v)) for v in e]
        t=sum(vals)
        return t,b*t,sum(v*w for v,w in zip(e,vals))
    cells=[[entries(x,y) for y in states] for x in states]
    T,B,E=[[[q[i] for q in r] for r in cells] for i in range(3)]
    def by(A,B):
        columns=list(zip(*B))
        return [[sum(a*b for a,b in zip(ai,bj)) for bj in columns] for ai in A]
    def combine(*pairs):
        return [[sum(c*A[i][j] for c,A in pairs) for j in range(n)] for i in range(n)]
    def tr(A):
        return sum(A[j][j] for j in range(n))
    def trby(A,B):
        return sum(x*y for ai,bj in zip(A,zip(*B)) for x,y in zip(ai,bj))
    # One time link can occur twice on a time-space face.
    # The exact two-step insertion counts both incident orientations.
    star=combine((1,by(T,combine((4,B),(3,E)))),(1,by(E,T)))
    T2=by(T,T)
    score=combine((1,B),(1,E))
    score2=combine((1,by(score,T)),(1,by(T,score)))
    assert tr(T2)*tr(T2)>tr(by(T2,T2))
    L=2
    P,Q=T2,score2
    U=[[int(i==j) for j in range(n)] for i in range(n)]
    logs={}
    local={}
    for _ in range(6):
        U=by(U,P)
        Q=combine((1,by(Q,P)),(1,by(P,Q)))
        P=by(P,P)
        L*=2
        logs[L]=F(tr(Q),2*tr(P))
        local[L]=F(trby(U,star),8*tr(P))
        assert logs[L]==L*local[L]
    # d/dx at beta=2 log 2 - x. The per-face normalization is independent of x.
    b=4
    C=lambda t:b*(local[t*b]-local[b])
    assert 2*logs[b]-logs[2*b]==-2*C(2)
    for r in (16,32):
        v=logs[b]/2-F(r-1,r)*logs[r*b//2]+F(r-2,2*r)*logs[r*b]
        assert v==F(r-2,2)*C(r)-F(r-1,2)*C(r//2)
        assert v
    print('S3 full Gauss trace',n,'spatial orbits, exact derivatives through time',L)



def negative_control():
    # K(t)=1+M*2^{-t}. No common four-axis pressure is imposed.
    # 0 <= x - log(1+x) <= x^2/2 on x>=0; all numbers are exact.
    M=1<<100
    def linear_log(terms):
        lo=hi=F(0)
        for t,s in terms:
            x=F(2**t,M)
            a,b=x-x*x/2,x
            lo+=s*(a if s>=0 else b)
            hi+=s*(b if s>=0 else a)
        return lo,hi
    jmin,jmax=linear_log([(1,F(1,2)),(16,-F(31,32)),(32,F(15,32))])
    amin=F(0)
    for t,s in zip((1,2,4,8,16),COSTS['window'][2]):
        amin+=s*linear_log([(t,2),(2*t,-3),(4*t,1)])[0]
    assert 0<jmin<=jmax<F(1,1<<68)
    assert amin>10**9*jmax
    assert (M+2)*2*3>5*(M+4)
    print('two-level contrast: window tariff > 10^9 times j, K(1)/K(2)>5/3')



def bath():
    from math import isqrt
    from itertools import permutations
    # The factorized affinity identity (52).
    for T in (16,32,64):
        coeff=Counter()
        def J(a,b,w):
            assert (a+b)%2==0
            add(coeff,{a:F(1,2),b:F(1,2),(a+b)//2:-1},w)
        J(1,T-1,F(1))
        a=1
        while a<=T//4:
            J(T-2*a,T,F(1,2*a))
            a*=2
        assert coeff==Counter({1:F(1,2),T//2:-F(T-1,T),T:F(T-2,2*T)})
    # Noncommuting six-staple conditionals in the faithful S3 representation.
    group=list(permutations(range(3)))
    def link(staples):
        def weight(u):
            return 1<<sum(1+sum(i==j for i,j in zip(u,group[s])) for s in staples)
        w=list(map(weight,group))
        return [F(6*v,sum(w)) for v in w]
    A=link((0,0,1,1,3,5))
    B=link((0,2,2,3,4,5))
    C=link((0,0,0,1,2,2))
    D=link((0,0,1,2,3,4))
    def mix(a,b):
        return [(u+2*v)/3 for u,v in zip(a,b)]
    rows=[(mix(A,B),mix(C,D)),(mix(A,C),mix(B,D)),(mix(A,D),mix(B,C))]
    M=6
    scale=1<<90
    def interval(x):
        lo=isqrt(x.numerator*scale**2//x.denominator)
        return F(lo,scale),F(lo+1,scale)
    def true(pair):
        p,q=pair
        return [interval(x*y) for x,y in zip(p,q)]
    def two_step(k):
        row=[[r[k] for r in true(pair)] for pair in rows]
        return sum(w*sum(row[1+i%2]) for i,w in enumerate(row[0]))/36
    lo,hi=two_step(0),two_step(1)
    assert 0<lo<=hi<1
    last=F(0)
    for K in (1,2,4,8,16,32):
        def R(t):
            b=F(1)
            z=F(0)
            for n in range(K):
                assert b*b*(n+1)<=1 and b*4**n==comb(2*n,n)
                z+=t*b*(1-t)**n
                b*=F(2*n+1,2*n+2)
            assert 0<=t-z*z<=F(2,K+1)
            return z
        def root(p,q):
            return [M*R(x/M)*R(y/M) for x,y in zip(p,q)]
        row=[root(*pair) for pair in rows]
        value=sum(w*sum(row[1+i%2]) for i,w in enumerate(row[0]))/36
        assert last<value<=lo and (hi-value)**2<=F(8*M*2,K+1)
        last=value
    # Exactly integrate one batch of the positive estimator, m=2, B=mM.
    n=2*M
    a=sum(row[0])/6
    b=a/M
    moments=[sum(F(comb(n,i))*b**i*(1-b)**(n-i)*F(i*M,n)**r
                 for i in range(n+1)) for r in (0,1,2)]
    assert moments[:2]==[1,a]
    assert moments[2]==a*a+M*a*(1-b)/n<=1+F(M,n)
    assert moments[2]<=a*(1+F(M,n))
    # Entire-prefix clipping. The path-conditional loss is dominated by
    # the one with every group success parameter equal to one.
    def clipped_loss(a1,a2):
        def binomial(c):
            return [F(comb(n,i))*c**i*(1-c)**(n-i) for i in range(n+1)]
        x,y=binomial(a1/M),binomial(a2/M)
        loss=sum(u*v*max(F(0),F(i*j*M*M,n*n)-1)
                 for i,u in enumerate(x) for j,v in enumerate(y))
        return loss/(a1*a2)
    worst=clipped_loss(F(1),F(1))
    assert (2*worst)**2<=(1+F(M,n))**2-1 and worst<F(2,3)
    for u in (F(1,3),F(7,8),F(1)):
        for v in (F(1,2),F(5,6),F(1)):
            assert 0<=clipped_loss(u,v)<=worst
    print('whole-prefix clipping: rational size-biased comparison verified')
    # Normalization-free Bernoulli rejection in section 3.
    for zeta in (F(1,100),F(1,4),F(2,3),F(1)):
        D=16
        assert sum((1-zeta)**i for i in range(D))/D==(1-(1-zeta)**D)/(D*zeta)
    print('positive Wilson heat bath: S3 six-staple mixtures, two-step affinities and moments verified')



def sixteen():
    # PREFIX (60) and (61). Existing coefficients in their stored order.
    rows={
      'short':('C0001 D1402', F(7,400), F(9885,10000),
               '-25/69 -1/23 8/69 58/69 -4/207 -2/69 -125/207 -50/69 116/207 -203/207 -1/3 -50/69 18/23 -50/69 1 1'),
      'small':('C0112', F(9,200), F(9933,10000),
               '-68/875 -102/875 91/250 -18/35 -3/5 -1/5 0 0 0 12/35 -17/35 -1881/1750 39/875 303/875 909/1750 303/250 -12/35 101/125 -31/35 -313/250 -1/5 0 1')}
    for tag,(new,step,k,changes) in rows.items():
        s,c,a,text=COSTS[tag]
        names=['C'+s+str(i) for i in range(3)]+text.split()[::2]+new.split()
        weights=list(a)+list(map(F,text.split()[1::2]))+[F(0)]*len(new.split())
        delta=list(map(F,changes.split()))
        assert len(delta)==len(names)==len(weights)
        b=[v+step*x for v,x in zip(weights,delta)]
        assert min(b)>0
        raw=Counter()
        for i,(key,w) in enumerate(zip(names,b)):
            add(raw,row(key),w if i<3 else -w)
        V=Counter()
        for t,v in raw.items():
            for i in range(7-t[-1]):
                V[shift(t,i)]-=v/c
        V={t:v for t,v in V.items() if v}
        assert max(t[-1] for t in V)<=5
        assert sum(V.values())==1 and sum(2**sum(t)*v for t,v in V.items())==0
        add(raw,V,c)
        add(raw,{shift(t,1):v for t,v in V.items()},-c)
        assert not raw
        def kind(t):
            return shift(t,-t[0])
        known={kind(t) for t in multi(range(3),4)}
        needed={kind(t) for t in V}
        depth=0
        while not needed<=known:
            more=set()
            for key in names[:-len(new.split())]+LEFT[tag].split():
                missing=[kind(t) for t in row(key) if kind(t) not in known]
                if len(missing)==1:
                    more.add(missing[0])
            assert more
            known.update(more)
            depth+=1
        # k/2 * (1-x^15)^2 minus the tariff divided by x^2.
        p=[F(0)]*31
        p[0],p[15],p[30]=k/2,-k,k/2
        for t,v in zip((2,4,8),b[:3]):
            p[t-2]-=2*v
            p[2*t-2]+=3*v
            p[4*t-2]-=v
        for _ in range(2):
            for i in range(1,len(p)):
                p[i]+=p[i-1]
            assert p.pop()==0
        n=len(p)-1
        def taylor(left,h):
            return [sum(p[i]*comb(i,j)*left**(i-j)*h**j for i in range(j,n+1))
                    for j in range(n+1)]
        def parts(left,right,level):
            t=taylor(left,right-left)
            coeff=[sum(c*comb(n-j,h-j) for j,c in enumerate(t[:h+1]))
                   for h in range(n+1)]
            if min(coeff)>0:
                return 1
            assert level<20
            mid=(left+right)/2
            return parts(left,mid,level+1)+parts(mid,right,level+1)
        assert min(taylor(F(1),F(1)))>0
        count=parts(F(0),F(1),0)
        print('sixteen',tag,'recovery',depth,'positive intervals',count+1,
              'k',k,'threshold',c/(k+F(1,10000)))


def main():
    p={k:potential(k) for k in COSTS}
    for k in PRESSURE:
        pressure_and_closure(k,p)
    knots()
    sixteen()
    spectral('spectrum',F(25909,10000))
    spectral('cross',F(19103,5000))
    crossing()
    residual()
    rank_constants()
    record_constants()
    finite_wilson()
    bath()
    negative_control()


if __name__=='__main__':
    main()
