import sys
from decimal import Decimal as D
sys.path.insert(0,'math_tools/handoffs/2026-12-03/adaptive-seed')
from seed import I, n as nt, odds, propagate
def F(s,r):
    return (1+r.power(s))/(1+r).power(s)
P0=I('.996032')
lam=I('.89')
def capital(p):
    return (1+(2*p-1).sqrt())/2
def gate(p):
    a=capital(p)
    return (a.power(I(12)/5)+(1-a).power(I(12)/5)).power(I(5)/6)
half=I('.5')
assert (1-lam*I(7)/6*half.power(I(1)/6)).low>0
assert (half+lam*(1-half.power(I(7)/6))).high<D('.994')
assert (I('.96')+lam*(1-gate(I('.96')))).high<D('.996')
assert (1-capital(I('.96'))).high<D('.021')
e=I('.021')
assert (2*e.sqrt()/(3*(1-e))).high<D('.10')
assert (P0*I('.90')).low>lam.high
rs={(8,14):('.0128745883','.0160828148','.0202506935','.97995'),
    (9,16):('.0080782951','.0129439880','.0215229491','.98981'),
    (10,18):('.0041436985','.0091969837','.0225674889','.996032')}
need={}
for (n,M),(x,y,z,cut) in rs.items():
    s=I(12)/n
    eta=I(M)/n
    r1,r2,r3=map(I,(x,y,z))
    assert nt(M)==n
    assert F(eta,r1).low>F(s,r2).high
    assert F(eta,r2).low>F(s,r3).high
    assert (-eta*r3.ln()).low>(-2*odds(I('.9382')).ln()).high
    need[n]=F(s,r1)
    assert I(cut).power(eta/2).low>need[n].high
    print('time, length, first, certified lattice rate',n,M,need[n].high,
          propagate(M,512,p='.9382')['lattice_rate_lower'])
def envelope(P,Q,n,M):
    B=1/I(P).sqrt()
    def h(a):
        v=(1-a*a)/(B-a)
        return a*a*a*a+(B-a)*v*v*v
    lo,hi=(1/B).high,D(1)
    assert h(I(lo)).high<D(Q)<h(I(hi)).low
    for _ in range(90):
        mid=(lo+hi)/2
        val=h(I(mid))
        if val.high<D(Q): lo=mid
        else:
            assert val.low>D(Q)
            hi=mid
    A=I(lo,hi)
    v=(1-A*A)/(B-A)
    def T(k): return A.power(k)+(B-A)*v.power(k-1)
    return T(I(M)/6)/T(I(n)/6).power(I(M)/n)
for P,Q,n,M in [('.20','.99985',10,18),('.60','.99968',10,18),
                ('.80','.99949',10,18),('.90','.99903',9,16),
                ('.92','.99877',9,16),('.93','.99844',8,14)]:
    val=envelope(P,Q,n,M)
    print('two inputs',P,Q,n,val.low)
    assert val.low>need[n].high

models=[('A','.009764623956424679','.006802157796122727',
         '.08806884748942796','.05705209384029056'),
        ('B','.01677247017339826','.0001',
         '.05315418095962986','.05650104024845885')]
def logZ(*sides):
    V=1
    for l in sides: V*=l
    ans=sum((V//l)*((1+a.power(I(l)/3)).ln()+(1+b.power(I(l)/3)).ln()) for l in sides)
    return ans+(1+c.power(I(V)/1296)).ln()+(1+10*d.power(I(V)/81)).ln()
def pur(t,*C): return (logZ(2*t,*C)-2*logZ(t,*C)).exp()
def box(t,L): return pur(t,L,L,L)
def f(i):return float(i.low)
for name,*pars in models:
    a,b,c,d=map(I,pars)
    for t,L,v in [(3,3,'.08671'),(3,6,'.00053610'),(6,6,'.80071')]:
        out=box(t,L)
        assert D(v)-D('1e-12')<out.low<=out.high<D(v)+D('1e-12')
    P=box(10,12)
    U=pur(12,10,12,12)
    net=1-P-lam*(1-U)
    print(name,'p6 p8 p9 p10 p12, U, net',*[f(box(t,12)) for t in [6,8,9,10,12]],f(U),f(net))
    assert net.high<D('.003968')
    if name=='A':
        assert box(6,12).low>D('.612999999999') and box(6,12).high<D('.613000000001')
        assert box(12,12).low>D('.99985')
        print('fixed six, spatial doubling')
        for k in range(3):
            U0=pur(12,6,*([24]*k+[12]*(2-k)))
            P1=pur(6,*([24]*(k+1)+[12]*(2-k)))
            print(k+1,f(U0),f(P1))
    else:
        assert D('.20549')<box(6,12).low<box(6,12).high<D('.5')
        assert P.high<P0.low and box(9,12).high<D('.98981')
        v=(logZ(18,12,12,12)-I(18)/10*logZ(10,12,12,12)).exp()
        v1=(logZ(18,12,12,12)-I(12)/10*logZ(18,10,12,12)).exp()
        assert v.high<need[10].low and v1.low>need[10].high
        print('B exact numerator, first corrected',f(v),f(v1))
# Upper bounds on the old lower-bound iteration, using .614 above the A value.
s=I(12)/7
t=I(13)/7
r=odds(I('.614')).power(I(7)/6)
for _ in range(2):
    lo,hi=D('1e-20'),D(1)
    target=F(t,r)
    for __ in range(80):
        mid=(lo+hi)/2
        if F(s,I(mid)).low>target.high:lo=mid
        else:hi=mid
    assert F(s,I(lo)).low>target.high
    r=I(lo)
assert F(t,r).high<I(2).power(1-s).low
print('old step, third-axis bound at .614',F(t,r).high)
