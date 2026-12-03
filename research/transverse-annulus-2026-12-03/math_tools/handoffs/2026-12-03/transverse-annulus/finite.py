"""Independent reconstruction and rational dual on all momenta of the frozen 6^3 x 8 experiment."""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import csv
import json
from math import sqrt
from statistics import fmean, stdev

from scipy.special import betaincinv

BASE = Path(__file__).resolve().parent
PARENT = BASE.parent / 'corner-arms'
ONE = F(1)
AXES = range(3)


def number(x):
    return float('%.13g' % x)


def eight():
    with (PARENT/'chains.csv').open() as f:
        raw = list(csv.reader(f))
    assert len(raw) == 32*192
    cut = betaincinv(31/2, .5, .05/4)
    t = sqrt(31*(1-cut)/cut)
    results = []
    old = json.loads((PARENT/'report.json').read_text())
    for offset in [8,11]:
        vals = []
        for b in range(32):
            r = raw[192*b:192*b+192]
            assert all(list(map(int, row[:2])) == [b, k] for k, row in enumerate(r))
            h,d,g = [fmean(float(row[j]) for row in r) for j in range(offset,offset+3)]
            vals.append((h,d-.4*h,d-h,.45*h-g))
        for row in zip(*vals):
            results.append(fmean(row)-t*stdev(row)/sqrt(32))
    reference = [v['joint_lower'] for v in old['rows'] if 'joint_lower' in v]
    assert len(reference) == 8
    assert all(f'{x:.10g}' == f'{y:.10g}' for x,y in zip(results, reference))
    conservative = list(map(F, ['.0003433247956','.0008898176422','.0006833357675','.00004535016528']))
    assert all(0 < l < x for l,x in zip(conservative,results))
    assert all(x<0 for x in results[4:])
    return results,conservative


def corner(q,k):
    return (1+q*q+q*(1 if k in (1,3) else -2))/(1-q*q)


def heatmajor(x, n=42):
    # Taylor at 2, then raise the positive endpoints to the x-th power.
    assert n % 2 == 0
    term = ans = ONE
    for j in range(1,n+1):
        term *= -F(2,j)
        ans += term
    lo = ans-2*term/(n+1)
    assert 0 < lo < ans < 1
    return lo**x,ans**x


def data(p):
    s = (0,1,3,4,3,1)
    k = [s[i] for i in p]
    for i in AXES:
        x,y,z = k[i],k[(i+1)%3],k[(i+2)%3]
        d = corner(F(12,25),x)*corner(F(7,20),y)*corner(F(7,20),z)
        yield y+z,d,((1-F(y,4))*(1-F(z,4)))**8


def positive(diag):
    # O1+O2+O3=0, and a transverse zero kills its individual coordinate.
    if len(diag) <= 1:
        return True
    if len(diag) == 2:
        return sum(diag) >= 0
    x,y,z = diag
    return min(x+y,y+z,z+x,x*y+y*z+z*x) >= 0


def dual():
    allm = [tuple(data(p)) for p in product(range(6),repeat=3)]
    assert len(allm)==216
    z = next(data((3,3,3)))[1]
    low = next(data((1,1,0)))[1]
    high = next(data((2,2,2)))[1]
    ext = next(data((1,3,3)))[1]
    g0 = F(9,20)
    def line(upper):
        b = (low-upper)*8/7
        c = upper-b/8
        return b,c,1-c-b*g0,high-c-b/6
    beta,c,l,k = line(z)
    beta0,c0,l0,k0 = line(ext)
    assert 0<l<F(3,5) and 0<l0<l and k>0
    assert min(k-k0,beta-beta0)>0
    heat = {j:heatmajor(j) for j in range(1,9)}
    assert all(u-v < F(1,10**33) for v,u in heat.values())
    # Interpolate rational upper values at the three active frequencies.
    up = {j:heat[j][1] for j in heat}
    def coefficients(a,b,d):
        slope = (a-d)*8/7
        bonus = (d+slope/24-b)/k
        assert 0 < beta*bonus < slope and slope+beta*bonus>0
        return slope,bonus,d+slope*(g0-F(1,8))-l*bonus
    slope,bonus,cap = coefficients(up[1],up[6],up[8])
    # Lazy walk, N=8, on exactly the same circle.
    lazy_slope,lazy_bonus,lazy_cap = coefficients(F(3,4)**8,F(1,4)**16,F(0))
    dlambda = []
    for v in allm:
        band,thermal,lazy = [],[],[]
        for j,d,s in v:
            if not j:
                continue
            assert min(1,j) == 1 and j<=8
            i = int(2<=j<=7)
            r = d-c-beta/j
            band.append(k*i-r)
            thermal.append(up[8]+slope*(F(1,j)-F(1,8))-bonus*r-up[j])
            lazy.append(lazy_slope*(F(1,j)-F(1,8))-lazy_bonus*r-s)
            assert k0*i + c0 + beta0/j >= d
        dlambda.append(min(band, default=F(0)))
        assert all(positive(diag) for diag in (band,thermal,lazy))
    assert min(dlambda)<0     # independent coordinates would be unsound
    assert len([d for r in allm for d in r if d[0]])==630
    end, (h,m,n,g) = eight()
    hstar = (m-n)*5/3
    assert hstar>h
    mass = (n+beta*g+l*hstar)/k
    assert mass>F('0.0001426018456') and l/k>F('.04624163095')
    # Saturation with a common O1+O2+O3=0 at each active momentum.
    for H,W,D,G in [(ONE,l/k,ONE,g0),(hstar,mass,hstar+n,g0*hstar-g)]:
        a = (G-H/8-W/24)*8/7
        b = H-a-W
        assert min(a,b,W)>0 and a*low+b*z+W*high == D
        assert a+b/8+W/6 == G
        for p,jd in [((1,1,0),(1,low)),((3,3,3),(8,z)),((2,2,2),(6,high))]:
            assert all((j,d)==jd for j,d,s in list(data(p))[:2])
    assert cap < F('.049969735') and lazy_cap < F(85293,2293760)
    absolute_heat=(1-cap)*h+(slope+beta*bonus)*g+bonus*(m-F(3,5)*h)
    absolute_lazy=(1-lazy_cap)*h+(lazy_slope+beta*lazy_bonus)*g+lazy_bonus*(m-F(3,5)*h)
    assert min(1-cap-F(3,5)*bonus,1-lazy_cap-F(3,5)*lazy_bonus)>0
    assert absolute_heat>F('.0003339993985') and absolute_lazy>F('.0003364270861')
    return dict(chains=32,frames=6144,event_credit='same eight working lower endpoints',
                lower=list(map(number,end)),safely_rounded=[str(v) for v in (h,m,n,g)],
                momentum_triples=len(allm),nonzero_components=630,
                coefficients={key:str(val) for key,val in dict(d0=z,d1=low,d6=high,d8_single=ext,
                  beta=beta,c=c,L=l,K=k,relative=l/k,absolute=mass,Hstar=hstar).items()},
                absolute=number(mass),relative=number(l/k),relative_one_component=number(l0/k0),
                heat_upper=number(cap),heat_bonus=number(bonus),lazy_upper=str(lazy_cap),
                heat_loss_lower=number(absolute_heat),lazy_loss_lower=number(absolute_lazy),
                lazy_decimal=number(lazy_cap),max_without_sumzero=number(-min(dlambda)))


def floor():
    q = F(12,25)
    mult = 2*q/(1-q*q)*F(13,27)**2
    out = {}
    for key,L in [('fixed',F(1,1024)),('improved',F(11,9216))]:
        limit = L/(11676+L)
        data = {}
        for n in [2,4,8,32,128,1024]:
            r = limit*(2*n+6)/(2*n+11)
            u = L*r*r*(1-r/limit)
            assert 0<r<limit and 0<u<1
            assert 3*(F(200,40**2)+F(3200,16000))<=1
            square = (mult/F(81920000))**2 * u**5 * r**(2*n-4)
            with localcontext() as ctx:
                ctx.prec = 22
                dv = (Decimal(square.numerator)/Decimal(square.denominator)).sqrt()
                data[n] = format(dv,'.11E')
            if n == 2 and key=='fixed':
                assert square>F('1e-54')**2
        out[key] = dict(L=str(L),limit=str(limit),lower_decimal=data)
    count=0
    for n in range(4,22,2):
        for k in range(10):
            x=F(k,10)
            for g in (F(0),F(-1,2),F(-1)):
                y=(1-x**n)*(1-x*x)/((1+x**n)*(1+x*x-2*x*g))
                assert 0<=y<=1
                # cosine recurrence for an actual permissible n-th root of unity
                if g==0 and n%4 or g==-F(1,2) and n%3:
                    continue
                c=[F(1),g]
                for _ in range(2,n):
                    c.append(2*g*c[-1]-c[-2])
                assert y==sum(r*(x**j+x**(n-j)) for j,r in enumerate(c))/(1+x**n)
                count+=1
    out['spatial_transfer_pairs']=count
    return out


if __name__=='__main__':
    print(json.dumps(dict(circle=dual(),microscopic=floor()),indent=2,sort_keys=True))
