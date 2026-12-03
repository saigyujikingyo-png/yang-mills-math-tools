"""Upper area under the even-frequency deficit by integer rectangles, no floating point."""
from fractions import Fraction as Q
from math import factorial as fac,prod,isqrt
import json


def area(n=4096):
    # J=(35/128)*pi. I = int_{-1}^1 (1-t^2)^8 dt.
    I=2*prod(Q(2*i,2*i+1) for i in range(1,9))
    j=prod(Q(2*i-1,2*i) for i in range(1,5))
    assert j==Q(35,128)
    L=I/j**2
    # pi=16 atan(1/5)-4 atan(1/239) with alternating bounds.
    pi0=16*sum(Q((-1)**i,(2*i+1)*5**(2*i+1)) for i in range(8))-Q(4,239)
    assert pi0>Q(314159,100000)
    assert sum(Q(16**i,fac(i)) for i in range(41))>8000000
    b=Q(41,50)
    tail=4*b/((1+b)*(1-b*b)*L*8000000)
    # cosh(i/n) >= C / cd from degree 32. The polynomial in the
    # numerator of the even-frequency transform uses (i+1)/n and pi_lower.
    cd=fac(32)*n**32
    coeff=[cd//(fac(2*k)*n**(2*k)) for k in range(17)]
    den=[(j*314159*n)**2 for j in (1,3,5,7)]
    db=prod(den)
    scale=10**15
    pref=Q(b,(1+b)*L)*50**2
    accum=0
    for i in range(n*16):
        u=i*i
        C=0
        for v in reversed(coeff):
            C=C*u+v
        w=(200000*(i+1))**2
        bden=db*C
        bnum=min(bden,prod(v+w for v in den)*cd)
        num=pref.numerator*cd*(bden+bnum)
        d=pref.denominator*((50**2+41**2)*cd+(50**2-41**2)*C)*bden
        accum+=(scale*num+d-1)//d
    loss=Q(accum,n*scale)+tail
    eta=b/(1+b)-loss
    assert eta>Q(3002,10000)
    return dict(intervals=16*n,I=I,J_over_pi=j,L=L,tail_upper=tail,
                inner_sum_ceiling=accum,scale=scale,eta_lower=eta,
                floor_billionths=eta*10**9//1,old_upper=Q(3499,5000))


def surdsqrt(z,n=10**14):
    v=isqrt(z.numerator*n*n//z.denominator)
    return Q(v,n),Q(v+1,n)


def angle(p,q):
    if not 0<=q<p<=1:
        raise ValueError('need 0 <= old < new <= 1')
    r=surdsqrt(p*q)[1]+surdsqrt((1-p)*(1-q))[1]
    if r>=1:
        raise ValueError('need more square-root precision')
    y=1-r
    mass=sum(y**i/i for i in range(1,17))
    return r,mass


def audit():
    result=area()
    rows=[]
    for p in ['.72','.75','.8','.84','.9']:
        r,h=angle(Q(p),result['old_upper'])
        rows.append(dict(p=p,overlap_upper=r,Delta_times_s2_floor_1e9=h*10**9//1))
    assert angle(Q('.9'),Q('.749'))[1]>Q(1,50)
    assert rows[-1]['Delta_times_s2_floor_1e9']>33600000
    result['gaps']=rows
    return result


if __name__=='__main__':
    print(json.dumps(audit(),sort_keys=True,default=str,indent=2))
