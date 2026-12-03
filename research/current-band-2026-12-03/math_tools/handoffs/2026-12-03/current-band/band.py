"""Five moments or a longer same-wave table. All costs are rational upper bounds."""
from fractions import Fraction as Q
from math import prod,comb
import sys
import json


def upper(x,k):
    if not x:
        return Q(0)
    if x<0:
        raise ValueError('negative power input')
    # Scale relative to magnitude so a tiny ratio is not rounded to zero.
    bit=(x.numerator.bit_length()-x.denominator.bit_length())//k
    lo=0
    hi=1<<52
    unit=Q(2)**(bit-50)
    assert (hi*unit)**k>=x
    while hi-lo>1:
        v=(hi+lo)//2
        if (unit*v)**k>=x:
            hi=v
        else:
            lo=v
    y=unit*hi
    assert (y-unit)**k<x<=y**k
    return y


def phi(pitch,z,hits=1):
    r=len(pitch)
    if r not in (1,2,3) or min(pitch)<=0 or hits<1:
        raise ValueError('need one to three positive integer pitches and a multiplicity')
    N=prod(pitch)*hits
    if z==0:
        return Q(0)
    if r>1:
        return min(Q(1),Q(r,r-1)*upper(Q(N),r)*z)
    # Outward upper bound using the elementary atanh series for a normalized logarithm.
    x=1+1/(N*z)
    b=max(0,x.numerator.bit_length()-x.denominator.bit_length()-1)
    w=x/2**b
    while w>=2:
        b+=1
        w/=2
    def log_upper(y):
        a=(y-1)/(y+1)
        return 2*(sum(a**(2*i+1)/(2*i+1) for i in range(14))+a**29/(29*(1-a*a)))
    return min(Q(1),2*N*z*(b*log_upper(Q(2))+log_upper(w)))


def evaluate(c,m,a,pitch,edges,hits):
    if m<1 or len(a)<1 or len(c)<2*m+2*len(a) or min(c)<0 or edges<=0:
        raise ValueError('need c[2n..2n+2m+2k-1], k coefficients and positive m, edges')
    def r(j):
        return sum(x*y*c[j+i+l] for i,x in enumerate(a) for l,y in enumerate(a))
    W=r(0)
    d=W-r(1)
    D=W-r(2*m)
    if not (W>=D>=d>0):
        raise ValueError('nonpositive or inconsistent costs')
    eta=(W-2*r(1)+r(2))/d
    eta_m=(d-r(2*m)+r(2*m+1))/D
    if not 0<eta_m<=eta<=1:
        raise ValueError('failed necessary spectral comparison')
    cone=Q(120711,100000)
    assert (2*cone-1)**2>=2
    base=phi(pitch,cone*eta_m)
    many=phi(pitch,cone*eta_m,hits)
    cap=180*edges*upper(eta_m,4)
    return dict(W=str(W),d=str(d),D_m=str(D),eta=str(eta),eta_m=str(eta_m),
                D_local_fraction=str(base),g_local_fraction=str(min(1,2*base)),
                Gaussian_local_fraction=str(base/2),Gaussian_low_hit_fraction=str(many/2),
                Gaussian_block_fraction=str(min(Q(1,2),cap)),Gaussian_single_sum_fraction=str(cap))


def line(data):
    c=list(map(Q,data['moments']))
    a=list(map(Q,data['a'])) if 'a' in data else [-c[1]/c[0],Q(1)]
    return evaluate(c,int(data['m']),a,list(map(int,data['pitch'])),int(data['edges']),int(data.get('hits',1)))


def test():
    tabs=0
    snapshots=[]
    for n in (2,4,16,64,512):
        for m in (1,2,8):
            c=[Q(1,comb(j+2*n+6,6)) for j in range(2*m+4)]
            for a in [[Q(1),Q(0)],[-c[1]/c[0],Q(1)],[Q(-1),Q(1)]]:
                for pitch in [[4],[4,4],[4,4,4]]:
                    r=evaluate(c,m,a,pitch,7,2)
                    assert Q(r['D_local_fraction'])<=2*Q(r['Gaussian_low_hit_fraction'])
                    if n==512 and m==8 and a[1] and -1<a[0]<0:
                        snapshots.append(dict(r=len(pitch),D_local=r['D_local_fraction'],eta_m=r['eta_m']))
                    tabs+=1
    # Hilbert model on the Brillouin torus. Source uniform in frequency cube.
    # Quadratic Taylor lower bound on sinc, fixed-width upper by sinc <= 1.
    out=[]
    for n in (4,8,16,32,64,128,256):
        a=Q(1,4*n)
        s=sum((1-(Q(22,7)*a*j)**2/6)**2 for j in range(-2*n,2*n+1))*a
        assert s**3>Q(2,5)
        out.append(dict(n=n,fixed_three_sites_upper=str((3*a)**3),
                        growing_width=4*n+1,lower_millionths=(s**3*10**6).__floor__()))
    return dict(rows=tabs,snapshots=snapshots,cone_control=out)


if __name__=='__main__':
    if sys.argv[1:]==['row']:
        result=line(json.load(sys.stdin,parse_float=Q))
    elif len(sys.argv)==1:
        result=test()
    else:
        raise SystemExit('usage: band.py [row]')
    print(json.dumps(result,indent=2,sort_keys=True))
