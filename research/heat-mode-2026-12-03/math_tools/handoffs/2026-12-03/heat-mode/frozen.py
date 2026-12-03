"""Re-evaluate the eight frozen endpoints, including a rational t(31) bracket."""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt, floor, ceil
from hashlib import sha256
from modes import exp_minus_two, bound, W,B,C, bary, design
import csv
import json


base=Path(__file__).resolve().parent.parent/'corner-arms'
S=10**27


def root(x):
    a=isqrt(x.numerator*S*S//x.denominator)
    return F(a,S), F(a+1,S)


def atan(x):
    assert 0<x<F(1,2)
    # Decreasing alternating series, through powers 79 and 81.
    a=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(40))
    return a, a+x**81/81


def critical():
    a,b=atan(F(1,5))
    c,d=atan(F(1,239))
    half=(8*a-2*d,8*b-2*c)
    s0,s1=root(F(31))
    def compare(x):
        # CDF=1/2 + int_0^theta cos^30/(2*int_0^(pi/2) cos^30).
        z=F(31)/(31+x*x)
        lower=atan(x/s1)[0]
        upper=atan(x/s0)[1]
        l,h=half
        for j in range(1,16):
            a=x*z**(j-1)/(31+x*x)
            lower=((2*j-1)*lower+a*s0)/(2*j)
            upper=((2*j-1)*upper+a*s1)/(2*j)
            l=(2*j-1)*l/(2*j)
            h=(2*j-1)*h/(2*j)
        return 80*lower-79*h,80*upper-79*l
    lo,hi=F('2.6519126890307'),F('2.6519126890309')
    assert compare(lo)[1]<0<compare(hi)[0]
    return lo,hi


def frozen():
    csvfile=base/'chains.csv'
    assert sha256(csvfile.read_bytes()).hexdigest()=='1f5e9ffb627cb99cb4f17a7281a7d63e97ee943436fea45f67be16c75c4b6e49'
    chains=[[F(0)]*8 for _ in range(32)]
    with csvfile.open() as f:
        n=0
        for row in csv.reader(f):
            i,j=divmod(n,192)
            assert [int(row[0]),int(row[1])]==[i,j] and len(row)==14
            for k in (0,1):
                h,d,g=map(F,row[8+3*k:11+3*k])
                for r,z in enumerate([h,d-F(2,5)*h,d-h,design*h-g]):
                    chains[i][4*k+r]+=z/192
            n+=1
    assert n==6144
    q0,q1=critical()
    original=[r for r in json.loads((base/'report.json').read_text())['rows'] if 'joint_lower' in r]
    assert len(original)==8
    lows=[]
    out=[]
    for sample,ref in zip(zip(*chains),original,strict=True):
        m=sum(sample)/32
        s0,s1=root(sum((x-m)**2 for x in sample)/(32*31))
        lo,hi=m-q1*s1,m-q0*s0
        assert abs(float(lo)-ref['joint_lower'])<5.1e-14
        assert abs(float(hi)-ref['joint_lower'])<5.1e-14
        out.append(dict(t=ref['lag'],name=ref['label'],lo_e16=floor(lo*10**16),
                        hi_e16=ceil(hi*10**16),mean=float(m),se=float(s1)))
        lows.append(lo)
    assert all(v>0 for v in lows[:4]) and all(v<0 for v in lows[4:])
    return out,lows[:4]


def sharpen(raw):
    # One additional conservative rounding for the displayed, inherited rectangle.
    h,a,d,g=map(F,['.0003433247956','.0008898176422','.0006833357675','.00004535016528'])
    assert all(x<r for x,r in zip((h,a,d,g),raw))
    lo,hi=exp_minus_two()
    old=(13*hi+22*hi**8)/35
    old_gap=(1-old)*h+8*(lo-hi**8)*g/7
    assert old<F('.050267462') and old_gap>F('.00033308098')
    ul,u=bound(W,lo,hi)
    b,bh=bound(B,lo,hi)
    c,ch=bound(C,lo,hi)
    split=F(5,3)*(a-d)
    assert split>h and F(1,20)-ul-F(3,5)*c<0<F(1,20)-u
    assert 1-u-F(3,5)*ch>0
    # Minimize in H, using the active lower contrast on each side of the crossing.
    gap=(1-u-F(3,5)*c)*h+b*g+c*a
    twentieth=(F(1,20)-u)*split+b*g+c*d
    prem=b*g+c*d
    assert gap>F('.0003339993985') and twentieth>F('.0000078403528')
    assert prem>F('.0000078299375')
    # Both minima admit nonnegative contact weights in the relaxed spectral problem.
    contacts=[]
    for z in (h,split):
        y=design-g/z
        D=max(1+d/z,F(2,5)+a/z)
        w=bary(y,D)
        assert min(w)>0
        contacts.append(dict(H=str(z),mass=list(map(float,w))))
    return dict(old_gap_low_e16=floor(old_gap*10**16),cut=str(split),
                ratio_high_e14=ceil(u*10**14),absolute_low_e16=floor(gap*10**16),
                twentieth_low_e16=floor(twentieth*10**16),plane_low_e16=floor(prem*10**16),
                contact_spectra=contacts,scope="t=2 only, inherited joint working event")


if __name__=='__main__':
    rows,lower=frozen()
    print(json.dumps(dict(student=list(map(str,critical())),endpoints=rows,
                         joint=sharpen(lower)),indent=2))
