"""Signed quadratic forms on the complex cancellation disk using one three-word cohort at a time."""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from math import isqrt
from itertools import combinations_with_replacement, product

import numpy as np

PRESENTATION = F(1,10**16)
UNIT = 10**24
PAIRS = tuple(combinations_with_replacement(range(3),2))
CENTER = F(1,20)


def padded(values):
    return F(values[0])-PRESENTATION,F(values[1])+PRESENTATION


def dot(coef, intervals):
    terms=[sorted((a*x,a*y)) for a,(x,y) in zip(coef,intervals,strict=True)]
    return tuple(sum(entry[i] for entry in terms) for i in (0,1))


def multiply(x,y):
    values=[a*b for a,b in product(x,y)]
    return min(values),max(values)


def intersect(x,y):
    lo,hi=max(x[0],y[0]),min(x[1],y[1])
    assert lo<=hi
    return lo,hi


def upper_root(x):
    assert x>=0
    return F(isqrt(x.numerator*UNIT**2//x.denominator)+1,UNIT)


def slope(root,side):
    bands=[]
    for f in ("paired-prefix/source.npz","rest-pair/final.npz"):
        with np.load(root/f,allow_pickle=False) as ar:
            m=ar["frames"][0 if side==4 else 1,:,:,48:50]
        values=[sum((F.from_float(r)-F(17,16)*F.from_float(b) for b,r in row),F())/len(row) for row in m]
        n=len(values)
        mean=sum(values)/n
        se=upper_root(sum((v-mean)**2 for v in values)/(n*(n-1)))
        pad=F(33,16*10**9)
        norm_hi=upper_root(F(side))
        norm_lo=norm_hi-F(1,UNIT)
        bands.append(multiply((mean-4*se-pad,mean+4*se+pad),(1/norm_hi,1/norm_lo)))
    return intersect(*bands)


def band(values):
    with localcontext() as ctx:
        ctx.prec=55
        # Decimal.from_float retains the complete binary observation; convert only at output.
        means=[sum((Decimal.from_float(float(v)) for v in row),Decimal(0))/len(row) for row in values]
        n=len(means);mean=sum(means)/n;se=(sum((v-mean)**2 for v in means)/(n*(n-1))).sqrt()
        # Covers final decimal rounding as well as the upstream row's numerical pad.
        pad=Decimal("1e-9")+Decimal("1e-23")
        return F(mean-4*se-pad),F(mean+4*se+pad)


def costs(q, words):
    return dot([q[i]*q[j]*(1 if i==j else 2) for i,j in PAIRS],words)[1]


def share(c,d,h,w):
    return max(F(),c/upper_root(d)-upper_root(h))**2/w


def disk(root, old, side, data, coeff, radii):
    assert data.shape==(32,32,27)
    slopes=[padded(old["rows"]["new_P_time1_6bare"]["endpoints"]),slope(root,side),
            padded(old["intersection_source"]["m1"])]
    source=old["intersection_source"];mn=padded(source["mn"])
    d11=padded(source["d11"])[1]; d1n=max(map(abs,padded(source["d1n"])))
    dnn=padded(source["dnn"])[1]
    h=[band(data[:,:,i]) for i in range(6)]
    w=[band(data[:,:,18+i]) for i in range(6)]
    for i,name in ((0,"new_P_single_W"),(3,"new_B_W"),(5,"new_M_W")):
        w[i]=intersect(w[i],padded(old["rows"][name]["endpoints"]))
    alpha=(F(53988,10**6),F(244,4096)) if side==4 else (F(47070,10**6),F(232,4096))
    at=[]
    for a,k in zip(alpha,("mirror","svd"),strict=True):
        anchor=old["weak"][k]
        cov=[padded(anchor["transverse_P"]["C"]),padded(anchor["slab_B"]["C"]),
             dot((1,CENTER-a),(mn,slopes[2]))]
        at.append(dot(coeff,cov))
    s=dot(coeff,slopes); hc=costs(coeff,h);wc=costs(coeff,w)
    out=[]
    for r in radii:
        du=d11*r*r+2*d1n*r+dnn
        # Each real-part enclosure is valid throughout the disk for that same complex time wave.
        re=[dot((1,1),(x,multiply(s,(a-CENTER-r,a-CENTER+r)))) for x,a in zip(at,alpha,strict=True)]
        x,y=intersect(*re)
        inner=share(max(F(),x,-y),du,hc,wc)
        exterior=share(max(F(),slopes[2][0]*r-max(map(abs,mn))),du,h[5][1],w[5][1])
        out.append({"radius":float(r),"word":[str(v) for v in coeff],
                    "H_upper":float(hc),"W_upper":float(wc),
                    "inside":float(inner),"outside":float(exterior),"uniform":float(min(inner,exterior))})
    return out
