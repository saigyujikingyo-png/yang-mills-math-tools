"""Exact rational tests for the cusp orbit and a finite D1 rejection at a real-box model.
Uses dyadic integer enclosures for pi, exp and every oscillator product.
"""
from dilation import cosine
from fractions import Fraction as Q
from functools import lru_cache
from math import gcd
from argparse import ArgumentParser
from pathlib import Path
import json

def need(x,note):
    if not x:raise ValueError(note)

def ceiling(a,b):
    return -((-a)//b)

def orbit(p,q):
    need(q>0 and gcd(p,q)==1 and (p+q)%2==1,"different parities")
    steps=0
    while q:
        a=(p+q)//(2*q)
        p-=2*a*q
        need(abs(p)<q,"descent")
        p,q=(-q,p) if p>=0 else (q,-p)
        steps+=1
    return steps

class Bounds:
    def __init__(self,bits):
        need(type(bits)==int and 120<=bits<=3000,"120..3000 bits")
        self.bits=bits
        self.s=1<<bits
        r,t=self.atan(5),self.atan(239)
        self.pi=16*r[0]-4*t[1],16*r[1]-4*t[0]
        need(self.s*333<106*self.pi[0]<=106*self.pi[1] and self.pi[1]*113<355*self.s,"pi")

    def atan(self,q):
        s=self.s
        a=b=j=0
        den=q
        while den*(2*j+1)<s:
            m=den*(2*j+1)
            if j%2:
                a-=ceiling(s,m)
                b-=s//m
            else:
                a+=s//m
                b+=ceiling(s,m)
            den*=q*q
            j+=1
        return a-1,b+1

    def mul(self,x,y):
        need(x[0]>=0 and y[0]>=0,"positive intervals")
        return x[0]*y[0]//self.s,ceiling(x[1]*y[1],self.s)

    def ex(self,l,h):
        """exp of signed dyadic interval, both endpoints by positive series."""
        s=self.s
        need(l<=h,"exp input")
        def endpoint(x):
            a=abs(x)
            shift=max(0,a.bit_length()-self.bits)
            y=s<<shift
            need(a<=y,"scaled exp")
            A=B=r=t=s
            for n in range(1,self.bits+1):
                r=r*a//(y*n)
                t=ceiling(t*a,y*n)
                A+=r;B+=t
                if t<=1:
                    B+=2
                    break
            else:raise ArithmeticError("exp tail")
            for _ in range(shift):A,B=self.mul((A,B),(A,B))
            return (s*s//B,ceiling(s*s,A)) if x<0 else (A,B)
        return endpoint(l)[0],endpoint(h)[1]

    def phi(self,l,h):
        """Phi at a real q in [l,h] / 2^bits, using (P1)."""
        s=self.s
        a,b=self.mul(self.pi,(l,h))
        base=self.ex(a//12,ceiling(b,12))
        r=self.ex(-b,-a)
        step=self.mul(r,r)
        need(step[1]<=s//2,"oscillator decay")
        y=(s,s)
        for _ in range(self.bits):
            if r[1]<=4:
                # log of omitted product (before squaring) <= 8/s; exp(8/s) <= 1+16/s
                y=self.mul(y,(s,s+16))
                break
            y=self.mul(y,(s+r[0],s+r[1]))
            r=self.mul(r,step)
        else:raise ArithmeticError("oscillator tail")
        return self.mul(base,self.mul(y,y))

    def real(self,x):
        """L=exp(x/4), t=2, R=1."""
        def branch(k):
            a,b=sorted([v*k for v in x])
            lo,hi=self.ex(a//4,ceiling(b,4))
            return self.phi(2*lo,2*hi)
        a=branch(-3);b=branch(1)
        return self.mul(self.mul(a,b),self.mul(b,b))

    @lru_cache(maxsize=None)
    def cs(self,j,d):
        j%=4*d
        a,b=cosine(j,2*d,self.bits)
        return int(a*self.s),int(b*self.s)
    def sample(self,d):
        need(type(d)==int and d>=2 and not d&(d-1),"power of two")
        s=self.s
        vals=[self.real(self.cs(2*i+1,d)) for i in range(d)]
        lo_bound=hi_bound=0
        best=0
        for j in range(d):
            a=b=c=0
            for i,(l,h) in enumerate(vals):
                u,v=self.cs(j*(2*i+1)%(4*d),d)
                a+=min(u*l,u*h,v*l,v*h)
                b+=max(u*l,u*h,v*l,v*h)
                c+=max(abs(u),abs(v))
            scale=(1+int(j!=0))*5**j
            low=max(0,a,-b)*scale
            if low>lo_bound:
                best=j
                lo_bound=low
                norm=Q(c*scale,d*s)
                j_hi=max(-a,b)*scale
            hi_bound=max(hi_bound,max(-a,b)*scale)
        need(0<lo_bound<=j_hi<=hi_bound,"bracket")
        l,u=Q(lo_bound,d*s*s),Q(hi_bound,d*s*s)
        need(u-l<l/10**12,"increase precision")
        def edge(q,up=False):
            k=0
            while q>=1000000:q/=10;k+=1
            return [int(q)+int(up),k]
        return dict(d=d,j=best,weighted_max_lower=edge(l),weighted_max_upper=edge(u,True),
                    safe_abs_node_error=edge(l/(2*norm)) if l>=2*norm else "1/"+str(ceiling((2*norm/l).numerator,(2*norm/l).denominator)))

def run(bits=704,maxdyad=7):
    census=[orbit(p,d) for d in range(1,129) for p in range(-128,129)
            if (p+d)%2==1 and gcd(p,d)==1]
    z=Bounds(bits)
    r=[z.sample(2**j) for j in range(3,maxdyad+1)]
    return dict(model="SHARP (16) and POLES (P1), R=1, h=2 n=1, c=0 a=1/4 chi=5",
                bits=bits,scale="[m,k] means m*10^k, node error retains at least half lower bound",
                tested_cusps=len(census),longest_orbit=max(census),rows=r)
if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument("--bits",type=int,default=704)
    p.add_argument("--maxdyad",type=int,choices=range(3,11),default=7)
    a=p.parse_args()
    print(json.dumps(run(a.bits,a.maxdyad),indent=2))
