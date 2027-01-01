"""TW3, single 4L-period Wilson field. Floating diagnostics, no Gibbs initialization.
read((t,x,y,z),mu) -> positive scalar-first quaternion (mu=0 time). Invariant
input is required. Output brackets hold IN EXPECTATION with ideal arithmetic.
"""
from itertools import product
from math import hypot, isfinite, log, fsum, exp, sqrt, tanh
from random import Random


def check(v,tag):
    if not v:
        raise ValueError(tag)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def mul(q,r):
    a,b,c,d=q
    e,f,g,h=r
    return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)


def conj(q):
    return (q[0],-q[1],-q[2],-q[3])


def unit(q):
    a=tuple(map(float,q))
    h=hypot(*a)
    check(len(a)==4 and isfinite(h) and h>0,"link")
    return tuple(x/h for x in a)


class Circle:
    def __init__(self,shape,beta,read):
        check(len(shape)==4 and all(type(i) is int and i>=4 for i in shape)
              and shape[0]%4==0 and shape[0]>=8,"4L x spatial periods")
        self.shape=tuple(shape)
        self.period=shape[0]//2
        self.b=float(beta)
        check(isfinite(self.b) and self.b>=0,"beta")
        self.read=read
        self.cache={}

    def at(self,z,i,sw):
        if sw and i and z[0] in (0,self.period):
            z=(self.period-z[0],)+z[1:]
        tag=(z,i)
        if tag not in self.cache:
            self.cache[tag]=unit(self.read(*tag))
        return self.cache[tag]

    def shift(self,z,i,d):
        return z[:i]+((z[i]+d)%self.shape[i],)+z[i+1:]

    def plaq(self,z,i,j,sw=0):
        a=mul(self.at(z,i,sw),self.at(self.shift(z,i,1),j,sw))
        b=mul(self.at(z,j,sw),self.at(self.shift(z,j,1),i,sw))
        return dot(a,b)

    def sites(self):
        return product(*(range(d) for d in self.shape[1:]))

    def delta(self):
        return self.b*fsum(self.plaq((t,)+s,0,i,1)-self.plaq((t,)+s,0,i,0)
                           for t in (0,self.period-1,self.period,self.shape[0]-1)
                           for s in self.sites() for i in range(1,4))

    def hidden(self,k):
        p=self.period
        check(type(k) is int and 1<=k<=p//2,"collar")
        # All temporal links on each k-step arm, only interior spatial links.
        for t in range(2*p):
            for i in range(4):
                d=t%p
                if (i==0 and (d<k or d>=p-k)) or (i and (0<d<k or d>p-k)):
                    for s in self.sites():
                        yield (t,)+s,i

    def changes(self,tag,q):
        z,i=tag
        check(i==0 or z[0] not in (0,self.period),"retained link")
        dx=tuple(a-b for a,b in zip(q,self.at(z,i,0)))
        def value(sw):
            vals=[]
            for j in range(4):
                if j==i:
                    continue
                for s in (-1,1):
                    a=z if s>0 else self.shift(z,j,-1)
                    u=self.at(a,j,sw)
                    v=self.at(self.shift(a,i,1),j,sw)
                    if s<0:
                        u,v=conj(u),conj(v)
                    m=self.at(self.shift(z,j,s),i,sw)
                    vals.append(dot(dx,mul(mul(u,m),conj(v))))
            return self.b*fsum(vals)
        return value(0),value(1)

    def trial(self,k,scale):
        # A bounded odd proposal. Uses spatial plaquettes on the six retained slices only.
        p=self.period
        score=fsum((self.plaq((0,)+s,i,j)-self.plaq((p,)+s,i,j))*
                   (self.plaq((k,)+s,i,j)+self.plaq((2*p-k,)+s,i,j)
                    -self.plaq((p-k,)+s,i,j)-self.plaq((p+k,)+s,i,j))
                   for i,j in [(1,2),(1,3),(2,3)] for s in self.sites())
        return .95*tanh(scale*score)


def observe(shape,beta,read,k,levels,sweeps,seed,trial_scale=0.01):
    check(type(levels) is int and levels>=1 and type(sweeps) is int and sweeps>=0,
          "schedule")
    C=Circle(shape,beta,read)
    hidden=list(C.hidden(k))
    rng=Random(seed)
    g=C.trial(k,float(trial_scale))
    check(abs(g)<1,"trial")
    if k==C.period//2:
        # Exact TW1 terminal identity, not a path estimate.
        return {"R":(1.,1.),"S":(0.,0.),"terminal":True}
    delta=C.delta()
    parts=[]
    for j in range(1,levels+1):
        parts.append(delta/levels)
        if j==levels:
            break
        for _ in range(sweeps):
            for tag in (hidden if rng.randrange(2) else reversed(hidden)):
                q=unit(rng.gauss(0,1) for _ in range(4))
                a,b=C.changes(tag,q)
                if log(1-rng.random())<((levels-j)*a+j*b)/levels:
                    C.cache[tag]=q
                    delta+=b-a
    check(abs(delta-C.delta())<=1e-8*(1+abs(delta)),"action drift")
    W=fsum(parts)
    h=-tanh(W/2)
    x=exp(-abs(W)/2)
    return {"R":(2*x/(1+x*x),(1-g*h)/sqrt(1-g*g)),"S":(2*g*h-g*g,h*h),
            "terminal":False,"work":W,"trial":g}


def test():
    shape=(12,4,4,4)
    rng=Random(119)
    sites=list(product(*(range(k) for k in shape)))
    table={(z,i):unit(rng.gauss(0,1) for _ in range(4))
           for z,i in product(sites,range(4))}
    def read(z,i):
        return table[z,i]
    C=Circle(shape,2.299188,read)
    full=lambda s:C.b*fsum(C.plaq(z,i,j,s) for z in sites
                            for i in range(4) for j in range(i+1,4))
    check(abs(C.delta()-full(1)+full(0))<1e-9,"full action")
    C2=Circle(shape,2.299188,lambda z,i:C.at(z,i,1))
    check(abs(C.trial(2,.03)+C2.trial(2,.03))<1e-10,"odd")
    for k in (1,2,3):
        check(len(set(C.hidden(k)))==4*(k+3*(k-1))*64,"tags")
    for tag in [((11,2,1,3),0),((1,2,1,3),1),((5,1,1,1),0)]:
        q=unit([1,2,3,4])
        old=[full(s) for s in (0,1)]
        change=C.changes(tag,q)
        C.cache[tag]=q
        for s in (0,1):
            check(abs(full(s)-old[s]-change[s])<1e-10,"local change")
    for k in (1,2,3):
        r=observe(shape,2.299188,read,k,2,1,k)
        for key in ("R","S"):
            a,b=r[key]
            check(a<=b+1e-12,"brackets")
    print("TW path PASS | 12x4^3 synthetic, 3 collars, full action, odd trial, 6 changes")


if __name__=="__main__":
    test()
