"""PA1 reference random-scan Wilson bridge, float diagnostics, no Gibbs initializer.
shape=(Nt,Nx,Ny,Nz). read(k,site,mu) returns positive link, scalar first.
sites use integer tuples; mu=0 time. V always retained on both copies.
The other retained links are set by the caller. Inactive hidden links are identity
updates. Do not infer a lower confidence bound without the PATH error contracts.
"""
from itertools import product
from math import hypot, isfinite, log, fsum
from random import Random
from seam import check, shift, mul, conj, dot, diff
from paths import affinity_score, work


def unit(a):
    a=tuple(map(float,a))
    h=hypot(*a)
    check(len(a)==4 and isfinite(h) and h>0,"bad link")
    return tuple(t/h for t in a)


class Pair:
    def __init__(self,shape,time,beta,read):
        self.shape=tuple(shape)
        self.t=time
        self.beta=float(beta)
        self.read=read
        self.cache={}
        check(len(shape)==4 and all(type(k) is int and k>=4 for k in shape)
              and type(time) is int and 0<=time<shape[0]
              and isfinite(self.beta) and self.beta>=0, "shape, time or beta")

    def at(self,k,z,i,sw):
        tag=(k^int(sw and z[0]==self.t and i!=0),z,i)
        if tag not in self.cache:
            self.cache[tag]=unit(self.read(*tag))
        return self.cache[tag]

    def plaq(self,k,z,i,j,sw):
        A=mul(self.at(k,z,i,sw),self.at(k,shift(z,i,1,self.shape),j,sw))
        B=mul(self.at(k,z,j,sw),self.at(k,shift(z,j,1,self.shape),i,sw))
        return dot(A,B)

    def log_ratio(self):
        return self.beta*fsum(
            self.plaq(k,(t,)+xyz,0,i,1)-self.plaq(k,(t,)+xyz,0,i,0)
            for xyz in product(*(range(d) for d in self.shape[1:]))
            for k,t,i in product((0,1),(self.t,(self.t-1)%self.shape[0]),(1,2,3)))

    def field(self,tag,sw):
        k,z,i=tag
        check(z[0]!=self.t or i==0,"cannot move retained V")
        parts=[]
        for j in range(4):
            if j==i:
                continue
            for s in (-1,1):
                a=z if s==1 else shift(z,j,-1,self.shape)
                L=self.at(k,a,j,sw)
                R=self.at(k,shift(a,i,1,self.shape),j,sw)
                if s<0:
                    L,R=conj(L),conj(R)
                M=self.at(k,shift(z,j,s,self.shape),i,sw)
                parts.append(mul(mul(L,M),conj(R)))
        return tuple(self.beta*fsum(col) for col in zip(*parts))

    def move(self,tag,q):
        old=self.at(*tag,False)
        d=diff(q,old)
        return tuple(dot(d,self.field(tag,sw)) for sw in (False,True))


def bridge(shape,time,beta,read,hidden,n,steps,seed,*,sweep=False):
    """One paired draw. hidden is a fixed iterable of (site,mu) outside all records.
    n-1 intermediate levels; 'steps' random single-link proposals per level.
    With sweep=True each step visits all tags, randomly forward or backward.
    Use independent RNGs for independently repeated outer draws. No state reuse.
    """
    model=Pair(shape,time,beta,read)
    rng=Random(seed)
    tags=[(k,tuple(z),i) for z,i in hidden for k in (0,1)]
    check(type(steps) is int and steps>=0 and (steps==0 or tags),"missing updates")
    for k,z,i in tags:
        check(len(z)==4 and all(0<=a<b for a,b in zip(z,shape)) and i in range(4)
              and (z[0]!=time or i==0),"bad or swapped proposal index")
    raw=model.log_ratio()
    state={"delta":raw,"accepted":0}
    def proposals():
        for _ in range(steps):
            if sweep:
                yield from (tags if rng.randrange(2)==0 else reversed(tags))
            else:
                yield rng.choice(tags)
    def step(state,j,n):
        for tag in proposals():
            q=unit(rng.gauss(0,1) for _ in range(4))
            a,b=model.move(tag,q)
            # Symmetric schedule (n-j,a) <-> (j,b); hidden proposal is Haar.
            if log(1-rng.random())<((n-j)*a+j*b)/n:
                model.cache[tag]=q
                state["delta"]+=b-a
                state["accepted"]+=1
        return state
    L=work(state,n,lambda s:s["delta"],step)
    check(abs(state["delta"]-model.log_ratio())<1e-8*(1+abs(state["delta"])),
          "delta drift")
    return {"bare_log":raw,"L":L,"score":affinity_score(L),
            "updates":(n-1)*steps*(len(tags) if sweep else 1),"accepted":state["accepted"]}


def test():
    shape=(4,4,4,4)
    rng=Random(227)
    sites=list(product(*(range(n) for n in shape)))
    table={(k,z,i):unit(rng.gauss(0,1) for _ in range(4))
           for k,z,i in product((0,1),sites,range(4))}
    def read(k,z,i):
        return table[k,z,i]
    model=Pair(shape,0,2.299188,read)
    def full(sw):
        return model.beta*fsum(model.plaq(k,z,i,j,sw) for k,z,i,j in
                               product((0,1),sites,range(4),range(4)) if i<j)
    check(abs(full(1)-full(0)-model.log_ratio())<1e-10,"mixed seam")
    for tag in [(0,(3,1,2,3),1),(1,(0,0,0,0),0),(0,(2,3,1,0),2)]:
        q=unit((1,2,3,4))
        changes=model.move(tag,q)
        before=[full(sw) for sw in (0,1)]
        model.cache[tag]=q
        for sw in (0,1):
            check(abs(full(sw)-before[sw]-changes[sw])<1e-10,"local field")
    # Keep both time-diametric slices; randomise the remaining variables.
    hidden=[(z,i) for z,i in product(sites,range(4)) if i==0 or z[0] not in (0,2)]
    r=bridge(shape,0,2.299188,read,hidden,8,60,671)
    check(0<r["accepted"]<420 and 0<=r["score"]<=1,"mixed")
    r=bridge(shape,0,2.299188,read,[],8,0,333)
    check(abs(r["bare_log"]-r["L"])<1e-11,"identity")
    r=bridge(shape,0,2.299188,read,hidden,2,1,318,sweep=True)
    check(r["updates"]==2*len(hidden),"full coverage")
    print("Wilson path PASS | 4^4 synthetic, 6 local action deltas, 420 proposals, identity, paired full sweep")


if __name__=="__main__":
    test()
