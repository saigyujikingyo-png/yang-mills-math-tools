"""Finite checks for T1 to T14. Python 3 standard library."""
import cmath
import math
import random
from fractions import Fraction as Q

counts = {}
def check(label, success):
    if not success:
        raise AssertionError(label)
    counts[label] = counts.get(label, 0) + 1

def lse(x):
    m = max(x)
    return m + math.log(math.fsum(math.exp(v-m) for v in x))

class Heat:
    def __init__(self, atoms):
        assert min(w for w, k in atoms) == 0
        self.w = [w for w, k in atoms]
        self.l = [math.log(k) for w, k in atoms]
        self.A = self.log(1)
        self.L = 2*self.A - self.log(2)
        self.c = self.L - self.A

    def log(self, t):
        return lse([l-t*w for w, l in zip(self.w, self.l)])

    def P(self, t):
        f = self.log(t)
        return [math.exp(l-t*w-f) for w, l in zip(self.w, self.l)]

    def ratio(self, t, z):
        norm=self.log(t)
        return sum(cmath.exp((l-t*w-norm)-z*t*w/self.L)
                   for l,w in zip(self.l,self.w))

    def cap(self, t):
        p = self.P(t)
        y = [t*w/self.L for w in self.w]
        m = math.fsum(q*a for q,a in zip(p,y))
        return math.fsum(q*(a-m)**2 for q,a in zip(p,y))

    def diff(self,t):
        return (self.log(t*(1+1/self.L))+self.log(t*(1-1/self.L)))/2-self.log(t)

    def bracket(self):
        L = self.L
        lo, hi = 2, L*math.log(3+L)
        def f(t):
            return self.log(t)+t*self.c-L-math.log(2)
        if hi <= lo or f(hi) < 0:
            return None
        calls = 0
        while hi-lo > lo/L**2:
            m = (lo+hi)/2
            if f(m) > 0:
                hi=m
            else:
                lo=m
            calls += 1
        check("bracket", f(lo)<=0<=f(hi) and hi/lo<=1+1/L**2+1e-13)
        check("depth", calls<=math.ceil(math.log2(max(1,L**3*math.log(3+L)/2))))
        return hi

def audit():
    rng = random.Random(1729)
    for n in range(1, 151):
        a = [(0, rng.randint(1,15))]
        a += [(rng.uniform(0.01,30),rng.randint(1,10**12))
              for i in range(1+n%23)]
        h = Heat(a)
        for t in [2, 2.3, 3.7, 10, 60, 500]:
            at = 1-1/t
            check("convex",h.A-h.log(t) <= at*(h.L-h.log(t))+2e-12)
            y = [t*w/h.L for w in h.w]
            p = h.P(t)
            for x in [0,0.001,0.01,0.05,0.2,0.5,1]:
                q = math.fsum(b for b,z in zip(p,y) if z>1+x)
                check("tail",q<=math.exp(-x*h.L*at)+1e-13)
            if h.L>10:
                for z in (1.j,-0.5+1.j,-1.,1.,cmath.pi*1.j):
                    t7 = sum(q*cmath.exp(-z*min(u,1)) for q,u in zip(p,y))
                    b=abs(z)
                    check("clip",abs(t7-h.ratio(t,z))<=b*math.exp(b)/(h.L/2-b)+1.e-11)
                for a0 in (.1,1,2):
                    F=lambda a: math.fsum(q*math.exp(a*min(u,1)) for q,u in zip(p,y))
                    check("chord",F(a0)*F(-a0) <= math.cosh(.5*a0)**2+2e-12)
        if h.L>2:
            h.bracket()
    for n in range(1,161):
        v = [Q(rng.randint(1,1000),1000) for i in range(n//10)] + [Q(1)]
        A = sum(v)
        X = A*A/sum(y*y for y in v)
        u = [x*X/A for x in v]
        VV = sum(y*(y-1)**2 for y in u)
        check("T1",sum(u)==sum(y*y for y in u)==X)
        check("V",sum(y**3 for y in u)-X==VV and VV>=max(u)*(max(u)-1)**2)
    for m in [2,5,127,10**5]:
        check("plateau",Heat([(0,m)]).bracket() is None)
    for k in [20, 50, 100, 500, 1000, 5000, 20000]:
        for d in [1, 2, 7, 12]:
            h=Heat([(0,1),(d,1<<k)])
            t=math.log(1<<k)/d
            check("peak",abs(h.cap(t)-.25*(d*t/h.L)**2)<2.e-11)
            if k>=100:
                check("peak_limit",abs(h.cap(t)-.25)<2.e-11)
            if k==20 and d==12:
                check("left_end",t<2 and h.cap(t)>2.9)
            check("zero",abs(h.ratio(t,1j*math.pi*h.L/(d*t)))<=1.e-10)
        h=Heat([(0,1),(1,1<<k),(1/k,3),(1.4,6)])
        tt=h.bracket()
        check("exist",tt is not None)
        if k>=100:
            check("distorted",abs(h.cap(tt)-.25)<1.5/k)
            check("diff",abs(h.diff(tt)-math.log(math.cosh(.5)))<2/k)
            check("residual",abs(h.ratio(tt,math.pi*1j))<12/k)
            for z in [-.1+1j,-2,2j,.2+.3j,1]:
                check("shape",abs(h.ratio(tt,z)-(1+cmath.exp(-z))/2)<12/k)
        if k<128:
            check("slow",Heat([(0,1),(2**(-k/2),1<<k)]).bracket() is None)
    print("T1–T14 finite checks", sum(counts.values()), counts)

if __name__=="__main__":
    audit()
