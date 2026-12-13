"""Small-volume demonstration of (63). Arbitrary periodic spatial box.
Two segments of T steps per arm. Uses explicit slice enumeration in place of
the width-efficient contraction in the paper. Floating-point, not certified.
"""
import itertools
import math
import random

from slab import mul, conj, sandwich, unit


def haar(rng):
    return unit(tuple(rng.gauss(0.,1.) for _ in range(4)))


def sample(rng,weights):
    total = math.fsum(weights)
    if total<=0 or not math.isfinite(total):
        raise ArithmeticError("rescale weights or use higher precision")
    x = rng.random()*total
    for i,p in enumerate(weights):
        x -= p
        if x<0:
            return i
    return len(weights)-1


class Wilson:
    def __init__(self,sides,beta):
        self.beta = beta
        pts = list(itertools.product(*(range(n) for n in sides)))
        self.V = len(pts)
        index = {p:i for i,p in enumerate(pts)}
        self.edges = []
        for z in pts:
            for i in range(3):
                w = list(z)
                w[i] = (w[i]+1)%sides[i]
                self.edges.append((index[z],index[tuple(w)]))
        self.faces = []
        for x in range(self.V):
            for i,j in itertools.combinations(range(3),2):
                y = self.edges[3*x+i][1]
                z = self.edges[3*x+j][1]
                self.faces.append((3*x+i,3*y+j,3*z+i,3*x+j))
        self.cache = {}

    def magnetic(self,X):
        if X not in self.cache:
            self.cache[X] = sum(1.-sum(u*v for u,v in zip(mul(X[i],X[j]),mul(X[l],X[k])))
                                for i,j,k,l in self.faces)
        return self.cache[X]

    def cost(self,x,g,y):
        electric = 0.
        for i,(z,w) in enumerate(self.edges):
            electric += 1-sum(q*r for q,r in zip(x[i],sandwich(g[z],y[i],g[w])))
        return self.beta*(electric+(self.magnetic(x)+self.magnetic(y))/2)

    def weight(self,x,g,y):
        return math.exp(-self.cost(x,g,y))

    def arm_cost(self,x,y,arm):
        fields,keys = arm
        states = [x]+list(fields)+[y]
        return math.fsum(self.cost(a,g,b) for a,g,b in zip(states,keys,states[1:]))


def hide_vector(rng,u,J):
    a = []
    for e,true in enumerate(u):
        size = J if isinstance(J,int) else J[int(e!=0)]
        row = [true]+[haar(rng) for _ in range(size-1)]
        j = rng.randrange(size)
        row[0],row[j] = row[j],row[0]
        a.append(row)
    return list(itertools.product(*a))


class Segment:
    """Backward messages, exact for the furnished finite tables up to roundoff."""
    def __init__(self,geom,V,G):
        self.geom = geom
        self.V = V
        self.G = G
        assert len(G)==len(V)+1

    def solve(self,x,y):
        layers = [[x]]+self.V+[[y]]
        H = [[1.]]
        for a,b,gs in reversed(list(zip(layers,layers[1:],self.G))):
            d = H[-1]
            H.append([math.fsum(self.geom.weight(u,g,v)*r for v,r in zip(b,d) for g in gs)
                      for u in a])
        return H[-1][0],layers,H[::-1]

    def draw(self,rng,sol):
        Z,layers,H = sol
        xs,gs = [layers[0][0]],[]
        for t,G in enumerate(self.G):
            u = xs[-1]
            options = [(j,g,v,self.geom.weight(u,g,v)*H[t+1][j])
                       for j,v in enumerate(layers[t+1]) for g in G]
            j,g,v,w = options[sample(rng,[o[-1] for o in options])]
            xs.append(v)
            gs.append(g)
        return xs[1:-1],gs


class Arm:
    def __init__(self,rng,geom,original,J,M):
        X,G = original
        T = len(G)//2
        assert len(G)==2*T and len(X)==2*T-1 and T>=2
        V = [hide_vector(rng,x,J) for x in X]
        G = [hide_vector(rng,g,J) for g in G]
        self.left = Segment(geom,V[:T-1],G[:T])
        self.right = Segment(geom,V[T:],G[T:])
        allmid = V[T-1]
        diagonal = [self.left.solve(x,x)[0] for x in allmid]
        c = [allmid.index(X[T-1])]
        c.extend(sample(rng,diagonal) for _ in range(M-1))
        j = rng.randrange(M)
        c[0],c[j] = c[j],c[0]
        self.mid = [(allmid[j],diagonal[j]) for j in c]

    def alternatives(self,x,y):
        result = []
        for m,q in self.mid:
            a = self.left.solve(x,m)
            b = self.right.solve(m,y)
            result.append((a[0]*b[0]/q,m,a,b))
        return result

    def redraw(self,rng,opts):
        _,x,a,b = opts[sample(rng,[row[0] for row in opts])]
        left,g = self.left.draw(rng,a)
        right,h = self.right.draw(rng,b)
        return left+[x]+right,g+h


def endpoints(E,flipped=False):
    x,y,z,u,v = E
    if flipped:
        x,z = z,x
    return ((x,y),(y,x),(z,u),(v,z))


def step(rng,geom,E,arms,J,M,check=False):
    """Return (actual endpoints, actual arms, score, accept prob, accepted).
    Both circles are in their original temporal order; long complement u -> v
    is retained outside this call. Input may be any configuration.
    J may be a uniform size or a (first, remaining) pair per layer.
    """
    charts = [Arm(rng,geom,a,J,M) for a in arms]
    opts = [[c.alternatives(x,y) for c,(x,y) in zip(charts,endpoints(E,flip))]
            for flip in (False,True)]
    z = [sum(math.log(math.fsum(o[0] for o in row)) for row in table) for table in opts]
    r = z[1]-z[0]
    if check and J==1:
        val = [sum(geom.arm_cost(x,y,a) for (x,y),a in zip(endpoints(E,b),arms))
               for b in (False,True)]
        assert abs(r-(val[0]-val[1])) < 1.e-9
    if check:
        for table,v in zip(opts,z):
            direct = math.fsum(math.prod(it[0] for it in combo) for combo in itertools.product(*table))
            assert abs(math.log(direct)-v)<1.e-10
    score = 2*math.exp(-abs(r)/2)/(1+math.exp(-abs(r)))
    prob = math.exp(min(0.,r))
    accepted = rng.random()<prob
    if accepted:
        x,y,z,u,v = E
        E = (z,y,x,u,v)
        arms = [a.redraw(rng,o) for a,o in zip(charts,opts[1])]
    return E,arms,score,prob,accepted


def verify_actual():
    out = {}
    for n,J,M,beta in ((1,2,3,.8),(4,1,2,.012),(4,(2,1),3,.012)):
        geom = Wilson((n,n,n),beta)
        rng = random.Random(21344+n)
        T = 3
        def make(dim):
            return tuple(haar(rng) for _ in range(dim))
        def field():
            return make(3*geom.V)
        E = tuple(field() for _ in range(5))
        arms = [([field() for _ in range(2*T-1)],[make(geom.V) for _ in range(2*T)])
                for _ in range(4)]
        old = E
        scores = []
        probs = []
        moved = 0
        changes = 0
        for i in range(3):
            geom.cache.clear()
            oldarms = arms
            E,arms,score,p,ok = step(rng,geom,E,arms,J,M,check=True)
            for (U,g),(v,f) in zip(arms,oldarms):
                for x,y in zip(U+g,v+f):
                    if isinstance(J,tuple):
                        assert x[1:]==y[1:]
                    changes += sum(a!=b for a,b in zip(x,y))
            moved += ok
            scores.append(round(score,9))
            probs.append(round(p,9))
            assert E[1]==old[1] and E[3:]==old[3:]
            assert E[0]==old[2 if moved%2 else 0]
            assert all(len(x)==5 and len(g)==6 for x,g in arms)
        if isinstance(J,tuple):
            assert changes>0
            out["n4_sparse"] = {"scores":scores,"accept_probs":probs,"moves":moved,"changes":changes}
        else:
            out[f"n{n}_J{J}_M{M}"] = {"scores":scores,"accept_probs":probs,"moves":moved}
    return out


if __name__=="__main__":
    print(verify_actual())
