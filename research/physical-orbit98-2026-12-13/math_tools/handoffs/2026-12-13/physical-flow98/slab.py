"""Continuous SU(2) chart and finite matrix checks; all arithmetic local."""
import itertools
import math
import random

I = (1.,0.,0.,0.)


def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def minus(a,b):
    return tuple(x-y for x,y in zip(a,b))


def scale(s,a):
    return tuple(x*s for x in a)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def norm(a):
    return math.sqrt(dot(a,a))


def conj(q):
    return (q[0],-q[1],-q[2],-q[3])


def mul(a,b):
    r,x,y,z = a
    s,u,v,w = b
    return (r*s-x*u-y*v-z*w,
            r*u+x*s+y*w-z*v,
            r*v+y*s+z*u-x*w,
            r*w+z*s+x*v-y*u)


def sandwich(a,q,b):
    return mul(mul(a,q),conj(b))


def unit(q):
    return scale(1/norm(q),q)


def exp(x):
    l = norm(x)
    return (math.cos(l),)+scale(math.sin(l)/l if l else 1,x)


def midpoint(a,b):
    # principal group midpoint on S3
    return unit(add(a,b)) if dot(a,b)>.5 else a


def cholesky(A):
    n = len(A)
    L = [[0.]*n for _ in range(n)]
    for i in range(n):
        for j in range(i+1):
            v = A[i][j] - sum(L[i][k]*L[j][k] for k in range(j))
            L[i][j] = math.sqrt(v) if i == j else v/L[j][j]
    def solve(B):
        out = [[0.]*3 for _ in range(n)]
        for k in range(3):
            x = [0.]*n
            for i in range(n):
                x[i] = (B[i][k]-sum(L[i][j]*x[j] for j in range(i)))/L[i][i]
            for i in range(n-1,-1,-1):
                x[i] = (x[i]-sum(L[j][i]*x[j] for j in range(i+1,n)))/L[i][i]
                out[i][k] = x[i]
        return [tuple(a) for a in out]
    return solve


def sum_signed(v,sign):
    return tuple(sum(s*v[j][l] for j,s in sign) for l in range(3))


class Cube:
    def __init__(self,n=4,T=3):
        assert n == 4
        self.n = n
        self.T = T
        self.vertices = list(itertools.product(range(n),repeat=3))
        self.index = {z:i for i,z in enumerate(self.vertices)}
        self.N = len(self.vertices)
        self.edges = []
        self.internal = []
        self.boundary = set()
        for z in self.vertices:
            for j in range(3):
                w = list(z)
                w[j] = (w[j]+1)%n
                k = len(self.edges)
                self.edges.append((self.index[z],self.index[tuple(w)],j))
                if z[j]+1<n:
                    self.internal.append(k)
                if (min(z) == 0 or min(w) == 0 or max(z) == n-1 or max(w) == n-1):
                    self.boundary.add(k)
        self.ints = set(self.internal)
        self.faces = []
        self.intfaces = []
        for z in range(self.N):
            for i,j in itertools.combinations(range(3),2):
                a,b = 3*z+i,3*z+j
                f = ((a,1),(3*self.edges[a][1]+j,1),(3*self.edges[b][1]+i,-1),(b,-1))
                self.faces.append(f)
                if all(k in self.ints for k,s in f):
                    self.intfaces.append(f)
                else:
                    assert all(k in self.boundary for k,s in f)
        self.inc = [[] for z in self.vertices]
        V = [[0.]*self.N for _ in self.vertices]
        D = [[0]*len(self.edges) for e in self.edges]
        for k in self.internal:
            z,w,_ = self.edges[k]
            self.inc[z].append((k,-1))
            self.inc[w].append((k,1))
            V[z][z] += 1
            V[w][w] += 1
            V[z][w] -= 1
            V[w][z] -= 1
        self.P = cholesky([[v+1/self.N for v in row] for row in V])
        for f in self.inc+self.intfaces:
            for i,s in f:
                for j,t in f:
                    D[i][j] += s*t
        self.D = D
        self.solvers = []
        for axis in range(3):
            E = [k for k in self.internal if self.edges[k][2] == axis]
            for k in E:
                assert sum(abs(x) for x in D[k]) == sum(abs(D[k][i]) for i in E)
                assert D[k][k] >= sum(abs(D[k][i]) for i in E if i!=k)
                assert all(D[k][i] in (-1,0) for i in E if i!=k)
            P = list(itertools.product(range(1,T),E))
            mat = [[int(t==r)*D[e][f]+int(e==f)*(2*int(t==r)-int(abs(t-r)==1)) for r,f in P]
                   for t,e in P]
            self.solvers.append((P,cholesky(mat)))

    def grad(self,phi):
        return {k:minus(phi[self.edges[k][1]],phi[self.edges[k][0]]) for k in self.internal}

    def divergence(self,a):
        return [sum_signed(a,f) for f in self.inc]

    def project(self,a):
        return self.P(self.divergence(a))

    def dfree(self,a):
        p = self.grad(self.project(a))
        return {i:minus(a[i],p[i]) for i in self.internal}

    def harmonic(self,a):
        v = [a]+[{k:(0.,0.,0.) for k in self.internal} for _ in range(self.T)]
        for layout,solve in self.solvers:
            r = solve([a[k] if t == 1 else (0.,0.,0.) for t,k in layout])
            for (t,k),value in zip(layout,r):
                v[t][k] = value
        return v

    def transport(self,F,x,y,U):
        v = list(x)
        for j in range(3):
            while v[j] != y[j]:
                step = 1 if v[j]<y[j] else -1
                if step == -1:
                    v[j] -= 1
                edge = 3*self.index[tuple(k%self.n for k in v)]+j
                F = mul(F,U[edge] if step == 1 else conj(U[edge]))
                if step == 1:
                    v[j] += 1
        return F

    def start(self,U,mode):
        root = (0,0,0)
        if mode == "tree":
            return [self.transport(I,root,z,U) for z in self.vertices]
        assert mode == "dyadic"
        F = {z:self.transport(I,root,z,U) for z in itertools.product((0,4), repeat=3)}
        for s in (4,2):
            for x in itertools.product(range(0,5,s//2),repeat=3):
                if x in F:
                    continue
                corners = [(v,) if v%s==0 else (v-s//2,v+s//2) for v in x]
                vals = [self.transport(F[z],z,x,U) for z in itertools.product(*corners)]
                while len(vals)>1:
                    vals = [midpoint(a,b) for a,b in zip(vals[::2],vals[1::2])]
                F[x] = vals[0]
        return [F[z] for z in self.vertices]

    def chart(self,X,sbeta,mode):
        F = self.start(X,mode)
        for i in range(65):
            Y = [sandwich(F[z],q,F[w]) for q,(z,w,j) in zip(X,self.edges)]
            a = {k:Y[k][1:] for k in self.internal}
            if i<64:
                phi = self.project(a)
                F = [unit(mul(exp(z),f)) for z,f in zip(phi,F)]
        a = {k:scale(sbeta,v) for k,v in self.dfree(a).items()}
        return F,self.harmonic(a)

    def offset(self,t,v,k,sbeta):
        if k in self.boundary:
            return I
        return exp(scale(1/sbeta,v[t][k]))

    def encode(self,arm,X,sbeta,mode):
        F,v = self.chart(X,sbeta,mode)
        Z = []
        for t,(g,U) in enumerate(arm,1):
            F = [mul(f,u) for f,u in zip(F,g)]
            if t<self.T:
                U = [mul(conj(self.offset(t,v,k,sbeta)),sandwich(F[z],U[k],F[w]))
                     for k,(z,w,j) in enumerate(self.edges)]
            Z.append((F,U))
        return Z

    def decode(self,Z,X,sbeta,mode):
        F,v = self.chart(X,sbeta,mode)
        arm = []
        for t,(G,U) in enumerate(Z,1):
            g = [mul(conj(f),a) for f,a in zip(F,G)]
            if t<self.T:
                U = [sandwich(conj(G[z]),mul(self.offset(t,v,k,sbeta),U[k]),conj(G[w]))
                     for k,(z,w,j) in enumerate(self.edges)]
            arm.append((g,U))
            F = G
        return arm

    def magnetic(self,X):
        s = 0.
        for f in self.faces:
            w = I
            for k,d in f:
                w = mul(w,X[k] if d==1 else conj(X[k]))
            s += norm(minus(w,I))**2/2
        return s

    def action(self,X,arm,sbeta):
        s = 0.
        for t,(g,U) in enumerate(arm,1):
            if t<self.T:
                s += self.magnetic(U)
            for k,(z,w,j) in enumerate(self.edges):
                s += norm(minus(X[k],sandwich(g[z],U[k],g[w])))**2/2
            X = U
        return s*sbeta**2

    def transformed_cost(self,X,arm,sbeta,mode):
        F,v = self.chart(X,sbeta,mode)
        Y = [sandwich(F[z],U,F[w]) for U,(z,w,j) in zip(X,self.edges)]
        s = 0.
        for t,(G,Z) in enumerate(self.encode(arm,X,sbeta,mode),1):
            if t<self.T:
                W = [mul(self.offset(t,v,k,sbeta),U) for k,U in enumerate(Z)]
                s += self.magnetic(W)
            else:
                W = [sandwich(G[z],U,G[w]) for U,(z,w,j) in zip(Z,self.edges)]
            s += sum(norm(minus(y,w))**2/2 for y,w in zip(Y,W))
            Y = W
        return s*sbeta**2

    def quadratic(self,A):
        F = (sum_signed(a,f) for a in A[1:-1] for f in self.intfaces)
        T = (minus(a[k],b[k]) for a,b in itertools.pairwise(A) for k in self.internal)
        return math.fsum(dot(v,v) for v in itertools.chain(F,T))/2

    def test_linear(self,rng):
        field = lambda: {k:tuple(rng.gauss(0,1) for _ in range(3)) for k in self.internal}
        errors = []
        wrong = []
        for _ in range(9):
            A = [[field() for _ in range(self.T+1)] for i in range(2)]
            for i in range(2):
                A[i][0] = self.dfree(A[i][0])
            w = self.harmonic({k:minus(A[1][0][k],A[0][0][k]) for k in self.internal})
            assert max(norm(x) for v in w for x in self.divergence(v)) < 2.e-13
            Anew = [[{k:add(a[k],scale(s,v[k])) for k in self.internal} for a,v in zip(U,w)]
                    for U,s in zip(A,(1,-1))]
            delta = sum(self.quadratic(u) for u in Anew)-sum(self.quadratic(u) for u in A)
            boundary = -sum(dot(w[-2][k],minus(A[0][-1][k],A[1][-1][k])) for k in self.internal)
            errors.append(abs(delta-boundary))
            wrong.append(abs(boundary))
            assert errors[-1] < 1.e-9
        assert max(wrong) > .01
        return max(errors),max(wrong)


def verify_slab():
    rng = random.Random(642810)
    cube = Cube()
    sbeta = 125.
    def vec():
        return tuple(rng.gauss(0.,1.) for _ in range(3))
    def gauge():
        return unit(tuple(rng.gauss(0.,1.) for _ in range(4)))
    def X(G):
        return [sandwich(G[z],exp(scale(1/sbeta,vec())),G[w]) for z,w,j in cube.edges]
    def arms(G):
        out = []
        for t in range(cube.T):
            H = [gauge() for z in cube.vertices]
            g = [sandwich(a,exp(scale(1/sbeta,vec())),b) for a,b in zip(G,H)]
            out.append((g,X(H)))
            G = H
        return out
    def dist(A,B):
        return max(norm(minus(a,b)) for l,r in zip(A,B) for c,d in zip(l,r) for a,b in zip(c,d))
    root = []
    for _ in range(2):
        F = [gauge() for z in cube.vertices]
        root.append((X(F),arms(F)))
    out = {}
    for mode in ("tree","dyadic"):
        costs = []
        errs = []
        for (x,arm),(z,_) in zip(root,reversed(root)):
            Z = cube.encode(arm,x,sbeta,mode)
            B = cube.decode(Z,z,sbeta,mode)
            assert arm[-1][1] == B[-1][1]
            restored = cube.decode(cube.encode(B,z,sbeta,mode),x,sbeta,mode)
            errs.append(dist(arm,restored))
            assert errs[-1] < 2e-11
            d = cube.action(z,B,sbeta)-cube.action(x,arm,sbeta)
            e = cube.transformed_cost(z,B,sbeta,mode)-cube.transformed_cost(x,arm,sbeta,mode)
            assert abs(d-e)<1e-6*max(1,abs(d)), (d,e)
            costs.append(d)
        out[mode] = {"roundtrip_lt_2e-11":True,"one_side_action_delta":round(sum(costs),5)}
    resid,nonzero = cube.test_linear(rng)
    out["Q_charges"] = {"max_terminal_pairing":round(nonzero,9),"balance_lt_1e-9":resid<1.e-9}
    out["geometry"] = {"side":cube.n,"T":cube.T,"internal_edges":len(cube.internal),
                       "unmasked_edges":len(cube.ints-cube.boundary),
                       "internal_plaquettes":len(cube.intfaces)}
    return out
