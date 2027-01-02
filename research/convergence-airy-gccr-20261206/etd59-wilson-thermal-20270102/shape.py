"""SH. Combinatorial and positive-kernel controls, not Wilson ensembles."""
from itertools import product
import math
import numpy as np


def deletion():
    rng = np.random.default_rng(591)
    cases = 0
    for dims in [(3,4),(3,3,4),(3,3,3,4)]:
        axes = range(len(dims))
        sites = list(product(*(range(n) for n in dims)))
        def move(x,i):
            return x[:i]+((x[i]+1)%dims[i],)+x[i+1:]
        bonds = [(x,i,move(x,i)) for x in sites for i in axes]
        def count(edges,active):
            roots = {x:x for x in sites}
            def root(x):
                while roots[x]!=x:
                    x = roots[x]
                return x
            for x,i,y in edges:
                if active(x,i):
                    roots[root(x)]=root(y)
            return {x:root(x) for x in sites}
        V = len(sites)
        hard = sum(2**(V//n) for n in dims)
        for k in (0,1,2,5,8,12):
            for trial in range(5):
                gone = set(rng.choice(len(bonds),k,replace=False))
                edges = [e for t,e in enumerate(bonds) if t not in gone]
                g = count(edges,lambda x,i:True)
                components = sorted(set(g.values()))
                assert len(components)<=k+1
                choices = 0
                for dirs in product(axes,repeat=len(components)):
                    assignment = dict(zip(components,dirs))
                    h = count(edges,lambda x,i:assignment[g[x]]==i)
                    choices += 2**len(set(h.values()))
                assert choices <= (len(dims)*2)**k*hard
                if k==0:
                    assert choices==hard
                cases += 1
    return cases


def trace():
    d = 2
    for eps in [1e-8,.01,1.]:
        for i in range(4):
            W = np.full((8,8),eps)+eps*np.eye(8)
            for h in range(4):
                W[2*h:2*h+2,2*h:2*h+2] += np.eye(2) if h==i else 1.
            assert W.min()>0 and np.linalg.eigvalsh(W).min()>0
    for m in (8,16,32,64):
        Z = lambda t: d**(m**3)+3*d**(t*m**2)
        assert Z(m)**2==16*d**(2*m**3)
        assert Z(2*m)==3*d**(2*m**3)+d**(m**3)
        assert Z(m//4)**2 >= Z(m//2)*d**(m**3-1)
        assert Z(m//2)**2 >= Z(m)*d**(m**3-2)
    for m in (4,6,8):
        D = math.floor(math.exp(m/2))+2
        pi = np.full((D,D),1/D)
        w = np.arange(D)<D//2
        B = np.outer(w,w)/sum(w)+np.outer(~w,~w)/sum(~w)
        T = pi+math.exp(-1/m)*(B-pi)+math.exp(-1)*(np.eye(D)-B)
        assert T.min()>0
        assert abs(np.trace(np.linalg.matrix_power(T,m))-
                   (1+math.exp(-1)+(D-2)*math.exp(-m)))<1e-11


if __name__=="__main__":
    trace()
    print(f"SH: {deletion()} deletion families, 12 positive bond tests, 4 pressure and 3 spectral controls.")
