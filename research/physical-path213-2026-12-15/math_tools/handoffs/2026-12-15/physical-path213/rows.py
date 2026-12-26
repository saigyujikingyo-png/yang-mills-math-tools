"""PA34-39, integer log-marginal identities and both orientations of a rectangle."""
from collections import Counter
from itertools import permutations
import numpy as np


def cut(g,h,z):
    assert not (g&h or g&z or h&z)
    d=Counter([g|h|z,z])
    d.subtract([g|z,h|z])
    return d


def dual(cols,z):
    p=z | sum(cols)
    c=Counter({p:len(cols)-1,z:1})
    c.subtract([p-i for i in cols])
    return c


def identity():
    count=0
    for m in range(2,59):
        u=[1<<(2*j) for j in range(m)]
        v=[2<<(2*j) for j in range(m)]
        z=1<<(2*m)
        all0=z+sum(u)+sum(v)
        for k in range(m):
            w=v[k:]+v[:k]
            def check(x,y):
                d=dual([a+b for a,b in zip(x,y)],z)
                d.subtract(dual(x,z+sum(y)))
                d.subtract(dual(y,z+sum(x)))
                d.subtract(cut(sum(x),sum(y),z))
                for a,b in zip(x,y):
                    d.update(cut(a,b,all0-a-b))
                assert not any(d.values())
            check(u,w)
            count+=1
            if m==3:
                for a,b,c in permutations(u):
                    for t in [z,z+sum(v)]:
                        d=dual([a,b,c],t)
                        d.subtract(cut(a,b,t))
                        d.subtract(cut(a,c,t+b))
                        d.subtract(cut(b,c,t+a))
                        assert not any(d.values())
                        # Two complete cuts with no missing mouth
                        d=dual([a,b,c],t)
                        d.subtract(cut(a,b+c,t))
                        d.subtract(cut(a+b,c,t))
                        d.update(cut(a,c,t))
                        assert not any(d.values())
    return count


def array_test():
    # Six columns of two bits. Each bit is a gap. Axes in the same table.
    rng=np.random.default_rng(123)
    n=12
    mask=(1<<n)-1
    bits=[1<<j for j in range(n)]
    row=[bits[j:j+3] for j in range(0,n,3)]
    charges=0
    for _ in range(8):
        s=np.exp(2*rng.normal(size=(2,)*n))
        s/=s.sum()
        logs={}
        def value(q):
            ans=0.
            for k,c in q.items():
                if k not in logs:
                    logs[k]=np.log(s.sum(axis=tuple(j for j in range(n) if not k>>j&1),keepdims=True))
                ans=ans+c*logs[k]
            return ans
        def at(x,y):
            full=sum(x)+sum(y)
            return value(cut(sum(x),sum(y),mask^full))
        for a,b,c,d in [(0,1,2,3),(1,0,3,2),(2,3,0,1),(3,2,1,0)]:
            G,H=row[a],row[b]
            ux=at(row[c],row[d])
            ut=at(G,H)
            C=[g+h for g,h in zip(G,H)]
            D=value(dual(C,mask-sum(C)))
            tests=[]
            cuts=[]
            cost=[]
            for i,j,k in [G,H]:
                t=mask-i-j-k
                terms=[value(cut(i,j,t)),value(cut(i,k,t+j)),value(cut(j,k,t+i))]
                tests.extend(terms)
                cuts.extend([value(cut(i,j+k,t)),value(cut(i+j,k,t))])
                cost.append(value(cut(i,k,t)))
                assert np.allclose(sum(terms),value(dual([i,j,k],t)))
            assert np.allclose(sum(cuts)-sum(cost),sum(tests))
            mixed=[value(cut(g,h,mask-g-h)) for g,h in zip(G,H)]
            assert np.allclose(sum(tests),D-ut+sum(mixed))
            assert np.all((6*np.maximum.reduce(np.broadcast_arrays(*tests))+1e-10>=
                           2*ux-ut+(D-2*ux)+sum(mixed)))
            assert np.all((4*np.maximum.reduce(np.broadcast_arrays(*cuts))+1e-10>=
                           D-ut+sum(mixed)+sum(cost)))
            charges+=s.size
    return charges


def check():
    print("PA34 integer groupings and PA37",identity())
    print("PA35-41 same-law orientation cases",array_test())


if __name__=="__main__":
    check()
