"""Optional SciPy search used to choose the q=4 support. No proof uses floats."""
import itertools
from fractions import Fraction as F
from collections import defaultdict


def system(q, first, last):
    lengths = list(range(first,last+1))
    inf = last+1
    def L(i):
        return F(q)**i
    def box(*axes):
        return tuple(sorted(axes))
    keys=list(itertools.combinations_with_replacement(lengths+[inf],4))[:-1]
    index={s:i for i,s in enumerate(keys)}
    def add(terms):
        data=defaultdict(F)
        for k,c in terms:
            if k in index:
                data[index[k]]+=c
        return dict(data)
    inequalities={}
    for key in keys:
        inequalities[('positive',key)]=add([(key,1)])
    for axes in itertools.combinations_with_replacement(lengths+[inf],3):
        for i in lengths:
            x=box(*axes,i)
            b=box(*axes,inf)
            inequalities[('pressure',axes,i)]=add([(x,1),(b,-L(i))])
            for j in range(i+1,last+1):
                y=box(*axes,j)
                if inf in axes:
                    ratio=L(i)/L(j)
                else:
                    ratio=F(1)
                inequalities[('slope',axes,i,j)]=add([(x,ratio),(b,L(j)-L(i)*ratio),(y,-1)])
        for i in range(first,last-1):
            terms=[(box(*axes,i+j),h) for j,h in enumerate([q,-q-1,1])]
            inequalities[('convex',axes,i)]=add(terms)
            if inf not in axes and max(axes)<=i+2 and min(axes)>=i:
                if axes.count(i+2) in (1,3):
                    inequalities[('read',axes,i)]=add([(k,-h) for k,h in terms])
    from math import comb
    target=add([(box(*([0]*(4-j)+[1]*j)),F((-1)**j*q**(4-j)*comb(4,j),(q-1)**4)) for j in range(5)])
    return keys,inequalities,target

def search(q,first=-1,last=2,goal=None,subset=lambda k:True):
    from scipy.optimize import linprog
    import numpy as np
    keys,rows,target=system(q,first,last)
    rows={k:v for k,v in rows.items() if subset(k)}
    mat=np.zeros((len(rows),len(keys)))
    for j,row in enumerate(rows.values()):
        for i,c in row.items():
            mat[j,i]=float(c)
    obj=np.zeros(len(keys))
    for i,c in target.items():
        obj[i]=float(c)
    norm=np.zeros(len(keys))
    norm[keys.index((0,0,0,0))]=1
    if goal is not None:
        out=linprog(np.maximum(np.linalg.norm(mat,axis=1),1),A_eq=mat.T,b_eq=obj-goal*norm)
        if not out.success: return None
        return [(key,F(float(coef)).limit_denominator(10**9)) for key,coef in zip(rows,out.x) if coef > 1e-11]
    out=linprog(obj,A_ub=-mat,b_ub=np.zeros(len(mat)),A_eq=[norm],b_eq=[1],bounds=(None,None))
    print('q',q,'range',first,last,'obj',out.fun)
    if not out.success:
        return
    return [(key,F(float(-coef)).limit_denominator(10**9)) for key,coef in zip(rows,out.ineqlin.marginals) if coef < -1e-10]

if __name__ == "__main__":
    from certificate import SUPPORT, identity
    sol = search(4, 0, 2, 0.125)
    assert sol
    code = {"pressure": "P", "slope": "S", "convex": "C", "read": "R"}
    proposed = []
    for (kind, axes, *time), _ in sol:
        proposed.append(f"{code.get(kind, kind)} {''.join(map(str, axes))} {''.join(map(str, time))}")
    print("Rows from the local linear program:", len(proposed))
    if set(proposed) == set(SUPPORT):
        for q in range(4, 10):
            identity(q, proposed)
        print("Same rows as the saved support. Exact checks passed for q=4..9.")
    else:
        print("Solver chose another support. Use check.py for the exact saved identities.")
        print(*proposed, sep="\n")
