"""Optional numerical search, no rounded number is trusted by verify_shapes.py."""
from spectra import F, species, rows
import sys
import json
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix


def find(path, n=5, r=F(13,10), T=9, q=9, depth=1, case=0):
    vel = sorted(set(F(round(z*1000),1000) for z in np.geomspace(.3,1.75,q))|{F(1)}) if q else []
    S = species(n,depth)
    obj, sheet = rows(n,r,T,vel,depth)
    grid = np.arange(0,T*60+1)
    grid = np.unique(np.r_[grid,np.geomspace(61*T,500*T,60).astype(int)])
    if case > 1:
        grid = np.unique(np.r_[grid,np.arange(60*T,case*T,4)])
    L = len(grid)
    M = 1+L*len(S)
    cache = {}
    def rowvec(y):
        row = np.zeros(M)
        row[0] = float(y.y)
        for (d,t),(p,v) in y.a.items():
            if t not in cache:
                cache[t] = float(1-t/T)**grid
            j = 1+L*S.index(d)
            row[j:j+L] += (float(p)+float(v)/(grid+1))*cache[t]
        return row
    rhs, idx, val, ptr, eq = [], [], [], [0], []
    for nm,y,b,pad in sheet:
        a = -rowvec(y)
        v = float(y.c)
        factor = max(abs(v),1.)
        col = np.flatnonzero(a)
        val.append(a[col]/factor)
        idx.append(col)
        ptr.append(ptr[-1]+len(col))
        rhs.append(v/factor)
        eq.append(b)
    A = csr_matrix((np.concatenate(val),np.concatenate(idx),ptr),shape=(len(sheet),M))
    scale = np.maximum(abs(A).max(axis=0).toarray().ravel(),1.e-80)
    mult = 1000.
    A = A.multiply(mult/scale).tocsr()
    print('model',n,r,T,q,depth,M,A.shape,A.nnz,flush=True)
    b = np.array(rhs)
    eq = np.array(eq)
    objective = 1e4
    res = linprog(objective*mult*rowvec(obj)/scale, A[~eq], b[~eq], A[eq], b[eq],
                  method='highs-ds',
                  options={'dual_feasibility_tolerance':2e-8,
                           'primal_feasibility_tolerance':1e-9,
                           'time_limit':300})
    if not res.success:
        print(res.message,flush=True)
        return
    dual = np.zeros(len(sheet))
    dual[eq] = -res.eqlin.marginals/objective
    dual[~eq] = -res.ineqlin.marginals/objective
    output = {}
    precision = 10**20
    for i,w in enumerate(dual):
        factor = max(abs(float(sheet[i][1].c)),1.)
        u = round(w/factor*precision)
        if u and (u >= 0 or sheet[i][2]):
            output[str(i)] = int(u)
    with open(path,'w') as h:
        json.dump(dict(n=n,r=str(r),T=T,vel=list(map(str,vel)),depth=depth,scale=precision,dual=output),h,separators=(',',':'))
    print('optimum',(.75+.75*res.fun/objective),max(abs(dual)),len(output),res.nit,flush=True)


if __name__ == '__main__':
    find(sys.argv[1],int(sys.argv[2]),F(sys.argv[3]),*map(int,sys.argv[4:]))
