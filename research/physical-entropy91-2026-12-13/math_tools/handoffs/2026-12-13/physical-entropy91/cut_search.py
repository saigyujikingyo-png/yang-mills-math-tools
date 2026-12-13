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
    # Isolate linearly independent equalities, all choices are checked again.
    from scipy.linalg import qr
    raw_eq = [i for i,row in enumerate(sheet) if row[2]]
    keys = {k for i in raw_eq for k in sheet[i][1].a}
    keylist = sorted(keys)
    R = np.zeros((len(raw_eq),1+2*len(keys)))
    for j,i in enumerate(raw_eq):
        row = sheet[i][1]
        R[j,0] = float(row.c)
        for k,(p,v) in row.a.items():
            l = 1+keylist.index(k)*2
            R[j,l:l+2] = float(p),float(v)
    R /= np.maximum(np.linalg.norm(R,axis=1),1.e-30)[:,None]
    _, U, order = qr(R.T,mode='economic',pivoting=True)
    J = np.sum(np.abs(np.diag(U)) > 5.e-13)
    take = sorted([raw_eq[j] for j in order[:J]]+[j for j,row in enumerate(sheet) if not row[2]])
    nrows = len(take)
    vec = np.zeros(nrows)
    coeff = np.array([float(sheet[i][1].y) for i in take])
    terms = {}
    for rowid,i in enumerate(take):
        vec[rowid] = float(sheet[i][1].c)
        for (d,t),(p,v) in sheet[i][1].a.items():
            if d not in terms:
                terms[d] = {}
            if t not in terms[d]:
                terms[d][t] = np.zeros((2,nrows))
            terms[d][t][:,rowid] = float(p),float(v)
    tags = np.array([sheet[i][2] for i in take])
    scale = np.maximum(np.abs(vec),1.)
    objective = 1.e4
    bounds = [(None,None) if eq else (0,None) for eq in tags]
    Y = coeff/scale
    mult = 50.
    mats, sizes, IDs = [], [], []
    for d in S:
        proj = terms.get(d,{})
        if not proj: continue
        index = np.flatnonzero(sum(abs(mat).sum(axis=0) for mat in proj.values()))
        # Poisson rows far beyond range can be handled separately.
        seq = np.unique(np.r_[np.arange(0,min(100*T,case*T if case>1 else 55*T)),
                              np.geomspace(55*T,250*T,131).astype(int)])
        arr = np.zeros((len(seq),len(index)))
        for t,(a,b) in proj.items():
            arr += ((1-float(t)/T)**seq)[:,None]*(a[index][None,:]+b[index][None,:]/(seq+1)[:,None])
        arr /= scale[None,index]
        cost = np.maximum(abs(arr).max(axis=1),1.e-54)
        arr /= cost[:,None]
        mats.append((seq,index,arr))
        sizes.append(d)
        seed = np.unique(np.r_[np.arange(10), np.linspace(0,len(seq)-1,45).astype(int),
                    np.geomspace(10,len(seq)-1,20).astype(int)])
        IDs.append(seed)
    print('active',n,r,T,q,depth,'variables',nrows,'rank',J,flush=True)
    from scipy.sparse import vstack
    step = 0
    wbest, best = None, None
    while step < 45:
        grid = [csr_matrix(Y[np.newaxis,:])]
        for (seq,index,arr),pos in zip(mats,IDs):
            k,l = len(pos),len(index)
            grid.append(csr_matrix((arr[pos].ravel(),np.tile(index,k),np.arange(k+1)*l),
                           shape=(k,nrows)))
        C = -mult*vstack(grid)
        b = np.zeros(C.shape[0])
        b[0] = -mult
        # objective = min c.dot(w), majorant A w <= vector with sole y = 1.
        opt = linprog(objective*vec/scale, -C, -b, bounds=bounds, method='highs-ds',
           options={'dual_feasibility_tolerance':1.e-7, 'primal_feasibility_tolerance':1.e-9,
                    'time_limit':70,'maxiter':50000})
        if not opt.success:
            print(opt.message,flush=True)
            break
        nadded, worst = 0,0
        for j, ((seq,index,arr),pos) in enumerate(zip(mats,IDs)):
            margin = (arr@opt.x[index])
            margin[pos] = 0
            bad = np.flatnonzero(margin > 7.e-11)
            if not len(bad):
                continue
            worst = max(worst,np.max(margin))
            d = bad[np.argsort(-margin[bad])]
            takej = np.unique(d[:8])
            IDs[j] = np.union1d(pos,takej)
            nadded += len(takej)
        step += 1
        best = (.75-.75*opt.fun/objective)
        wbest = opt.x/scale
        print('round',step,C.shape[0],nadded,'opt',best,'worst',worst,'iter',opt.nit,flush=True)
        if nadded == 0: break
    if wbest is None: return
    dual = np.zeros(len(sheet))
    dual[take] = wbest
    output = {}
    precision = 10**22
    for i,w in enumerate(dual):
        u = round(w*precision)
        if u and (u >= 0 or sheet[i][2]):
            output[str(i)] = int(u)
    with open(path,'w') as h:
        json.dump(dict(n=n,r=str(r),T=T,vel=list(map(str,vel)),depth=depth,scale=precision,dual=output),h,separators=(',',':'))
    print('optimum',best,max(abs(dual)),len(output),flush=True)


if __name__ == '__main__':
    find(sys.argv[1],int(sys.argv[2]),F(sys.argv[3]),*map(int,sys.argv[4:]))
