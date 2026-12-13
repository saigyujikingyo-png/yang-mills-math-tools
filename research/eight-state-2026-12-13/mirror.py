"""Full Z/4 table witnesses for a non-split central extension. No Wilson sampling."""
from itertools import product
from fractions import Fraction as Q
from collections import Counter
import json
from flux import peak

W=list(product(range(4),repeat=3))
Z=(0,0,0)
Z6=Z+Z
def require(ok,what):
    if not ok:
        raise ArithmeticError(what)


def even(m):
    return all(v%2==0 for v in m)


def orient(m,e,t):
    # Ordered 01,02,03,12,13,23. Antisymmetry supplies the remaining entries.
    f=[[0]*4 for i in range(4)]
    axes=[x for x in range(4) if x!=t]
    for x,y,v in zip([t]*3+axes[1:]+axes[:1],axes+axes[2:]+axes[:2],e+m):
        f[x][y]=v%4
        f[y][x]=-v%4
    return tuple(f[x][y] for x in range(4) for y in range(x+1,4))


def audit(dual):
    counts=Counter()
    for t in range(4):
        shapes=Counter()
        data=Counter()
        for m in W:
            vals=[]
            for e in W:
                w=orient(m,e,t)
                data[w]+=1
                val=int(dual=='M') if dual=='M' else 64*int(w==Z6)
                vals.append(val)
                counts[t,tuple(x%2 for x in w)]+=val
            for chi in W:
                amp=[0]*4
                for e,v in zip(W,vals):
                    if v:
                        amp[sum(a*b for a,b in zip(e,chi))%4]+=v
                require(amp[1]==amp[3] and (amp[0]-amp[2])%64==0,'real integer')
                phi=(amp[0]-amp[2])//64
                require(phi==int((chi==Z) if dual=='M' else (m==Z)),'projection')
                if m==Z: shapes['trivial']+=phi
                if even(m) and even(chi): shapes['ordinary']+=phi
                if chi==Z: shapes['full']+=phi
        require(len(data)==4096 and set(data.values())=={1},'orientation')
        require(shapes['ordinary']==8,'ordinary roots')
        for code in product(range(2),repeat=6):
            value=counts[t,code]
            require(value==64*int(dual=='M' or code==Z6),'visible backgrounds')
            for k,x in enumerate(code):
                if x:
                    one=tuple(int(i==k) for i in range(6))
                    require(value<=counts[t,one],'single-plane bound')
    p=Q(17,200)
    require(Q(1,8)*Q(17,16)/Q(5,4)**2==p and p<=peak(p)<=Q(1,10),'root')
    totals=[Q(shapes[name],8)/p for name in ('trivial','full')]
    require([4096*(v-1)**12<=1 for v in totals]==[dual=='M',dual=='E'],'opposite choices')
    return dict(label=dual,coefficients=dict(shapes),fourier_tests=4*len(W)**2,
                ordinary_purity=str(p),upper_by_p=list(map(str,totals)))


if __name__=='__main__':
    print(json.dumps([audit(c) for c in "ME"],sort_keys=True,indent=2))
