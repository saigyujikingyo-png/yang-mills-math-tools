"""Add the supporting lines of the limiting pressure to the shape certificate.
Reuse the unchanged row generator in ../physical-entropy91.
Python -B cap.py verify cap.json only needs the standard library.
"""
from pathlib import Path
from fractions import Fraction as F
import sys

sibling = Path(__file__).resolve().parent.parent / 'physical-entropy91'
sys.path.insert(0, str(sibling))
from spectra import Row, rows as original_rows, shapes, splits


def extra_rows(n, r, T, vel, depth):
    assert depth >= 10
    obj, sheet = original_rows(n, r, T, vel, depth)
    def u(d, t):
        return Row(terms={(d,F(t)): (F(1),F(0))})
    k = {(0,0):Row(1)}
    def partial(t, d):
        return t*(k[d]+u(d,1)-u(d,t))
    for i in range(1,n+1):
        k[0,i] = (4-partial(r**i,(0,0)))/3
    for i,j in shapes(n):
        if i:
            k[i,j] = (4-partial(r**i,(0,j))-partial(r**j,(0,i)))/2

    def pressure(labels):
        l,m,h = sorted(labels)
        d = (m-l,h-l)
        return splits(k[d]+u(d,1))/r**l

    def direction(labels):
        l,m,h = sorted(labels)
        i,j = m-l,h-l
        b = labels[0]-l
        short = sorted([0,labels[1]-l,labels[2]-l])
        d = (short[1]-short[0],short[2]-short[0])
        ans = splits(partial(r**(b-short[0]),d)-F(4,3))
        for g in sorted({0,i,j}):
            sign = F(2*(g==b),[0,i,j].count(b))-1
            ans += sign*u((i,j,g),1)
        return ans/r**l

    for j in range(n+1):
        # Other two coordinates 0,j. Vary the first over all allowable scales.
        for i in range(j-n,n+1):
            base = pressure([i,0,j])
            di = direction([i,0,j])
            for step in (-1,1):
                if not j-n <= i+step <= n:
                    continue
                val = pressure([i+step,0,j])-base-(r**step-1)*di
                sheet.append((('support',i,j,step),val,False,0))
    return obj, sheet



if __name__ == '__main__':
    assert __debug__
    if sys.argv[1] == 'verify':
        from verify_cap import certify
        c,diag=certify(Path(sys.argv[2]))
        print(float(c),diag)
    elif sys.argv[1] == 'search':
        # Floating search is optional. All its output is checked separately.
        import cut_search
        from scipy.optimize import linprog
        def bounded_search(*a,**kw):
            kw['bounds']=[(-50 if lo is None else 0,50) for lo,hi in kw['bounds']]
            for method,tol in [('highs-ipm',1.e-8),('highs-ipm',1.e-7),('highs-ds',5.e-8)]:
                kw['method']=method
                kw['options'].update({'ipm_optimality_tolerance':1e-9, 'disp':False,
                        'primal_feasibility_tolerance':tol,'time_limit':35,'maxiter':40000})
                opt=linprog(*a,**kw)
                if opt.success:
                    return opt
            return opt
        cut_search.rows=extra_rows
        cut_search.linprog=bounded_search
        cut_search.find(sys.argv[2],int(sys.argv[3]),F(sys.argv[4]),int(sys.argv[5]),0,10)
