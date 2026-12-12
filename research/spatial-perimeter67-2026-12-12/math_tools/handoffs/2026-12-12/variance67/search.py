"""Optional floating-point search. Every saved integer gets checked separately in check.py."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import sys
from pathlib import Path
from math import ceil
from time import monotonic
import numpy as np
from scipy.optimize import linprog
from envelope import *


def matrix(b,n,m):
    return np.array([np.array(col,float)*float(SCALE)/float(lhs) for lhs,col in cases(b,n,m)])


def propose(b,n,m,obj):
    H=matrix(b,n,m)
    c=np.array(obj,float)
    Z=np.maximum(1e-90,c/c[0])
    unit=1/min(H[:,0])
    M=np.minimum((H/Z[None,:])*unit,1e7)
    ix=np.array([0],int)
    for _ in range(80):
        sol=linprog(np.ones_like(c),A_ub=-M[ix],b_ub=-np.ones(len(ix)),method='highs')
        if not sol.success:
            sol=linprog(np.ones_like(c),A_ub=-M[ix],b_ub=-np.ones(len(ix)),method='highs-ipm',options={'presolve':False})
        assert sol.success,(n,m,sol.message)
        y=M@sol.x
        low=min(y)
        if low>.999995:break
        idx=np.argpartition(y,min(4,len(y)-1))[:5]
        ix=np.unique(np.r_[ix,idx[y[idx]<=.999995]])
    assert low>.999995
    ans=[ceil(max(0,x)*1.000001*unit*float(SCALE)/low) for x in sol.x/Z]
    verify(b,n,m,ans)
    return ans



def run(b,cut):
    start=monotonic()
    rows=active(b,cut)
    print('moments ready',round(monotonic()-start,2),flush=True)
    cert={}
    path=Path(__file__).with_name('grid_'+str(int(10**5*b))+'.txt')
    with path.open('w') as file:
        for (n,m),obj in rows.items():
            w=propose(b,n,m,obj)
            cert[n,m]=w
            print(n,m,*w,file=file)
            if n==m and n%10==0:print(n,'elapsed',round(monotonic()-start,2),flush=True)
    report=total(b,rows,cert)
    print('pair,face,cases',float(report[0]),float(report[1]),report[2:],round(monotonic()-start,2))


if __name__=='__main__':
    run(F(sys.argv[1]),int(sys.argv[2]))
