"""Optional floating-point search. Every saved integer gets checked separately in check.py."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import sys
from pathlib import Path
from math import ceil
from time import monotonic
import numpy as np
from scipy.optimize import linprog
from budgets import costs
from cover import *


def matrix(b,n,m):
    extra,tilt=powers(b)
    if m:
        inp=np.array([(r,z,d,i,j,k,c) for r,z,d,l,v in pair_cases(b,n,m)
                           for i,j,k,c in v if i<=l],dtype=float)
        r,z,d,i,j,k,w=inp.T
        marks=[1+i*0,i,j,r,i*r,z]
    else:
        r,i,z,d,w=np.array(face_cases(b,n),dtype=float).T
        marks=[1+i*0,i,z,i*(i-1)/2,i*z,z*(z-1)/2,r,r*i,r*z]
        k=i*(i-1)*(i-2)/6
    ref=np.array(extra,float)[r.astype(int)]/POWER
    mult=np.array(tilt,float)[d.astype(int)]/POWER
    target=w/float(SCALE)*ref
    A=np.stack(marks,axis=1)[:,:,None]*mult[:,None,:]
    mat=np.c_[A.reshape(len(d),-1),k*mult[:,-1]]
    return mat/target[:,None]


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
    if m:confirm_pair(b,n,m,ans)
    else:confirm_face(b,n,ans)
    return ans


def run(b):
    start=monotonic()
    rows=costs(b)
    print('moments ready',round(monotonic()-start,2),flush=True)
    cert={}
    path=Path(__file__).with_name("cover_"+str(int(10**5*b))+".txt")
    with path.open("w") as file:
        for mtx in [rows[0],{(n,0):v for n,v in rows[1].items()}]:
            for (n,m),obj in mtx.items():
                w=propose(b,n,m,obj)
                cert[n,m]=w
                print(n,m,*w,file=file)
                if n==m and n%10==0:print(n,'elapsed',round(monotonic()-start,2),flush=True)
    report=total(b,rows,cert)
    print('pair,face,cases',float(report[0]),float(report[1]),report[2:],round(monotonic()-start,2))


if __name__=='__main__':
    b=F(sys.argv[1]) if len(sys.argv)>1 else F('.826')
    run(b)

