"""All signed directions, without rounding raw inputs to decimal endpoints."""
import json
from math import sqrt
from fractions import Fraction as Q
import numpy as np
from scipy.stats import f
from replay import read,IN

def positive(a):
    a=[row[:] for row in a]
    for k in range(len(a)):
        assert a[k][k]>0
        for i in range(k+1,len(a)):
            for j in range(k+1,len(a)):
                a[i][j]-=a[k][j]*a[i][k]/a[k][k]
    return True
def bound(x,y,k):
    # The two outer Bernstein coefficients are (x,x),(y,y). The middle uses (x,y).
    n=len(x)
    def check(u,v):
        a=[sum(c) for c in zip(*u)]
        b=[sum(c) for c in zip(*v)]
        def entry(i,j):
            cross=sum(w[i]*z[j] for w,z in zip(u,v))
            return k*k*n*cross-(k*k+n-1)*a[i]*b[j]
        return positive([[entry(i,j)+entry(j,i) for j in range(len(a))] for i in range(len(a))])
    return sum([check(x,x),check(x,y),check(y,y)])
def main():
    new=read()
    old=np.load(IN/'confirm.npz',allow_pickle=False)['frames']
    out=[]
    for i,L in enumerate([4,6]):
        u=Q('.011744138') if L==4 else Q('.00999876')
        x=np.concatenate([old[i,:,:,18:27],new[i,:,:,12:21],new[i,:,:,33:42]],axis=2)
        x=x.reshape(32,96,3,3,3).swapaxes(2,3).reshape(32,96,3,9)
        raw=[[[sum(map(Q.from_float,frames[:,t,k])) for k in range(9)] for t in range(3)] for frames in x]
        for dim,k in zip([3,9],map(Q,['2.963','5.409'] if L==4 else ['2.410','4.103'])):
            lo=[c[-dim:] for a,b,c in raw]
            hi=[[c[j]+u*(b[j]-a[j]) for j in range(9-dim,9)] for a,b,c in raw]
            count=bound(lo,hi,k)
            risk=.05 if dim==3 else .025
            hot=sqrt(31*dim/(32-dim)*f.isf(risk,dim,32-dim))
            assert k<hot
            out.append(dict(side=L,dimension=dim,max_all_u=str(k),matrices=count,
                        nominal_risk=risk,Hotelling_radius=hot))
    return out
if __name__=='__main__':print(json.dumps(main(),indent=2))
