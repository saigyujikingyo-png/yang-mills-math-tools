"""One row per independent pair in both follow-ups. No pooled risk statement."""
from pathlib import Path
from fractions import Fraction as Q
from math import factorial
import numpy as np
import json
here=Path(__file__).resolve().parent

def load(n):return np.loadtxt(here/(n+'.csv'),delimiter=',')
def dec(x):return float('%.10g'%x)
def stats(x):return [dec(np.mean(x)),dec(np.std(x,ddof=1)/np.sqrt(len(x)))]
def summary(w):
    s=np.abs(w)
    h=1/np.cosh(s/2)
    a=np.exp(-np.maximum(w,0.))
    return dict(n=len(w),W_median=dec(np.median(w)),range=[dec(np.min(w)),dec(np.max(w))],
        h=stats(h),h_cold_hot=[dec(h[::2].mean()),dec(h[1::2].mean())],
        mean_acceptance=dec(np.mean(a)),neg_work=int(np.sum(w<0)),
        j=dec(np.mean(1/np.cosh(s/4)**2)))

def main():
    data=load('paths');assert data.shape==(288,6)
    ref=np.loadtxt(here.parent/'shape-balance'/'transport.csv',delimiter=',')
    runs={}
    for i in range(3):
        for d in (1,4,16,64,256,1024):
            a=data[(data[:,1]==i)&(data[:,2]==d)]
            assert np.array_equal(a[:,0],np.arange(16))
            if d==1:assert np.max(abs(a[:,3]+ref[::8,7]))<1e-6
            runs[str(i)+'-'+str(d)]=summary(a[:,3])
    new={}
    for f in ('fresh','middle'):
        a=load(f)
        assert a.shape==(32,27) and np.isfinite(a).all()
        assert np.array_equal(a[:,0],np.arange(32)) and np.all(a[:,1:3]==[1,4096])
        assert np.all(a[:,4]>=a[:,5]**2) and np.all(4096*a[:,4]>=a[:,3]**2)
        assert np.all(np.abs(a[:,9:])<=1+1e-8)
        w=a[:,3];left=a[:,6];right=w-left
        y=summary(w)
        y.update(no_steps_W_median=dec(np.median(a[:,8])),raw_W_median=dec(np.median(a[:,7])),
             magnetic=[stats(a[:,j]) for j in (9,18)],wind_square=[stats(a[:,j]) for j in (11,20)],
             arm_medians=[dec(np.median(x)) for x in (left,right)],
             left_right_cov=dec(np.cov(left,right)[0,1]),
             paired_half_barker=stats(sum(1/(1+np.exp(x)) for x in (left,right))))
        new[f]=y
    bound=Q(58**41,factorial(41)*factorial(42))/(1-Q(58,42*43))
    H=np.mean(1/np.cosh(load('fresh')[:,3]/2))
    Hc=np.mean(1/np.cosh(load('middle')[:,3]/2))
    lo=H-np.sqrt(np.log(20)/64)
    print(json.dumps(dict(exploration=runs,new=new,
         nominal_Ho_lower=dec(lo),nominal_X_upper_if_stationary=dec(1/lo),
         descriptive_X=dec(Hc/H),ideal_exponent=dec(24*2.510363*216/4096),
         series_tail_bound=dec(float(bound)),combined_event=False,
         initial_law_certified=False,physical_power_certified=False),indent=2))
if __name__=='__main__':main()
