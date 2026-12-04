"""Fixed-box spatial and two-time bounds from complete chain averages."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import ceil, floor, sqrt
from pathlib import Path

import numpy as np
from scipy.stats import t

HERE = Path(__file__).resolve().parent
BLEND = np.array([1, -44, 256]) / 256
HEAT = lambda j: .420**(j//8)*.898**(j%8)
A = 2.752611e-7
H = 91.4789e-6


def mean_se(x):
    return x.mean(), x.std(ddof=1)/sqrt(len(x))


def interval(x, risk, pad, sides=2):
    center, se = mean_se(x)
    width = t.ppf(1-risk/sides,len(x)-1)*se+pad
    return center-width, center+width


def scaled_box(lo, hi, unit=10**12):
    return Q(floor(lo*unit)-1,unit), Q(ceil(hi*unit)+1,unit)


def matrix_upper(box):
    # Keep the signed central off-diagonal and dominate its error in Loewner order.
    l,u = box[1]
    mid,rad = (l+u)/2,(u-l)/2
    return np.array([[box[0][1]+rad,mid],[mid,box[2][1]+rad]],dtype=object)


def det2(a):
    return a[0,0]*a[1,1]-a[0,1]*a[1,0]


def pd2(a):
    return a[0,0]>0 and det2(a)>0


def two_time(normal, prior):
    cols=np.array([[1,0,0],32*BLEND])
    boxes=[]
    for word,lim in [('old_h',8),('original_contact',12)]:
        chain=prior[word].mean(1) @ cols.T
        for i,c in enumerate(cols):
            # Each contact is originally a separated M-reader pair on the 288-circle.
            pad=sum(abs(k)*(1.5e-9+16*lim*(HEAT(288-j)+HEAT(288))) for j,k in enumerate(c,1))
            # Two complete temporal endpoints in the vacuum. Each conditional projection is centered.
            pad+=16*(16*np.abs(c).sum())*lim*HEAT(192)
            boxes.append(scaled_box(*interval(chain[:,i],.01/4,pad)))

    basis=np.array([[1,0,0,0,0],[-.5,0,0,0,1]])
    data=np.einsum('ij,njk,lk->nil',basis,normal,basis)
    dbox=[]
    for i,j in [(0,0),(0,1),(1,1)]:
        pad=2*(8,12)[i]*(8,12)[j]*HEAT(288)+1.e-9
        dbox.append(scaled_box(*interval(data[:,i,j],.005/3,pad)))
    cost=matrix_upper(dbox)
    assert pd2(cost)
    with np.load(HERE.parent/'denom48'/'frames.npz',allow_pickle=False) as z:
        arms=z['arms'][:,:,:,0,:,:]
    left=np.roll(arms,1,axis=2)[:,:,:,[4,3,2],:]
    right=arms[:,:,:,:3,:]
    lhs=np.einsum('ij,cfbjn->cfbin',cols,left)
    rhs=np.einsum('ij,cfbjn->cfbin',cols,right)
    gram=np.einsum('cfbin,cfbjn->cij',lhs,rhs)/np.prod([arms.shape[k] for k in (1,2,4)])
    gram=(gram+gram.transpose(0,2,1))/2
    wbox=[]
    for i,j in [(0,0),(0,1),(1,1)]:
        pad=1e-9*np.abs(cols[i]).sum()*np.abs(cols[j]).sum()
        wbox.append(scaled_box(*interval(gram[:,i,j],.01/3,pad)))
    source=matrix_upper(wbox)*(1+Q(1,10**13))  # Z_288 <= 1+.420^36
    assert HEAT(288)<1e-13 and pd2(source)
    adj=np.array([[cost[1,1],-cost[0,1]],[-cost[1,0],cost[0,0]]],dtype=object)
    corners=[np.array(x,dtype=object).reshape(2,2) for x in product(*boxes)]
    assert all(det2(x)<0 for x in corners)
    def passes(eta):
        return all(pd2(x.T@adj@x-det2(cost)*eta*source) for x in corners)
    lo,hi=0,10**9
    while hi-lo>1:
        mid=(lo+hi)//2
        if passes(Q(mid,10**9)):
            lo=mid
        else:
            hi=mid
    assert passes(Q(lo,10**9))
    print('R intervals (PM,32f) by h,g:',np.array(boxes,float))
    print('upper matrices of trial costs and source Gram:',np.asarray(cost,float),np.asarray(source,float))
    print('two-time retained fraction:',lo/1e9,'additional plane fraction:',lo/1e9*(2*8.28e-64/3))
    from paired import signed_matrix
    paired=signed_matrix(np.asarray(cost,float),np.asarray(source,float))
    assert paired>lo/1e9
    return lo/1e9


def main():
    from transfer_check import check as transfer
    print("resolvent tests:",transfer())
    with np.load(HERE/'frames.npz',allow_pickle=False) as z:
        data=z['frames']
    assert data.shape==(24,20,52)
    assert sha256(data.tobytes()).hexdigest()=='809d8c381069beeb337435049c9d6bdbfecad52ceb99af0c7ec434ba378a3c04'
    assert len({tuple(v) for v in data[:,:,:2].reshape(-1,2)})==480
    raw=data.mean(axis=1)
    normal=raw[:,2:27].reshape(-1,5,5)
    mirror=raw[:,27:].reshape(-1,5,5)
    np.testing.assert_allclose(mirror[:,[0,2]],normal[:,[0,2]],atol=1e-12,rtol=0)
    cost=interval(normal[:,1,1],.0025,128*HEAT(288)+1e-9,1)[1]
    far=min(16*(301/16)*8*HEAT(192),32*sqrt(A*HEAT(192)))
    old_share=(H-far)**2/(A*cost)
    print("fixed translation cost, endpoint, old share:",cost,far,old_share)
    for alpha in [0,1/16,1/8]:
        c=np.array([-alpha,1,0,0,0])
        signal=np.einsum('i,nij,j->n',c,mirror,c)
        upper=interval(signal,.0025,2*(8*(1+alpha))**2*HEAT(288)+1e-9,1)[1]
        net=(1-alpha)*H-sqrt(A*upper)-far
        gain=max(0,net)**2/(A*cost)
        print('translated h:',alpha,'old cost:',upper,'net:',net,'fraction:',gain)
    # The sharper denominator may use a single Q1 in place of Q1-h/2 in the final Cauchy bound.
    qcost=interval(normal[:,4,4],.0025,128*HEAT(288)+1e-9,1)[1]
    signed=(.5-1/16)*H+3.7199e-5-sqrt(A*.00564615)-far
    print('Q1 residual with old subtraction, Q1 cost:',qcost,'net:',signed,'fraction:',signed**2/(A*qcost))
    print("orthogonal sum:",old_share+signed**2/(A*qcost))
    one=2*8.28e-64/(3*.548212)*max(0,4.5117e-5/sqrt(A)-sqrt(.00540828))**2
    print("one-step endpoint check, all half-widths:",one)
    assert signed>0 and one>0
    with np.load(HERE.parent/'sewn-source-norm'/'residual.npz',allow_pickle=False) as z:
        cuts=z['cuts']
    arms=cuts[...,4:].reshape(32,24,16,3,6)
    for name,start,alpha,risk in [('far',1,1/16,.008),('near',3,1/4,.003)]:
        vals=arms[...,start:start+2].mean(axis=-1)-alpha*cuts[...,0,None]
        pairs=(vals[...,0]*vals[...,1]+vals[...,0]*vals[...,2]+vals[...,1]*vals[...,2])/3
        dcap=interval(pairs.mean(axis=(1,2)),risk,
                      1e-9+(8*(1+alpha))**2*(HEAT(276)+HEAT(288)),1)[1]
        old=(alpha-.5)*H+sqrt(A*dcap)
        net=3.7199e-5-old-far
        # Q0 and Q1 have the same unconditioned cost by translation.
        share=max(0,net)**2/(A*qcost)
        print('three-fork',name,'old-square',dcap,'U upper',old,'net',net,'fraction',share,
              'orthogonal sum',old_share+share)
        if name=='far':
            assert dcap<.002378918 and share>.015
        else:
            assert dcap<.024020357 and net<0
    with np.load(HERE.parent/'denom48'/'prior.npz',allow_pickle=False) as p:
        assert two_time(normal,p)>0


if __name__=='__main__':
    main()
