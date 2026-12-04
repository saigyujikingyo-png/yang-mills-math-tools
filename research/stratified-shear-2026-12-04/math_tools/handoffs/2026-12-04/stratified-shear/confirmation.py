"""A signed response frozen on the first data, tested on the original independent six-cube batch."""
from pathlib import Path
import numpy as np
from scipy.stats import t
from far_label import budget
from measure import unpack,run,estimate,PRICE,SHARE
HERE=Path(__file__).resolve().parent

def signed_volume(r):
    # A third-row response corrected for both uncertain old rows.
    # Products use distinct original chains before averaging.
    n=len(r)
    x,y,z=r[:,0],r[:,1],r[:,2]
    a,b,c=x.sum(0),y.sum(0),z.sum(0)
    det=lambda p,q,u: (np.cross(p,q)*u).sum(axis=-1)
    repeated=det(x,y,c)+det(x,b,z)+det(a,y,z)
    return (det(a,b,c)-repeated.sum()+2*det(x,y,z).sum())/(n*(n-1)*(n-2))

def full():
    with np.load(HERE/'confirm.npz',allow_pickle=False) as arc:
        values=arc['frames']
    assert values.shape==(32,48,56)
    r,w,h,d=unpack(values.mean(axis=1))
    direction=np.array([17,-659,4096])/4096.
    reply=r[:,3]@direction
    avg,err=estimate(reply)
    pad=1e-9*np.abs(direction).sum()
    upper=avg+t.ppf(.95,31)*err+pad
    bilateral=np.array([-1.,1.])*(t.ppf(.975,31)*err+pad)+avg
    with np.load(HERE.parent/'physical39-measure/rank.npz',allow_pickle=False) as arc:
        ref=arc['frames']
    np.testing.assert_array_equal(values[...,53:55],ref[...,58:])
    orig=ref.mean(axis=1)
    # The two old responses and all Hankel entries share these original outer chains.
    alt_r=r.copy()
    for j in range(3):
        alt_r[:,0,j]=orig[:,3*j]/np.sqrt(6)
        alt_r[:,1,j]=(orig[:,3*j+1]-.375*orig[:,3*j])/np.sqrt(6)
    alt_d=np.empty_like(d)
    for i in range(3):
        for j in range(3):
            alt_d[:,i,j]=orig[:,3*(i+j+1)]
    alt_d[:,2,2]+=orig[:,19]-alt_d@direction@direction
    np.testing.assert_allclose(alt_d@direction@direction,orig[:,19],rtol=0,atol=1e-16)
    # Three simultaneous working intervals for the thermal mean, old first row,
    # and the average of the two same-cut stratifications.
    def interval(a,pad):
        mean,err=estimate(a)
        size=t.ppf(1-.05/6,31)*err+pad
        return np.array([mean-size,mean+size])
    Bsum=sum(abs(k)*float(budget(6,i+1)) for i,k in enumerate(direction))
    ip=interval((r[:,2,:]+r[:,4,:])@direction/2,1e-9*np.abs(direction).sum())
    im=interval(alt_r[:,0,:]@direction,1e-9*np.abs(direction).sum())
    is_=interval(values[...,51].mean(axis=1)-.6,1e-9)
    products=np.outer(im,is_)/2
    calibrated=[ip[0]+products.min()-Bsum/2,ip[1]+products.max()+Bsum/2]
    tables={}
    trained=run(True)[6]['trial_rows']
    for name,cols in [('old',[0,1]),('stratum',[0,1,2]),('all',[0,1,2,3,4])]:
        coef=np.array(trained[name]['coef'])
        numerator=coef.T@r[:,cols,:]
        cost=coef.T@(w[:,cols,:][:,:,cols]+PRICE*h[:,cols,:][:,:,cols])@coef
        mats=(1+PRICE)*(numerator+numerator.swapaxes(-1,-2)-cost)-(1+PRICE*SHARE)*d
        m,se=estimate(mats)
        b=np.abs(coef).sum(axis=0)
        radius=t.ppf(1-.05/(2*18),31)*np.asarray(se)+1e-9*((1+PRICE)*(b[:,None]+b[None,:]+(1+PRICE)*np.outer(b,b))+1+PRICE*SHARE)
        tables[name]=dict(matrix=m,se=se,minimum=float(np.linalg.eigvalsh(m)[0]),
                          lower=float(np.linalg.eigvalsh(m)[0]-np.linalg.norm(radius,2)))
    # Review improvement, same frozen witnesses as above.
    borrowed={}
    for name,cols in [('old',[0,1]),('stratum',[0,1,2]),('all',[0,1,2,3,4])]:
        coef=np.array(trained[name]['coef'])
        cross=coef.T@alt_r[:,cols,:]
        cost=coef.T@(w[:,cols,:][:,:,cols]+PRICE*h[:,cols,:][:,:,cols])@coef
        m,se=estimate((1+PRICE)*(cross+cross.swapaxes(-1,-2)-cost)-(1+PRICE*SHARE)*alt_d)
        # Conservatively cover the native-moment per-entry work pad after
        # both the old-response substitution and the fixed signed replacement in D.
        b=np.abs(coef).sum(0)
        pads=1e-9*(2*(1+PRICE)*(b[:,None]+b[None,:])+
                   (1+PRICE)**2*np.outer(b,b)+(1+PRICE*SHARE)*(2+np.abs(direction).sum()**2))
        radius=t.ppf(1-.05/(2*18),31)*np.array(se)+pads
        borrowed[name]=dict(matrix=m,se=se,minimum=float(np.linalg.eigvalsh(m)[0]),
                             lower=float(np.linalg.eigvalsh(m)[0]-np.linalg.norm(radius,2)))
    dets={}
    for i in (2,3,4):
        a=r[:,[0,1,i],:]
        point=signed_volume(a)
        leave=np.array([signed_volume(np.delete(a,j,axis=0)) for j in range(len(a))])
        jack=np.sqrt((len(a)-1)/len(a)*np.sum((leave-leave.mean())**2))
        dets[i]=[float(point),float(jack)]
    return dict(mean=avg,chain_se=err,upper_onesided=float(upper),two_sided=bilateral.tolist(),
                sign_confirmed=bool(upper<0),directions=estimate(r@direction),R=estimate(r),W=estimate(w),
                H=estimate(h),D=estimate(d),denominator=estimate(d@direction@direction),
                trained_gate=tables,branch_gate=borrowed,distinct_chain_determinants=dets,
                remote_connected_bound=float(Bsum),calibrated_stratum_interval=calibrated,
                branch_Dp=estimate(orig[:,19]))
if __name__=='__main__':
    print({k:v for k,v in full().items() if k not in ('R','W','H','D','trained_gate')})
