"""Frozen affine matrix. Compute exact statistics from the stored binary observations."""
import json,math
from pathlib import Path
from fractions import Fraction as Q
import numpy as np
from scipy.special import stdtrit
here=Path(__file__).resolve().parent
scale=10**16

def values(z):
    a,b,c,d=z[0]
    u=Q(1,32)
    g=np.array([[a,b],[b,a]],dtype=object)
    h=np.array([[c,d],[d,c]],dtype=object)
    wall=np.array([[a,d],[d,a]],dtype=object)
    cross=np.array([[b,c],[c,b]],dtype=object)
    cost=-2*u*cross+u*u*wall
    g,h=g+cost,h+cost
    D=np.array([[z[2,0],z[3,0]],[z[3,0],z[4,0]]],dtype=object)
    L=(z[1:3,:2]-u*z[1:3,1:3]).T
    tau,eta=Q(1,384),Q(1,1024)
    X=np.array([[27458,1348],[2845,415]],dtype=object)*Q(1,2**20)
    S=np.array([[1,-Q(13,256)],[0,1]],dtype=object)
    Y=X.T@L+L.T@X-X.T@(g+(1/tau-1)*h)@X-(tau+(1-tau)*eta)*D
    W=S.T@Y@S
    assert W[0,1]==W[1,0]
    def one(i,t,x,e):
        return 2*x*L[0,i]-x*x*(g[0,0]+(t-1)*h[0,0])-(Q(1,t)+(1-Q(1,t))*e)*D[i,i]
    return W[0,0],W[0,1],W[1,1],one(0,32,Q(1,32),Q(1,2)),one(1,64,Q(1,640),Q(1,16))
def rows():
    return np.array([values(a.reshape(5,4)) for a in np.eye(20,dtype=int).astype(object)],dtype=object).T
def fm(q):return float('%.12g'%float(q))
def up(x):return -((-x)//1)
def sqrtup(x):
    t=math.isqrt((x*10**48)//1)
    return Q(t+int(t*t<x*10**48),10**24)
def report(who):
    q=np.load(here/'fresh6.npz',allow_pickle=False)['x']
    assert q.shape==(32,56,2,5,4)
    z=q[:,:,who].reshape(32,56,20)
    C=rows()
    totals=np.array([[sum(map(Q.from_float,v))/56 for v in chain.T] for chain in z],dtype=object)
    vals=totals@C.T
    for i in range(32):assert list(vals[i])==list(values(totals[i].reshape(5,4)))
    critical=-stdtrit(31,.035/6)
    crit=Q(math.ceil(critical*10**10)+1,10**10)
    t=model=Q(2)*Q(27,100)**21
    out=[]
    for row,c in zip(vals.T,C):
        y=sum(row)/32
        se2=sum((v-y)**2 for v in row)/(31*32)
        sd=sqrtup(se2)
        fee=t*sum(map(abs,c))
        e=crit*sd
        low=((y-e)*scale)//1
        high=up((y+e)*scale)
        f=up(fee*scale)
        out.append(dict(mean=fm(y),se=fm(sd),cold=fm(sum(row[::2])/16),hot=fm(sum(row[1::2])/16),
                        start_z=fm((sum(row[::2])-sum(row[1::2]))/(32*sd)),
                        fee_e16=f,lo=low-f,hi=high+f,ring_lo=low,ring_hi=high))
    def test(prefix):
        a,b,d,p,r=[v[prefix+'lo'] for v in out]
        b=max(abs(b),abs(out[1][prefix+'hi']))
        det=a*d-b*b
        return dict(lower_diag=[a,d],off_max=b,det_e32=det,both=a>0 and d>0 and det>0,
                    PF=p>0,PPF=r>0,scalar_e16=[p,r])
    return dict(critical_used=str(crit),thermal_bound=str(model),rows=out,ring=test('ring_'),vacuum=test(''))
if __name__=='__main__':
    print(json.dumps(dict(arms=report(1),raw_diagnostic=report(0)),indent=2))
