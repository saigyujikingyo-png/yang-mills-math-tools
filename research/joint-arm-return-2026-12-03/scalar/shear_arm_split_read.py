"""Static SU(2) frame reader for the opposite-arm projection and full signed costs.
No updater or production random stream. Input order is (t,z,y,x,mu,quaternion).
"""
import json
import numpy as np
from .shear_projected_arm import row

TRI=[(i,j) for i in range(3) for j in range(i,3)]
ORIENT=((1,2,3),(2,3,1),(3,1,2))


def shift(x,mu,h=1):
    return np.roll(x,-h,axis=(0,3,2,1)[mu])


def conj(x):
    return x*np.array([1.,-1.,-1.,-1.])


def dot(x,y):
    return np.sum(x*y,axis=-1)


def mul(x,y):
    a,b=x[...,0:1],y[...,0:1]
    u,v=x[...,1:],y[...,1:]
    return np.concatenate((a*b-dot(u,v)[...,None],a*v+b*u+np.cross(u,v)),axis=-1)


def sym(a,b):
    return (a.T@b+b.T@a)/(2*len(a))


def paired_cost(left,right):
    """Rows are two independent sets of FULL spatial score sums at the same three cuts.
    Input arrays must already contain both time forces. Do not pair different cuts.
    """
    a,b=np.asarray(left,float),np.asarray(right,float)
    if a.ndim!=2 or a.shape!=b.shape or not len(a) or not np.isfinite([a,b]).all():
        raise ValueError("expected two matching finite arrays (cuts, words)")
    return sym(a,b)


def measure(q,beta=2.299188):
    """Averages over translations in time and three cyclically rotated walls.
    This computes raw frame observables only. Vacuum identities require a thermal budget.
    """
    q=np.asarray(q,float)
    if q.ndim!=6 or q.shape[-2:]!=(4,4):
        raise ValueError("expected (t,z,y,x,mu,quaternion)")
    nt,L=q.shape[:2]
    if nt<22 or L<4 or L%2 or q.shape[1:4]!=(L,L,L):
        raise ValueError("require a cubic even box of side >=4 and nt>=22")
    if not np.isfinite(q).all() or np.max(abs(dot(q,q)-1))>1e-10:
        raise ValueError("links must be unit quaternions")
    root=L**1.5
    coords=np.indices((L,L,L))
    def total(x):
        return np.sum(x,axis=(1,2,3))/root
    def staples(mu,nu):
        a,b=q[...,mu,:],q[...,nu,:]
        prev=shift(b,nu,-1)
        return (mul(mul(b,shift(a,nu)),conj(shift(b,mu))),
                mul(mul(conj(prev),shift(a,nu,-1)),shift(prev,mu)))
    def loops(i,j):
        a,b=q[...,i,:],q[...,j,:]
        l,r=mul(a,shift(b,i)),mul(b,shift(a,j))
        long=dot(mul(l,shift(shift(b,i),j)),mul(mul(b,shift(b,j)),shift(a,j,2)))
        return total(dot(l,r)),total(long)
    out=[]
    for i,j,k in ORIENT:
        a,r=loops(i,k)
        b,t=loops(j,k)
        mag=a-b
        word=(mag+r-t)/64
        el=loops(0,i)[0]-loops(0,j)[0]
        F=el-shift(el,0)+(mag-shift(mag,0,2))/2
        yp=shift(F,0,8)-shift(word,0,4)
        ym=-shift(F,0,-10)-shift(word,0,-4)
        pi,mi=staples(k,i)
        pj,mj=staples(k,j)
        hp,hm=staples(k,0)
        w,h=pi+mi-pj-mj,pi+mi+pj+mj
        x=q[...,k,:]
        b=h/4
        p,z=dot(x,w),dot(x,b)
        tangent=(w-p[...,None]*x,b-z[...,None]*x)
        basis=[]
        for A,D,DD in ((np.ones_like(z),0,0),(z,1,0),(2*z*z-1,4*z,4)):
            lap=3*p*A+(5*p*z-2*dot(w,b))*D-p*(dot(b,b)-z*z)*DD
            grad=A[...,None]*tangent[0]+(p*D)[...,None]*tangent[1]
            basis.append([total(lap-beta*dot(grad,h)),total(-beta*dot(grad,hm)),
                          total(-beta*dot(grad,hp))])
        # Single-edge magnetic score on the selected colour of the first direction.
        # First sum each signed contribution over the whole chosen set of links.
        g=sum(staples(i,k))
        h=g+sum(staples(i,j))
        hp,hm=staples(i,0)
        x=q[...,i,:]
        p=dot(x,g)
        grad=g-p[...,None]*x
        mask=(coords[3-j]+coords[3-k])%2==0
        basis.append([total(mask*(3*p-beta*dot(grad,h))),total(mask*(-beta*dot(grad,hm))),
                      total(mask*(-beta*dot(grad,hp)))])
        all_six=h+hm+hp
        check=total(mask*(3*p+beta*(p*dot(x,all_six)-dot(g,all_six))))
        assert np.allclose(sum(basis[-1]),check,rtol=2e-12,atol=2e-12)
        a,m,p=np.asarray(basis).transpose(1,2,0)
        S=a+m+p
        zm,zp=a+2*m,a+2*p
        response=np.mean(yp[:,None]*zm+ym[:,None]*zp,axis=0)/2
        out.append(dict(R=response,C=sym(S,S),G=sym(zm,zp),noise=sym(p-m,p-m),
                        lag4=sym(zm,shift(zp,0,4)),lag8=sym(zm,shift(zp,0,8)),
                        lag16=sym(zm,shift(zp,0,16)),adjacent=sym(S,shift(S,0)),
                        norm=np.mean(yp*ym)))
    return {name:np.mean([d[name] for d in out],axis=0) for name in out[0]}


def original(d):
    return np.asarray([*d['R'][:3],*(d[key][i,j] for key in ('C','adjacent') for i,j in TRI),
                       d['norm']])


def compile_means(d,coeff,v,lower):
    """Linear in the data for prespecified coeff[3], v and a proved coupling-specific lower."""
    if len(coeff)!=3:
        raise ValueError("need three original spatial multipliers")
    return row(d['R'][:3],d['C'][:3,:3],d['lag4'][:3,:3],
               d['R'][3],d['G'][:3,3],d['C'][3,3],coeff,v,lower)


def bridge_means(d,coeff,v,theta,retention):
    """Signed lower for the full +/-4 bridge. Freeze all multipliers before testing.
    The baseline, the x residual and the noise use the SAME central wave.
    """
    if len(coeff)!=3 or not 0<theta<=1 or not 0<=retention<=1:
        raise ValueError("check trial dimension, Young parameter and retention")
    t=np.asarray(coeff)
    quad=lambda k:t@d[k][:3,:3]@t
    first=2*t@d['R'][:3]-quad('C')
    residual=2*v*(d['R'][3]-t@d['G'][:3,3])-v*v*d['C'][3,3]
    lost=quad('noise')-(3*quad('lag8')-quad('lag16'))/2
    return first+(1-theta)*retention*residual-(1/theta-1)*lost


def direct_means(d,coeff,v):
    """Full bridge on the enlarged four-score span, including the actual mixed cost."""
    if len(coeff)!=3:
        raise ValueError("need three original spatial multipliers")
    t=np.asarray([*coeff,v])
    return 2*t@d['R']-t@d['C']@t


def fixture(L):
    from .shear_r1_bridge import complex_raw
    rng=np.random.default_rng(617300+L)
    def units(shape):
        x=rng.normal(size=shape+(4,))
        return x/np.linalg.norm(x,axis=-1,keepdims=True)
    q=units((24,L,L,L,4))
    d=measure(q)
    g=units(q.shape[:-2])
    transformed=np.stack([mul(mul(g,q[...,mu,:]),conj(shift(g,mu))) for mu in range(4)],axis=-2)
    rev=q[(-np.arange(len(q)))%len(q)].copy()
    rev[...,0,:]=conj(shift(rev[...,0,:],0))
    def rel(x,y):
        return float(np.max(np.abs(x-y)/(1+np.abs(y))))
    def err(t):
        return max(rel(d[k],t[k]) for k in d)
    tests=dict(complex16=rel(original(d),complex_raw(q)),gauge=err(measure(transformed)),
               reflection=err(measure(rev)),split=rel(d['G']+d['noise'],d['C']))
    # Forward-only evaluation would lose a nonzero matrix on these static fields.
    assert max(tests.values())<2e-12 and np.linalg.norm(d['noise'])>1
    t=np.array([.5,-.25,.125])
    v=-.375
    first,energy=compile_means(d,t,v,.428381834200)
    assert abs(direct_means(d,t,v)-first-2*v*(d['R'][3]-t@d['C'][:3,3])+v*v*d['C'][3,3])<1e-11
    assert abs(bridge_means(d,t,v,1.,.503448592919)-first)<1e-11
    assert abs(bridge_means(d,t,v,.75,.503448592919)-first)>1e-6
    a,b=rng.normal(size=(2,20,3))
    assert abs(t@paired_cost(a,b)@t-np.mean((a@t)*(b@t)))<1e-12
    assert abs(first-(2*t@d['R'][:3]-t@d['C'][:3,:3]@t))<1e-11
    assert abs(first-energy)>1e-6 and abs(v*t@d['G'][:3,3])>1e-6
    return dict(static_shape=list(q.shape),relative_tolerance=2e-12,
                passed=list(tests),nonzero_noise=True,nonzero_signed_residual_cross=True,
                bridge_baseline=True,paired_full_cost=True)


if __name__=='__main__':
    print(json.dumps({'static_only':[fixture(L) for L in (4,6)]},indent=2))
