"""Independent cross checks on true positive transfer matrices and the corrected filters."""
import json
from pathlib import Path
from itertools import product
import numpy as np
from wall import read
P=Path(__file__).resolve().parent
def check():
    g=json.loads((P/'gain_audit.json').read_text())
    from fractions import Fraction as Q
    filters=np.array([[float(Q(x)) for x in u] for u in g['old_spatial_radius_two']])
    f=float(Q(g['common_fixed']))
    rng=np.random.default_rng(517713)
    worst=0;count=0;steps=0
    for L in (4,6):
        for k in range(L//2+1):
            _,X=read(L,k);T=np.array(X,dtype=float)
            s=-T[1,0];l=-T[2,2];b=1.25-T[3,2]
            al=T[2,0]-1.25-l*s;de=T[3,0]-b*s
            if L==6 and k<3:
                ang=k*np.pi/3
                s0,s1=filters@np.array([1,2*np.cos(ang),2*np.cos(2*ang)])
                np.testing.assert_allclose(T[3]-f*T[2],[-s0-1.25*f,-f,1.25-s1,1],atol=1e-14)
            for _ in range(160):
                A=rng.normal(size=(6,6))
                U,_=np.linalg.qr(A)
                B=(U*rng.uniform(0,.9,6))@U.T
                p,q=rng.normal(size=(2,6))
                g=q-1.25*p
                Y=T@np.stack((p,g,B@p,B@g))
                C=Y@Y.T
                a,c,x,y=C[0]
                _,r,e,j=C[1]
                _,_,u,h=C[2]
                v=C[3,3]
                alg=s*x+e+(de-s*al)*a+(s*l-al-b)*c+l*r
                Qv=np.eye(6)-np.outer(p,p)/a
                t=r-c*c/a
                xp=e-c*x/a;yp=j-c*y/a
                ex=Qv@q;ey=Qv@B@q
                ref=[y,ex@ey,ex@ex,ey@ey,q@(B@B)@q]
                paired=[alg,h-x*y/a+b*xp+l*yp+l*b*t,u-x*x/a+2*l*xp+l*l*t,
                        v-y*y/a+2*b*yp+b*b*t,v+de*de*a+b*b*r-2*de*y+2*b*j-2*de*b*c]
                err=max(abs(i-j)/(1+abs(i)) for i,j in zip(ref,paired))
                worst=max(worst,err)
                assert err<1e-11
                count+=1
    # For the independence of the boundary hidden variable construction,
    # integrate out a common local Haar pair algebraically in quaternion coordinates.
    def mul(x,y):
        return np.r_[x[0]*y[0]-x[1:]@y[1:],x[0]*y[1:]+y[0]*x[1:]+np.cross(x[1:],y[1:])]
    def inv(x):return x*np.array([1,-1,-1,-1])
    def left(a,b,x):return mul(mul(a,x),inv(b))
    for _ in range(320):
        Qr=rng.normal(size=(6,4))
        a,b,c,d,u,v=Qr/np.linalg.norm(Qr,axis=1)[:,None]
        err=abs(left(a,b,u)@left(c,d,v)-u@left(mul(inv(a),c),mul(inv(b),d),v))
        assert err<2e-14
        steps+=1
    return dict(non_diagonal_transfers=count,identities_per_transfer=5,error_below='1e-11',
                haar_frame_equalities=steps,error_frame_below='2e-14',fixed_stencils=3)
if __name__=='__main__':print(json.dumps(check(),indent=2))
