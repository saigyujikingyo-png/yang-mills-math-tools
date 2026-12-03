"""Half-space certificates using only the published simultaneous integer endpoints."""
from fractions import Fraction as Q
from pathlib import Path
import json
here=Path(__file__).resolve().parent
src=here.parent/'tilted-spectrum'
def read(L,k):
    S=str(L)
    ends=json.loads((src/'gain-results.json').read_text())[S][k]['ends']
    M=json.loads((src/'gain-fit.json').read_text())[S][k]
    return ends,[[Q(v,100000) for v in row] for row in M]
def get(x,scale=10**12):return int((scale*x)//1)
def lin(T,P):return P[0]+P[1]*T
def sharp(J,U,D,t):
    # Check all T>=t, including the possible interior minimum.
    h,j=lin(t,J),J[1]
    c,d=lin(t,U),U[1]
    e,f=lin(t,D),D[1]
    assert min(h,j,c,d,e,f)>0
    v=[(h**2/(2*c*e),Q())]
    A=2*j*c*e-h*(d*e+c*f)
    B=j*(d*e+c*f)-2*h*d*f
    if B>0 and A<0:
        r=-A/B
        v.append(((h+j*r)**2/(2*(c+d*r)*(e+f*r)),r))
    v.append((j**2/(2*d*f),Q(-1)))
    k,r=min(v)
    # Check positivity of J^2-2 k U D on the half-line independently.
    b0=h**2-2*k*c*e
    b1=2*h*j-2*k*(d*e+c*f)
    b2=j**2-2*k*d*f
    assert min(b0,b2)>=0 and (b1>=0 or b1**2<=4*b0*b2)
    return k,r
def mode(L,k):
    ends,M=read(L,k)
    a,r,c,d,e,f,g,U,V,H=map(Q,ends)
    s=-M[1][0];l=-M[2][2];b=Q(5,4)-M[3][2]
    alpha=M[2][0]-Q(5,4)-l*s
    delta=M[3][0]-s*b
    assert M==[[1,0,0,0],[-s,0,1,0],[alpha+Q(5,4)+l*s,1,-l,0],
               [delta+s*b,0,Q(5,4)-b,1]]
    h=s*alpha-delta; j=s*l-alpha-b
    assert min(s,l,b,h)>0
    t=r-c*c/a
    E=e+c*d/a;G=g+c*f/a
    assert t>0
    J=(H-d*f/a-b*E-l*G,l*b)
    Qcost=(U+2*l*E,l*l)
    Rcost=(V+2*b*G,b*b)
    # The same Gram identity controls the denominator of the unaltered Pq.
    amin=(s*d+e+f+abs(j)*c+l*c*c/a)/h
    D=(V+2*abs(delta)*(f+b*c)+2*b*g+b*b*c*c/a+delta**2*amin,
       b*b+delta**2*l/h)
    whole,t1=sharp(J,Qcost,D,t)
    part,t2=sharp(J,Qcost,Rcost,t)
    assert 0<whole<=part<Q(1,2)
    # Use exactly the same projected residual target (1-Pi_{p,Pp})Pq.
    fee=(r*d*f+c*(d*g+e*f)+a*e*g)/(a*r-c*c)
    tmax=(h*L*10**14+abs(j)*c+f+e+s*d)/l
    rem=(H-fee)**2/(2*lin(tmax,Qcost)*V)
    assert H>fee and tmax>=t and 0<rem<Q(1,2)
    return dict(L=L,k=k,zero=(k==0),pi=(2*k==L),
        t_min_e14=get(t,1),J_min_e14=get(lin(t,J),1),absolute_e12=get(whole),
        p_residual_e12=get(part),p_Pp_residual_e12=get(rem),
        tangent_at_floor=[t1==0,t2==0],constants=[str(x) for x in (s,l,b,alpha,delta,h,j)])
if __name__=='__main__':
    z=[mode(L,k) for L in (4,6) for k in range(1,L//2+1)]
    print(json.dumps(dict(modes=z,site_min=min(x['absolute_e12'] for x in z if not x['pi']),
            link_min=min(x['absolute_e12'] for x in z),
            full_old=min(x['p_Pp_residual_e12'] for x in z)),indent=2))
