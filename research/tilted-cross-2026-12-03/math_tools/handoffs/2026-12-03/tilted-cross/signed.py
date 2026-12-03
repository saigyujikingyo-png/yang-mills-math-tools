"""Rebuild actual signs on the original 105-tail event and use the missing Hankel relation."""
from fractions import Fraction as Q
from pathlib import Path
import json
from math import ceil, floor
import numpy as np
from scipy.special import stdtrit

ROOT=Path(__file__).resolve().parent
UP=ROOT.parent/'tilted-spectrum'
S=10**14
FILES={p:json.loads((UP/(p+'.json')).read_text()) for p in ('gain-fit','gain-results','gain-direct')}
FIT=FILES['gain-fit']
REPS=FILES['gain-results']
OLD=FILES['gain-direct']
C=-stdtrit(39,.02/105)

def down(r,u=10**12):return (r*u)//1
def floorq(r,u=10**8):return Q(down(r,u),u)
def mag(t):return max(map(abs,t))

def chains(L,*,sample='hold'):
    raw=np.load(UP/f'{sample}{L}.npz',allow_pickle=False)['x']
    assert raw.shape==((40 if sample=='hold' else 24),56,5,5,4)
    # Work from spatial offsets and real character multiplicities, using an independent sum order.
    w=np.array([[round(np.cos(2*np.pi*j*i/L)*(2 if i not in (0,L//2) else 1))
                 if i<=L//2 else 0 for i in range(4)] for j in range(L//2+1)])
    assert np.max(abs(raw[:,:,3,0]-raw[:,:,4,0]))<2e-15
    G,P,F,R=(np.einsum('nmtij,kj->tnki',raw[:,:,1:].astype(np.longdouble),w)/56)
    def block(z):
        return np.moveaxis(np.array([[P,z],[z,G]]),(0,1),(-2,-1))
    B=block((F+R)/2)
    assert np.max(abs(np.einsum('k,nki->ni',np.array([1]+[2]*(L//2-1)+[1])/L,P)
                        -raw[:,:,2,:,0].mean(1)))<1e-14
    return B

def table(L,k,arr):
    H=np.array(FIT[str(L)][k],dtype='int64')
    b=H.reshape(4,2,2).astype(np.longdouble)/100000
    # Each mixed moment carries the SUM of the two temporal powers.
    G=sum(b[:,i]@arr[:,i+j]@b[:,j].T for i in (0,1) for j in (0,1))
    avg=G.mean(0)
    se=np.sqrt(np.sum((G-avg)**2,axis=0)/1560)
    bet,N,period={4:(Q(43,100),224,8),6:(Q(27,100),132,6)}[L]
    size=[int(sum(map(abs,row))) for row in H]
    pad=lambda i,j:ceil(S*2*L*bet**((N-2)//period)*Q(size[i]*size[j],10**10))+100
    def endpoint(i,j):
        return floor((avg[i,j]-C*se[i,j])*S)-pad(i,j),ceil((avg[i,j]+C*se[i,j])*S)+pad(i,j)
    raw=[endpoint(i,j) for i,j in [(0,1),(0,2),(1,2),(0,3),(1,3)]]
    original=REPS[str(L)][k]
    aa,rr,cc,dd,ee,ff,gg,uu,vv,hh=original['ends']
    check=[endpoint(0,0)[0],endpoint(1,1)[0],*map(mag,raw),endpoint(2,2)[1],endpoint(3,3)[1],endpoint(2,3)[0]]
    assert max(abs(v-y) for v,y in zip(check,original['ends']))<=2
    # The exact saved absolute caps remain in force. Give the recalculated other side two units.
    intervals=[(max(-cap,x-2),min(cap,y+2)) for (x,y),cap in zip(raw,[cc,dd,ee,ff,gg])]
    assert all(low<high for low,high in intervals)
    # Only the old second-coordinate intervals use positive and negative branches.
    assert all(intervals[i][0]<0<intervals[i][1] for i in (2,4))
    a,r,c,d,e,f,g,u,v,h=map(Q,original['ends'])
    rho,s,t,al,la=[Q(int(y),10**5) for y in (-H[1,0],H[2,0],H[2,2],H[3,0],H[3,2])]
    assert t<0
    F=al-rho*(s-la+t*rho)
    J=s-la+2*t*rho
    # r' = r_true - c_true^2 / a_true. e' = e_true - c_true d_true / a_true.
    # e' - t r' = -F a_true + J c_true - rho d_true + f_true
    #              - c_true d_true/a_true + t c_true^2/a_true.
    assert F<0
    relation=G[:,1,2]-t.numerator/t.denominator*G[:,1,1]
    relation+=float(F)*G[:,0,0]-float(J)*G[:,0,1]+float(rho)*G[:,0,2]-G[:,0,3]
    assert np.max(abs(relation))<5e-16
    r0=r-c*c/a
    assert r0>0
    eps=intervals[2][1]+c*d/a
    em=-intervals[2][0]+c*d/a
    gp=intervals[4][1]+c*f/a
    gm=-intervals[4][0]+c*f/a
    z=-F*a-abs(J)*c-rho*d-f-c*(d-t*c)/a
    kminus=em/r0
    if z>0:kminus=min(kminus,-t*em/(z+em))
    pos=eps*gp/r0
    neg=kminus*gm
    fee0=(r*d*f+c*(d*g+e*f)+a*e*g)/(a*r-c*c)
    fee=min(fee0,d*f/a+max(pos,neg))
    old=h-ceil(fee0)
    assert ceil(fee0)==original['cost'] and old>0
    assert old**2*10**10//(u*v)==original['gain10']
    tx=d*d/a+max(eps*eps/r0,kminus*em)
    ty=f*f/a+max(gp,gm)**2/r0
    assert 0<tx<u and 0<ty<v and 0<fee<h
    # For the unreflected single-slice trial g+(s+t*rho)p we need its FULL time-zero cost.
    # r_true = (e_true+rho*d_true-f_true+F*a_true-J*c_true)/t.
    # The y-difference gives E p^2 <= 1/2. Nonzero normal frequencies admit tighter bounds.
    a_cap={4:[Q(2),Q(1,2),Q(1,2)],6:[Q(3),Q(577351,10**6),Q(1,2),Q(1,2)]}[L][k]*S
    assert Q(577351,10**6)**2>Q(1,3)
    W0=u+(-t)*(intervals[2][1]+rho*d+f+abs(J)*c)
    wall_cost=W0+t*F*a_cap
    delta=Q(5,4)-s-t*rho
    site_const=W0+2*abs(delta)*(d-t*c)
    site_coeff=t*F+delta**2
    assert wall_cost>0
    return dict(L=L,k=k,a=a,r=r,c=c,d=d,e=e,f=f,g=g,u=u,v=v,h=h,fee=fee,tx=tx,
                old=old,alpha=s+t*rho,signed=intervals,z=z,qpos=pos,qneg=neg,
                wall=wall_cost,ty=ty,coefficients=[rho,s,t,al,la],
                site_const=site_const,site_coeff=site_coeff)

def guaranteed(t,b,paired=True):
    # alpha=b and correction z on top of the TRUE old optimum. Same fee also reduces the denominator.
    h,u,v,w,K=[t[k] for k in ('h','u','v','fee','tx')]
    base=(2*b*(h-w)-b*b*u)/v
    if not paired or base<=0:return base
    alt=(2*b*(h-w)-b*b*u)/(v-w*w/K)
    if b*K>=alt*w:return alt
    return base

def summary():
    rows=[table(L,k,a) for L in (4,6) for k,a in enumerate(chains(L).transpose(1,0,2,3,4))]
    def mean(L,tbl,fun):
        return sum((1 if j['k'] in (0,L//2) else 2)*fun(j) for j in tbl if j['L']==L)/L
    checks={}
    output=[]
    for j in rows:
        v,u,h,m=[j[k] for k in ('v','u','h','old')]
        out={k:j[k] for k in ('L','k','signed')}
        for key in ('z','qpos','qneg','fee','tx','wall'):
            out[key+'_ceil']=ceil(j[key])
        out.update(m_floor=floor(h-j['fee']),m_old=int(m),correction=str(j['alpha']),
                   paired12=down(guaranteed(j,(h-j['fee'])/u)),
                   gaussian_wall12=down((h-j['fee'])**2/(2*j['wall']*v)))
        output.append(out)
    for tag,pool in [('full',rows),('without_pi',[q for q in rows if 2*q['k']!=q['L']])]:
        b=floorq(min(j['old']/j['u'] for j in pool))
        prev=min(down((2*b*j['old']-b*b*j['u'])/j['v']) for j in pool)
        assert str(b)==OLD[tag]['alpha'] and prev==OLD[tag]['uniform12']
        bn=floorq(min((j['h']-j['fee'])/j['u'] for j in pool))
        checks[tag]=dict(old=str(b),old12=prev,new=str(bn),
                         simple12=min(down(guaranteed(j,bn,False)) for j in pool),
                         joint12=min(down(guaranteed(j,bn)) for j in pool))
    site=[]
    for L in (4,6):
        avg=lambda f:mean(L,rows,f)
        v=avg(lambda j:j['v'])
        avg_u=avg(lambda j:j['u'])
        avg_h=avg(lambda j:j['h'])
        avg_m=avg(lambda j:j['h']-j['fee'])
        fees=avg(lambda j:j['fee'])
        tx=avg(lambda j:j['tx'])
        seq=[j['site_coeff'] for j in rows if j['L']==L]
        assert seq==sorted(seq) and min(seq)>0
        beta=Q('2.299188')
        mu=1-3/(2*beta)
        # Coarse four-dimensional mean and conditional one-link second moment.
        point_cap=(1-3*(1-3/(12*beta))/(6*beta)-mu*mu)/2
        site_q=avg(lambda j:j['site_const'])+avg(lambda j:j['site_coeff'])*S*point_cap
        site.append(dict(L=L,h=avg_h,u=avg_u,fee=fees,tx=tx,v=v,old=avg(lambda j:j['old']),
                         site_q=site_q))
        gauss=avg(lambda j:(j['h']-j['fee'])**2/(2*j['wall']))/v
        # x=1 and reflection about x=0. Mean over two directions, no auxiliary variables.
        ordinary=sum(({4:Q(1),6:Q(3,4)}[L])*(j['h']-j['fee'])**2/j['wall'] for j in rows
                     if j['L']==L and 0<2*j['k']<L)/(L*v)
        checks['wall'+str(L)]=dict(y_half12=down(gauss),x_mean12=down(ordinary),
                 y_one12=down(avg_m**2/(2*site_q*v)),site_q_upper=ceil(site_q),
                 site_cross_lower=floor(avg_m),site_v_upper=ceil(v))
    b=floorq(min(j['old']/j['u'] for j in site))
    previous=min(down((2*b*j['old']-b*b*j['u'])/j['v']) for j in site)
    assert previous==OLD['site_filtered']['floor12'] and str(b)==OLD['site_filtered']['alpha']
    b0=Q(2299188,10**6)
    C=(b0+2+1/b0)/8
    bq=floorq(min(j['old'] for j in site)/(S*C**2),10**10)
    assert str(bq)==OLD['site']['alpha'] and min(down((2*bq*j['old']-bq**2*S*C**2)/j['v']) for j in site)==OLD['site']['floor12']
    bn=floorq(min((j['h']-j['fee'])/j['u'] for j in site))
    alpha=floorq(min((j['h']-j['fee'])/j['site_q'] for j in site))
    checks['site']=dict(old=str(b),old12=previous,raw_old=str(bq),new=str(bn),
                        joint12=min(down(guaranteed(j,bn)) for j in site),
                        raw_new=str(alpha),
                        raw12=min(down(guaranteed(dict(j,u=j['site_q']),alpha)) for j in site))
    return dict(units=S,retained_tails=105,rows=output,checks=checks)

if __name__=='__main__':print(json.dumps(summary(),indent=2))
