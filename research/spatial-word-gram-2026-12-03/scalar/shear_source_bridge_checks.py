"""Independent whole-field, conditional-mean and sharp projected-Gram checks."""
import argparse
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.special import ive

from .shear_color_fields import multiply
from .shear_source_bridge import CARD,CPP,LAGS,J,angular_lower
from . import shear_source_endpoints as ends
from .shear_word_gram import certificate, negative_direction, quadratic


def array_rows(u):
    volume=np.prod(u.shape[1:4])
    edge=u[...,3,:]
    axis=(0,3,2,1)
    conjugate=np.array([1.,-1.,-1.,-1.])
    dot=lambda a,b: np.sum(a*b,axis=-1)
    ahead=lambda a,j: np.roll(a,-1,axis=axis[j])
    spatial=(1,2,3)
    def words(z):
        first=np.zeros(z.shape[:-1]); second=first.copy()
        for d,sgn in ((1,1),(2,-1)):
            side=u[...,d,:]
            start=multiply(side,ahead(z,d))
            first+=sgn*dot(start,multiply(z,ahead(side,3)))
            second+=sgn*dot(multiply(start,ahead(ahead(z,d),3)),
                            multiply(z,multiply(ahead(z,3),ahead(ahead(side,3),3))))
        return np.stack([first.mean(axis=spatial),second.mean(axis=spatial)],axis=1)
    force=np.zeros_like(edge)
    for j in range(3):
        side=u[...,j,:]; top=ahead(side,3)
        forward=multiply(multiply(side,ahead(edge,j)),top*conjugate)
        backward=np.roll(multiply(multiply(side*conjugate,edge),top),1,axis=axis[j])
        force+=2.299188*(forward+backward)
    magnitude=np.linalg.norm(force,axis=-1)
    scale=np.divide(ive(2,magnitude),magnitude*ive(1,magnitude),
                    out=np.full_like(magnitude,.25),where=magnitude>0)
    mean=scale[...,None]*force
    observed=words(edge)
    grid=np.indices(u.shape[1:4])
    predicted=[]; residual=[]
    for c in (0,1):
        color=(grid[1]+grid[2])%2==c
        m=words(np.where(color[None,...,None],mean,edge))
        predicted.append(volume*m.T@m/len(m))
        delta=observed-m
        residual.append(volume*delta.T@delta/len(m))
    def et(j):
        return dot(multiply(u[...,0,:],ahead(u[...,j,:],0)),
                   multiply(u[...,j,:],ahead(u[...,0,:],j))).mean(axis=spatial)
    bond=et(1)-et(2)+(observed[:,0]+np.roll(observed[:,0],-1))/2
    F=bond-np.roll(bond,-1)
    cols=[]
    for blocks in (predicted,residual): cols+=np.mean(blocks,axis=0)[np.triu_indices(2)].tolist()
    for j in J:
        legs=(np.roll(F,-j)-np.roll(F,j+2))/2
        cols.extend(volume*np.mean(legs[:,None]*observed,axis=0))
    for j in LAGS: cols.append(-volume*np.mean(np.roll(F,2)*np.roll(F,-j)))
    return np.asarray(cols)


def endpoint_array(u):
    volume=np.prod(u.shape[1:4])
    axes=(0,3,2,1)
    ahead=lambda a,j:np.roll(a,-1,axis=axes[j])
    time_shift=lambda a,k:np.roll(a,-k,axis=0)
    dot=lambda a,b:np.sum(a*b,axis=-1)
    mean=lambda a:a.mean(axis=(1,2,3))
    edge=u[...,3,:]; time=u[...,0,:]
    centers=np.zeros((len(u),2)); product_word=np.zeros(len(u)); bond=np.zeros(len(u))
    for j,sign in ((1,1),(2,-1)):
        side=u[...,j,:]
        start=multiply(side,ahead(edge,j))
        face=dot(start,multiply(edge,ahead(side,3)))
        upper=ahead(face,3)
        rectangle=dot(multiply(start,ahead(ahead(edge,j),3)),
                      multiply(edge,multiply(ahead(edge,3),ahead(ahead(side,3),3))))
        centers+=sign*np.column_stack((mean(face),mean(rectangle)))
        product_word+=sign*mean(time_shift(upper,-1)*time_shift(rectangle,1)+
                                time_shift(upper,1)*time_shift(rectangle,-1))/4
        bond+=sign*mean(dot(multiply(time,ahead(side,0)),multiply(side,ahead(time,j))))
    m=centers[:,0]; bond+=(m+time_shift(m,1))/2
    source=bond-time_shift(bond,1)
    vals=[]
    for h in centers.T:
        for k in range(13):
            vals.append(np.mean((time_shift(h,2*k)+time_shift(h,-2*k))*product_word)/2)
    vals+=list(np.mean(centers**2,axis=0))
    vals+=[np.mean(product_word**2),np.mean(((time_shift(m,1)+time_shift(m,-1))/2)**2)]
    vals += [np.mean(m*(time_shift(source,j)-time_shift(source,-j-2)))/2 for j in ends.EJ]
    return volume*np.array(vals)


def fixture():
    buffers=[]
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'fixture'
        for source in (CPP,ends.CPP):
            subprocess.run(['g++','-O3','-std=c++17',source,'-o',exe],check=True)
            buffers.append(subprocess.check_output([exe,'--fixture']))
    shape=(32,4,4,4,4,4); length=int(np.prod(shape))*8
    assert buffers[0][:length]==buffers[1][:length]
    field=np.frombuffer(buffers[0][:length],dtype=np.float64).reshape(shape)
    errors=[]
    for make,buf,k in zip((array_rows,endpoint_array),buffers,(31,35)):
        ref=np.fromstring(buf[length:].decode(),sep=',')[2:]
        err=float(np.max(abs(make(field)-ref)))
        assert err<2e-12 and len(ref)==k
        errors.append(err)
    return {'native_scipy_whole_field_columns':[31,35],'max_absolute_differences':errors}


def series_remainder(x,v):
    term=Q(1,1 if v==1 else 4)
    for j in range(1,41): term*=x/(j*(j+v))
    ratio=x/(41*(41+v))
    return term*ratio/(1-ratio)


def exact():
    # Conditional expectation for every multilinear word, including a product
    # of two different active variables. We check it in three biased sign laws.
    product_checks=0
    for p,q in ((Q(1,3),Q(4,5)),(Q(2,7),Q(5,9)),(Q(1,2),Q(1,2))):
        for k in range(1,8):
            def word(x,y): return k*x+(2-k)*y+(2*k+1)*x*y
            mean=sum((p if x else 1-p)*(q if y else 1-q)*word(x,y)
                     for x,y in product((0,1),repeat=2))
            assert mean==word(p,q)
            product_checks+=1
    # Actual orthogonal partition, several exact words, arbitrary directions and budgets.
    pencil_checks=0
    for a,b,c,d in [(1,2,-1,1),(2,0,0,3),(0,1,0,-1),(1,-1,1,1)]:
        for x,y in ((1,2),(2,1),(-1,3),(1,0),(0,1)):
            for t1,t2 in ((1,0),(0,1),(1,1),(2,-1),(1,-3)):
                C=(a*t1+c*t2)**2; E=(b*t1+d*t2)**2
                Y=x*(a*t1+c*t2)+y*(b*t1+d*t2)
                for s in (Q(1,7),Q(1,3),Q(1,2),Q(6,7)):
                    assert Y*Y<= x*x*C/s+y*y*E/(1-s)
                    pencil_checks+=1
                if C+E:
                    assert angular_lower(abs(Y)/np.sqrt(x*x+y*y),E,C)<=x*x/(x*x+y*y)+2e-12
    # In an actual two-sign product, either word permits q=0 and their difference has q=1.
    assert angular_lower(.5,.25,.25)==0 and angular_lower(1.,0.,1.)==1.
    bank=json.loads((CARD/'sign-example.json').read_text())
    assert certificate(bank)['certified_lower']=='1'
    for i in (0,1):
        assert certificate({'norm_square':1,'cross':[bank['cross'][i]],'predicted_gram':[['1/4']],
                            'residual_gram':[['1/4']]})['zero_compatible']
    for a,b,c in product(range(-2,3), repeat=3):
        mat=[[Q(a),Q(b)],[Q(b),Q(c)]]
        v=negative_direction(mat)
        positive=a>=0 and c>=0 and a*c>=b*b
        assert (v is None)==positive and (positive or quadratic(mat,v)<0)
    # 13 distinct exact points settle the entire degree-12 inverse identity.
    for i in range(13):
        s=Q(i,12); x=2*s-1; u,v=Q(1),x
        for _ in range(1,12): u,v=v,2*x*v-u
        p=sum(Q(a,ends.DEN)*s**k for k,a in enumerate(ends.NUM))
        assert (1+s)*p==1-v/ends.DEN
    example=three_state_upper()
    beta=Q('2.299188'); limit=6*beta; x=limit*limit/4
    mean_error=limit*(series_remainder(x,2)+series_remainder(x,1)/4)
    assert mean_error<Q(1,10**26)
    # Each signed rectangle has at most two selected edges in a constituent loop.
    signed_error=2*(2*mean_error+mean_error**2)
    gram_error=216*signed_error*(8+signed_error)
    assert gram_error<Q(1,10**22)
    return {'conditional_word_checks':product_checks,'rational_pencil_inequalities':pencil_checks,
            'two_individual_lower_endpoints':[0,0],'joint_lower_endpoint':1,
            'exact_two_word_psd_or_negative_direction_tests':125,'rational_inverse_points':13,
            'reversible_three_state_upper':example,
            'conditional_mean_vector_analytic_error_less_than':'1e-26',
            'scaled_gram_analytic_truncation_error_less_than':'1e-22'}


def three_state_upper():
    # Enumerate the entire path law. The endpoint word is projected off all additive functions.
    p=np.array([[13,5,2],[5,10,5],[2,5,13]])/20
    phi=np.array([-1.,0.,1.]); psi=np.array([1.,-2.,1.])
    joint=p[:,:,None]*p[None,:,:]/3
    G=(np.outer(phi,psi)+np.outer(psi,phi))/2
    edge_law=joint.sum(axis=1)
    j=(edge_law*G).sum(axis=1)*3
    correction=np.linalg.solve(np.eye(3)+p@p,j)
    orth=G-correction[:,None]-correction[None,:]
    assert np.max(abs((edge_law*orth).sum(axis=1)))<1e-14
    d=np.sum(edge_law*G**2)
    def sq(y): return y@y/3
    def cross(y): return float(np.sum(joint*y[None,:,None]*orth[:,None,:]))
    numbers=[]
    for source in (phi,phi+psi/4):
        K=sq(phi); W=sq(source)
        s=abs(source@phi/3)/np.sqrt(W*K); a=abs(cross(phi))/np.sqrt(K*d)
        gain=ends.product_overlap(min(1.,s),a)**2
        A=(phi[:,None]+phi[None,:])/2
        b=np.sum(joint*source[None,:,None]*A[:,None,:])
        explained=b*b/(W*np.sum(edge_law*A*A))
        predict=(joint*source[None,:,None]).sum(axis=1)/edge_law
        truth=1-np.sum(edge_law*predict**2)/W
        assert truth<=1-explained-gain+1e-13
        assert gain<=cross(source)**2/(W*d)+1e-13
        numbers.append({'true_bridge_fraction':float(truth),'additive_lower':float(explained),
                        'extra_nonadditive_lower':float(gain)})
    # Odd phi spans the odd subspace; its eigenvalue is 11/20. Enumerate
    # the projection of G and the extra-explained floor again in exact rationals.
    trans=[[Q(x,20) for x in row] for row in ((13,5,2),(5,10,5),(2,5,13))]
    states=range(3); spin=(-1,0,1); even=(1,-2,1)
    mass=lambda l,m,r:trans[l][m]*trans[m][r]/3
    word=lambda l,r:Q(spin[l]*even[r]+spin[r]*even[l],2)
    right_j=3*sum(mass(2,m,r)*word(2,r) for m,r in product(states,repeat=2))
    factor=right_j/(1+Q(11,20)**2)
    cross_exact=sum(mass(l,m,r)*spin[m]*(word(l,r)-factor*(spin[l]+spin[r]))
                    for l,m,r in product(states,repeat=3))
    cost=sum(mass(l,m,r)*word(l,r)**2 for l,m,r in product(states,repeat=3))
    floor=cross_exact**2/(Q(2,3)*cost)
    assert floor>0 and abs(float(floor)-numbers[0]['extra_nonadditive_lower'])<1e-12
    numbers[0]['exact_extra_fraction']=str(floor)
    return numbers


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode',choices=('exact','fixture'))
    args=parser.parse_args()
    print(json.dumps(exact() if args.mode=='exact' else fixture(),indent=2))
