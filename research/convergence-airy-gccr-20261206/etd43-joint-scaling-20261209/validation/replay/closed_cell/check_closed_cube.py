#!/usr/bin/env python3
"""Original cube identities and continuous Wilson orientation diagnostics.

No Gibbs simulation, interval certificate, or spectral acceptance is performed.
The integration diagnostic uses a fixed Sobol rule with Gaussian importance
coordinates for the exact three-face Wilson marginal, including Haar factors.
"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
import scipy
from scipy.special import ive, ndtri, eval_chebyu
from scipy.stats import qmc
import mpmath as mp

HERE = Path(__file__).resolve().parent

def mul(a, b):
    return np.concatenate(((a[..., :1]*b[..., :1]-np.sum(a[..., 1:]*b[..., 1:], axis=-1, keepdims=True)),
                           a[..., :1]*b[..., 1:]+b[..., :1]*a[..., 1:]+np.cross(a[..., 1:], b[..., 1:])), axis=-1)

def inv(a):
    return a*np.array([1., -1., -1., -1.])

def prod(*xs):
    z=xs[0]
    for x in xs[1:]:
        z=mul(z,x)
    return z

def expq(v):
    r=np.linalg.norm(v,axis=-1)
    return np.concatenate((np.cos(r)[...,None],np.sinc(r/np.pi)[...,None]*v),axis=-1)

def char_series(u, coeff):
    # Clenshaw for sum coeff[n] U_n(u), with full double-spin characters.
    b1=np.zeros_like(u); b2=np.zeros_like(u)
    for a in coeff[::-1]:
        b0=a+2*u*b1-b2
        b2,b1=b1,b0
    return b1

def coefficients(beta):
    R=int(np.ceil(14*np.sqrt(beta)+40))
    n=np.arange(R+1)
    c=ive(n+1,beta)/ive(1,beta)
    return n,c

def geometry_check():
    rng=np.random.default_rng(431271)
    import itertools
    vertices=list(itertools.product(range(2),repeat=3))
    edges=[(v,axis) for v in vertices for axis in range(3) if v[axis]==0]
    raw=rng.normal(size=(1200,12,4)); raw/=np.linalg.norm(raw,axis=-1,keepdims=True)
    U={edge:raw[:,k] for k,edge in enumerate(edges)}
    tree=[edge for edge in edges if edge[1]==0 or (edge[1]==1 and edge[0][0]==0)
          or (edge[1]==2 and edge[0][0]==edge[0][1]==0)]
    H={(0,0,0):np.tile(np.array([1.,0.,0.,0.]),(1200,1))}
    while len(H)<8:
        for v,axis in tree:
            y=list(v); y[axis]+=1; y=tuple(y)
            if v in H and y not in H:
                H[y]=mul(H[v],U[(v,axis)])
    Ug={}
    for v,axis in edges:
        y=list(v); y[axis]+=1; y=tuple(y)
        Ug[(v,axis)]=prod(H[v],U[(v,axis)],inv(H[y]))
    a=Ug[((1,0,0),1)]; b=Ug[((1,0,1),1)]; c=Ug[((0,1,0),2)]
    d=Ug[((1,0,0),2)]; e=Ug[((1,1,0),2)]
    face_errors=[]
    def face(V,v,i,j):
        vi=list(v); vi[i]+=1; vi=tuple(vi)
        vj=list(v); vj[j]+=1; vj=tuple(vj)
        return prod(V[(v,i)],V[(vi,j)],inv(V[(vj,i)]),inv(V[(v,j)]))
    labels=[((0,0,0),0,1,a),((0,0,1),0,1,b),((0,0,0),0,2,d),
            ((0,1,0),0,2,mul(e,inv(c))),((0,0,0),1,2,c),
            ((1,0,0),1,2,prod(a,e,inv(b),inv(d)))]
    for v,i,j,value in labels:
        face_errors.append(np.max(np.abs(face(U,v,i,j)[:,0]-value[:,0])))
    full_face_error=float(max(face_errors))
    A,B,C,D,E=a,mul(e,inv(c)),c,inv(b),inv(d)
    original=prod(a,e,inv(b),inv(d))
    reconstructed=prod(A,B,C,D,E)
    cube_error=float(np.max(np.abs(original-reconstructed)))
    abc=prod(A,B,C)
    cba=prod(C,B,A)
    chi=np.einsum('ij,ij->i',np.cross(A[:,1:],B[:,1:]),C[:,1:])
    base=A[:,0]*B[:,0]*C[:,0]-C[:,0]*np.sum(A[:,1:]*B[:,1:],axis=1)-B[:,0]*np.sum(A[:,1:]*C[:,1:],axis=1)-A[:,0]*np.sum(B[:,1:]*C[:,1:],axis=1)
    formula_error=float(max(np.max(np.abs(abc[:,0]-(base-chi))),np.max(np.abs(cba[:,0]-(base+chi)))))
    gauge=rng.normal(size=(1200,4)); gauge/=np.linalg.norm(gauge,axis=1,keepdims=True)
    AA,BB,CC=(prod(gauge,z,inv(gauge)) for z in (A,B,C))
    chi2=np.einsum('ij,ij->i',np.cross(AA[:,1:],BB[:,1:]),CC[:,1:])
    gauge_error=float(np.max(np.abs(chi-chi2)))
    assert max(cube_error,formula_error,gauge_error,full_face_error)<2e-14
    # Fundamental representation exact integer generator contraction.
    # Use real quaternion left multipliers, fixing the orientation exactly.
    L=[]
    basis=np.eye(4)
    for i in range(3):
        L.append(np.stack([mul(basis[i+1],basis[j]) for j in range(4)],axis=1).astype(int))
    contraction=np.zeros((4,4),dtype=int)
    for perm in itertools.permutations(range(3)):
        sign=round(np.linalg.det(np.eye(3)[list(perm)]))
        contraction+=sign*(L[perm[0]]@L[perm[1]]@L[perm[2]])
    assert np.array_equal(contraction,-6*np.eye(4,dtype=int))
    return {'original_cube_configurations':1200,'original_link_count':12,
            'original_face_count':6,'max_full_local_gauge_face_error':full_face_error,
            'max_cube_word_error':cube_error,
            'max_orientation_formula_error':formula_error,'max_gauge_invariance_error':gauge_error,
            'exact_real_quaternion_generator_contraction':contraction.tolist()}

def bulk_diagnostic(beta,power=16):
    n,c=coefficients(beta)
    coeff=(n+1)*c**3
    Z=float(np.sum((n+1)**2*c**6))
    exact_chi=float(-2/float(beta)**3*np.sum((n+1)**2*n*(n+2)*c**6)/Z)
    # Cold limiting covariance for the three retained face vectors.
    Sigma=np.eye(3)-np.ones((3,3))/6
    L=np.linalg.cholesky(Sigma)
    # Deterministic scrambled Sobol points. Sampling here is only an
    # integration rule, not a claim of draws from the interacting Wilson law.
    raw=qmc.Sobol(9,scramble=True,seed=43001).random_base2(power)
    z=ndtri(raw).reshape(-1,3,3)
    x=np.einsum('ab,nbc->nac',L,z)
    scaled=x/np.sqrt(beta)
    qs=expq(scaled)
    A,B,C=qs[:,0],qs[:,1],qs[:,2]
    abcp=prod(A,B,C)[:,0]
    abcm=prod(C,B,A)[:,0]
    hp=char_series(np.clip(abcp,-1,1),coeff)
    hm=char_series(np.clip(abcm,-1,1),coeff)
    assert min(np.min(hp),np.min(hm))>0
    hav=(hp+hm)/2
    xi=(hp-hm)/(hp+hm)
    theta=np.linalg.norm(scaled,axis=2)
    support=np.all(theta<np.pi,axis=1)
    # p_beta(exp(x/sqrt beta)) * Haar Jacobian, in Lebesgue dx.
    logF=beta+np.log(2*ive(1,beta)/beta)
    logrho=np.sum(beta*qs[:,:,0]-logF+2*np.log(np.sinc(theta/np.pi))
                  -1.5*np.log(beta)-np.log(2*np.pi*np.pi),axis=1)
    logcold=-4.5*np.log(2*np.pi)-1.5*np.linalg.slogdet(Sigma)[1]-.5*np.sum(z*z,axis=(1,2))
    w=np.where(support,np.exp(logrho-logcold)*hav/Z,0)
    normalizer=float(np.mean(w))
    chi=np.einsum('ij,ij->i',np.cross(A[:,1:],B[:,1:]),C[:,1:])
    actual_chi=float(np.mean(w*xi*chi)) # odd quantity, antithetic exact pairing
    e2=float(np.mean(w*xi*xi))
    tv=float(.5*np.mean(w*np.abs(xi)))
    # Actual vs its orientation symmetrization.
    aff=float(np.mean(w*(np.sqrt(1+xi)+np.sqrt(1-xi))/2))
    kl=float(np.mean(w*((1+xi)*np.log1p(xi)+(1-xi)*np.log1p(-xi))/2))
    ward_relative_error=abs(actual_chi-exact_chi)/abs(exact_chi)
    assert abs(normalizer-1)<.012
    assert ward_relative_error<.025
    return {'beta':beta,'sobol_points':2**power,'character_cutoff':int(n[-1]),
            'character_tail_last_term':float(abs(coeff[-1])*(n[-1]+1)),
            'normalization_check':normalizer,'exact_Ward_chi':exact_chi,
            'quadrature_chi':actual_chi,'Ward_relative_error':ward_relative_error,
            'beta_times_orientation_bias_second_moment':beta*e2,
            'sqrt_beta_times_total_variation':np.sqrt(beta)*tv,
            'beta_times_relative_entropy':beta*kl,
            # Normalize the integration rule to remove its common mass defect.
            'beta_times_Hellinger_affinity_deficit':beta*(1-aff/normalizer),
            'beta_squared_times_chi_mean':beta*beta*actual_chi}

def endpoint_diagnostic(beta):
    mp.mp.dps=65
    b=mp.mpf(beta)
    def f0(z):
        return 2*mp.besseli(1,z)/z if z else mp.mpf(1)
    # Common normalizer cancels in the endpoint ratio. Subtract each
    # maximized exponent before quadrature to avoid scale under/overflow.
    def integrand(a,sign,shift):
        r=mp.sqrt(2+sign*2*a)
        return 2/mp.pi*mp.sqrt(1-a*a)*mp.exp(b*a-shift)*f0(b*r)
    plus=mp.quad(lambda a:integrand(a,1,3*b),[-1,0,mp.mpf('.75'),mp.mpf('.95'),1])
    minus=mp.quad(lambda a:integrand(a,-1,mp.mpf('1.5')*b),[-1,0,mp.mpf('.5'),mp.mpf('.75'),1])
    ratio=minus/plus*mp.exp(-mp.mpf('1.5')*b)
    variance=4*ratio/(1+ratio)**2
    scaled=ratio/(9*b*mp.exp(-mp.mpf('1.5')*b))
    return {'beta':beta,'endpoint_ratio':mp.nstr(ratio,35),
            'endpoint_conditional_variance':mp.nstr(variance,35),
            'ratio_to_9beta_exp_minus_3beta_over_2':mp.nstr(scaled,30)}

def main():
    result={'scope':'Continuous six-face cube magnetic Wilson law, no kinetic spectrum or target4D Gibbs claim',
            'versions':{'numpy':np.__version__,'scipy':scipy.__version__,'mpmath':mp.__version__},
            'geometry':geometry_check(),
            'bulk':[bulk_diagnostic(b) for b in [16,64,256,1024]],
            'endpoint':[endpoint_diagnostic(b) for b in [4,16,64,256]],
            'analytic_limits':{'beta_E_xi_squared':'1/3','sqrt_beta_TV':'1/(3 sqrt(pi))',
                               'beta_KL':'1/6','beta_affinity_deficit':'1/24',
                               'beta_squared_E_chi':'-1','endpoint_ratio':'9 beta exp(-3 beta/2)'},
            'status':'PASS; floating integration diagnostics, exact finite generator identity'}
    text=json.dumps(result,indent=2,sort_keys=True)+'\n'
    (HERE/'RESULTS.json').write_text(text)
    print(text,end='')

if __name__=='__main__':
    main()
