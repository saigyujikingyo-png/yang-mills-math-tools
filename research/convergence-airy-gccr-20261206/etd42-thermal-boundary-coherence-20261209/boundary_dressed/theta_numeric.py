#!/usr/bin/env python3
"""Actual continuous SU(2) adjacent-square Wilson theta transfer.

Three paths have lengths 3,3,1. All magnetic faces, Haar integrals and
simultaneous Gauss singlets are retained. Floating diagnostics, not intervals.
"""
import argparse, json, math, pathlib
import numpy as np
from scipy import special, linalg
from scipy.sparse.linalg import LinearOperator, eigsh

def radial(n,j,x):
    logI=(-2*j*math.log(2)+special.gammaln(n+j+2)-special.gammaln(n-j+1)
          -math.log(n+1)-2*special.gammaln(j+1))
    return np.exp(-logI/2)*np.power(np.maximum(0.,1-x*x),j/2)*special.eval_gegenbauer(n-j,j+1,x)

class Theta:
  def __init__(self,beta,R,extra=0):
    self.beta,self.R=beta,R
    self.ids=-np.ones((R+1,R+1,R+1),dtype=int)
    self.jblocks=[]; self.labels=[]; start=0
    for j in range(R+1):
      d=R-j+1; ii=np.arange(start,start+d*d).reshape(d,d)
      self.jblocks.append(ii);start+=d*d
      for n in range(j,R+1):
        for m in range(j,R+1):
          self.ids[n,m,j]=ii[n-j,m-j];self.labels.append((n,m,j))
    self.N=start;self.labels=np.array(self.labels)
    self.c=special.ive(np.arange(2*R+2)+1,beta)/special.ive(1,beta)
    self.Kgroups=[];self.casimir_max_error=0.
    for d in range(1,R+2):
      pairs=[(n,m) for n in range(R+1) for m in range(R+1) if min(n,m)+1==d]
      matrices=[];indices=[]
      for n,m in pairs:
        js=np.arange(d,dtype=float);ks=np.arange(1,d,dtype=float)
        diag=n*(n+2)+m*(m+2)-2*js*(js+1)
        off=-2*ks*np.sqrt(((n+1)**2-ks*ks)*((m+1)**2-ks*ks)/((2*ks-1)*(2*ks+1)))
        lam,U=linalg.eigh_tridiagonal(diag,off,check_finite=False)
        ls=np.arange(abs(n-m),n+m+1,2)
        self.casimir_max_error=max(self.casimir_max_error,float(np.max(np.abs(lam-ls*(ls+2)))))
        kv=np.sqrt(self.c[n]**3*self.c[m]**3*self.c[ls])
        matrices.append((U*kv)@U.T);indices.append(self.ids[n,m,:d])
      self.Kgroups.append((np.array(indices),np.array(matrices)))
    Q=R+int(math.ceil(1.5*beta))+32+extra
    self.Q=Q;self.B=[];self.Bfactors=[];self.radial_gram_error=0.
    for j in range(R+1):
      x,w=special.roots_gegenbauer(Q,j+1)
      ns=np.arange(j,R+1)
      logI=(-2*j*math.log(2)+special.gammaln(ns+j+2)-special.gammaln(ns-j+1)
            -np.log(ns+1)-2*special.gammaln(j+1))
      P=np.stack([special.eval_gegenbauer(n-j,j+1,x)*np.exp(-z/2) for n,z in zip(ns,logI)],axis=1)
      wt=(2/math.pi)*w
      gram=(P.T*wt)@P
      self.radial_gram_error=max(self.radial_gram_error,float(np.max(np.abs(gram-np.eye(len(ns))))))
      BB=(P.T*(wt*np.exp(beta*(x-1))))@P
      self.B.append((BB+BB.T)/2)
      self.Bfactors.append((np.sqrt(wt)*np.exp(beta*(x-1)/2))[:,None]*P)
    degree=2*Q-1-2*R
    self.quad_bound=4*math.exp((degree+1)*math.log(beta)-special.gammaln(degree+2))
    self.spin_tail=self.c[R+1]**3
    self.G=LinearOperator((self.N,self.N),matvec=self.apply_G,dtype=np.float64)

  def apply_Ksqrt(self,v):
    out=np.empty_like(v)
    for ids,KK in self.Kgroups:
      out[ids]=np.einsum('aij,aj->ai',KK,v[ids],optimize=True)
    return out

  def apply_B(self,v):
    out=np.empty_like(v)
    for ids,B in zip(self.jblocks,self.B):out[ids]=(B@v[ids])@B.T
    return out

  def apply_G(self,v):return self.apply_Ksqrt(self.apply_B(self.apply_Ksqrt(v)))

  def log_gaussian_trial(self,diag,cross,Qextra=0):
    Q=self.Q+Qextra
    x,w=special.roots_gegenbauer(Q,1);w*=2/math.pi
    a=np.arccos(x)
    tt=-self.beta*cross*np.outer(a,a)
    base=-self.beta*diag/2*(a[:,None]**2+a[None,:]**2)
    coeff=np.zeros(self.N)
    for j,ids in enumerate(self.jblocks):
      if cross==0:
        if j:continue
        I=np.ones_like(tt)
      else:
        sign=np.where(tt<0,(-1)**j,1)
        abs_t=np.abs(tt)
        I=sign*np.sqrt(math.pi/(2*abs_t))*special.ive(j+.5,abs_t)
      integ=np.exp(base+np.abs(tt))*I if cross else np.exp(base)*I
      P=np.stack([radial(n,j,x) for n in range(j,self.R+1)],axis=1)
      vals=math.sqrt(2*j+1)*(P.T*w)@integ@(w[:,None]*P)
      coeff[ids]=vals
    norm=float(np.linalg.norm(coeff))
    return coeff/norm,norm

  def loop_trial(self,tau,upsilon):
    """Positive Wilson-loop ansatz, including the six-edge outer boundary loop."""
    x,w=special.roots_gegenbauer(self.Q,1);w*=2/math.pi
    ss=np.sqrt(np.maximum(0.,1-x*x))
    tt=self.beta*upsilon*np.outer(ss,ss)
    base=-self.beta*tau*(2-x[:,None]-x[None,:])-self.beta*upsilon*(1-np.outer(x,x))
    coeff=np.zeros(self.N)
    for j,ids in enumerate(self.jblocks):
      if upsilon==0:
        if j:continue
        I=np.ones_like(tt)
      else:I=np.sqrt(math.pi/(2*tt))*special.ive(j+.5,tt)
      integ=np.exp(base+tt)*I
      P=np.stack([radial(n,j,x) for n in range(j,self.R+1)],axis=1)
      coeff[ids]=math.sqrt(2*j+1)*(P.T*w)@integ@(w[:,None]*P)
    norm=float(np.linalg.norm(coeff))
    return coeff/norm,norm

  def rayleigh(self,v):
    # Use the positive quadrature factors to avoid a spurious negative answer
    # when a phase-flipped Rayleigh quotient lies below cancellation precision.
    z=self.apply_Ksqrt(v)
    return float(sum(np.sum((L@z[ids]@L.T)**2) for ids,L in zip(self.jblocks,self.Bfactors)))

  def deflated_norm(self,v):
    def mv(x):
      z=x-v*float(v@x);y=self.apply_G(z)
      return y-v*float(v@y)
    op=LinearOperator((self.N,self.N),matvec=mv,dtype=np.float64)
    val,vec=eigsh(op,k=1,which='LA',tol=2e-11,v0=np.sin(np.arange(self.N)+.1))
    res=float(np.linalg.norm(mv(vec[:,0])-val[0]*vec[:,0]))
    return float(val[0]),res

  def diagnostic(self,do_deflation=True):
    vals,vecs=eigsh(self.G,k=4,which='LA',tol=1e-12,v0=np.cos(np.arange(self.N)+.17))
    order=np.argsort(vals)[::-1];vals=vals[order];vecs=vecs[:,order]
    perron=vecs[:,0];perron*=np.sign(perron[0]);l0=vals[0]
    residuals=[float(np.linalg.norm(self.apply_G(vecs[:,i])-vals[i]*vecs[:,i])) for i in range(4)]
    gammas=2/np.sqrt(np.array([3.,5.])*np.array([7.,9.]))
    gd=float(np.mean(gammas));go=float((gammas[1]-gammas[0])/2)
    trials={}
    for name,d,o in [('correlated_kinetic',gd,go),('independent_thermal',float(np.sqrt(np.prod(gammas))),0.)]:
      v,norm=self.log_gaussian_trial(d,o)
      rr=self.rayleigh(v)/l0;fidelity=float(perron@v)**2
      item={'diag_precision':d,'cross_precision':o,'Rayleigh_over_true_l0_diagnostic':rr,'vacuum_fidelity_diagnostic':fidelity,'coefficient_norm':norm}
      if do_deflation:
        dn,res=self.deflated_norm(v);item.update(deflated_norm_over_l0_diagnostic=dn/l0,q_certificate_core_diagnostic=dn/(rr*l0),deflated_eigensolver_residual=res)
      trials[name]=item
    v,norm=self.loop_trial(gd+go,-go)
    rr=self.rayleigh(v)/l0
    item={'tau':gd+go,'upsilon':-go,'Rayleigh_over_true_l0_diagnostic':rr,'vacuum_fidelity_diagnostic':float(perron@v)**2,'coefficient_norm':norm}
    if do_deflation:
      dn,res=self.deflated_norm(v);item.update(deflated_norm_over_l0_diagnostic=dn/l0,q_certificate_core_diagnostic=dn/(rr*l0),deflated_eigensolver_residual=res)
    trials['positive_outer_loop']=item
    phase=(-1.)**self.labels[:,1]
    phasev=phase*perron
    pm=np.bincount(self.labels[:,1],weights=perron**2,minlength=self.R+1)
    cm=np.cumsum(pm)
    quantiles={str(p):int(np.searchsorted(cm,p)) for p in [.1,.5,.9,.99]}
    q0ids=np.flatnonzero(self.labels[:,1]==0)
    def q0mv(x):
      v=np.zeros(self.N);v[q0ids]=x
      return self.apply_G(v)[q0ids]
    z0,_=eigsh(LinearOperator((len(q0ids),len(q0ids)),matvec=q0mv,dtype=float),k=1,which='LA',tol=1e-12,v0=np.ones(len(q0ids)))
    return {'beta':self.beta,'R':self.R,'dimension':self.N,'quadrature_order':self.Q,
      'lambda':vals.tolist(),'q_actual_core':float(vals[1]/l0),'eigensolver_residuals':residuals,
      'analytic_omitted_kinetic_bound_float_eval':self.spin_tail,
      'relative_tail_diagnostic':self.spin_tail/l0,'analytic_quadrature_bound_float_eval':self.quad_bound,
      'radial_orthogonality_max_error':self.radial_gram_error,'casimir_eigenvalue_max_error':self.casimir_max_error,
      'neutral_best_Rayleigh_ratio':float(z0[0]/l0),
      'phase_flipped_true_vacuum_Rayleigh_ratio':self.rayleigh(phasev)/l0,
      'phase_preserves_charge_prob_error':float(np.max(np.abs(np.bincount(self.labels[:,1],weights=phasev**2,minlength=self.R+1)-pm))),
      'm_quantiles':quantiles,'m_mean_over_sqrt_beta':float(np.dot(np.arange(len(pm)),pm)/math.sqrt(self.beta)),
      'm_second_over_beta':float(np.dot(np.arange(len(pm))**2,pm)/self.beta),
      'subthermal_charge_mass':float(cm[min(self.R,int(self.beta**.25))]),'trials':trials}

def main():
  pa=argparse.ArgumentParser();pa.add_argument('--quick',action='store_true');pa.add_argument('--refine',action='store_true');ar=pa.parse_args()
  cases=[(1.,8),(4.,14)] if ar.quick else [(1.,10),(2.,12),(4.,16),(8.,22),(16.,30),(32.,42),(64.,58)]
  if ar.refine:cases=[(4.,20),(16.,36),(64.,66)]
  result={'status':'RUNNING','scope':'NUMERICAL-DIAGNOSTIC; actual continuous full-Gauss theta graph; no interval eigenvalue certification','results':[]}
  for beta,R in cases:
    model=Theta(beta,R,extra=10 if ar.refine else 0);row=model.diagnostic()
    result['results'].append(row)
    print(json.dumps(row),flush=True)
  result['status']='ALL_CHECKS_PASSED'
  for row in result['results']:
    assert max(row['eigensolver_residuals'])<1e-10
    assert row['radial_orthogonality_max_error']<1e-8
    assert row['phase_preserves_charge_prob_error']<1e-14
    assert row['trials']['correlated_kinetic']['Rayleigh_over_true_l0_diagnostic']>0
    assert row['lambda'][0]>row['lambda'][1]>0
  name='theta_refine.json' if ar.refine else ('theta_quick.json' if ar.quick else 'theta_results.json')
  pathlib.Path(__file__).with_name(name).write_text(json.dumps(result,indent=2)+'\n')
  print('ALL_CHECKS_PASSED',flush=True)

if __name__=='__main__':main()
