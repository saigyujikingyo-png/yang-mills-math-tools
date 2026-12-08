"""ETD33: collective detour reconstruction and exact missing-Fisher identity diagnostics."""
import itertools, json, math
import numpy as np
from scipy.special import ive
from checks import mul, inv, unit, prod, hopf, I
rng=np.random.default_rng(331209)

def projdist(a,b):
    return np.arccos(np.clip(np.abs(np.sum(a*b,axis=-1)),0,1))
def qexp(a):
    n=np.linalg.norm(a,axis=-1);return np.concatenate([np.cos(n)[...,None], np.sinc(n[...,None]/np.pi)*a],axis=-1)

def decoder():
    counts={'cases':0,'guarded':0,'guard_failures':0,'erased_links':0,'candidate_angle_checks':0,'aggregate_checks':0,'arbitrary_lift_checks':0}
    max_rec=0.;max_geom_error=0.;theta=1/32
    for N2,N3 in [(4,4),(5,6)]:
      N=(N2,N3);B=list(itertools.product(range(N2),range(N3)));A=len(B)
      def s(x,d):
          a=list(x);a[d]=(a[d]+1)%N[d];return tuple(a)
      es=[(x,d) for x in B for d in range(2)];ei={e:i for i,e in enumerate(es)}
      # both winding loops; remove crossing-adjacent links to preserve detours
      S={( (i,0),0) for i in range(1,N2-1)}|{((0,j),1) for j in range(1,N3-1)}
      def plaq(z,x):
          return prod([z[...,ei[x,0],:],z[...,ei[s(x,0),1],:],inv(z[...,ei[s(x,1),0],:]),inv(z[...,ei[x,1],:])])
      for x in B:
          assert len({(x,0),(s(x,0),1),(s(x,1),0),(x,1)}&S)<=1
      for g in [4,9,16,25]:
       for m in [0,1]:
        for rep in range(12):
          raw=np.tile(I,(g,len(es),1))
          if m:
            for j,(x,d) in enumerate(es):
                if x[d]==N[d]-1:raw[:,j]=np.array([0.,1,0,0]) if d==0 else np.array([0.,0,1,0])
          # flat corrected toron plus weak link perturbations; rare adversarial layers
          raw=mul(qexp(.001*rng.normal(size=(g,len(es),3))),raw)
          nbad=g//8 if rep<10 else g//2
          if nbad:raw[:nbad]=unit((nbad,len(es)))
          C=raw.sum(axis=0);C/=np.linalg.norm(C,axis=-1,keepdims=True);R=mul(raw,inv(C))
          assert np.max(abs(mul(R,C)-raw))<1e-12
          Chat=C.copy();allmajor=True
          for x,d in S:
              j=ei[x,d];a=1-d
              detour=prod([raw[:,ei[x,a]],raw[:,ei[s(x,a),d]],inv(raw[:,ei[s(x,d),a]])])
              cand=mul(inv(R[:,j]),detour)
              # Corrected face angles bound true projective reconstruction error.
              p=plaq(raw,x);sign=-1 if m and x==(N2-1,N3-1) else 1
              angle=np.arccos(np.clip(sign*p[:,0],-1,1));cd=projdist(cand,C[j]);
              max_geom_error=max(max_geom_error,float(np.max(cd-angle)))
              assert np.max(cd-angle)<1e-9;counts['candidate_angle_checks']+=g
              good=cd<=theta
              pair=projdist(cand[:,None,:],cand[None,:,:]);ids=np.flatnonzero(np.sum(pair<=2*theta+1e-12,axis=1)>g/2)
              if len(ids):Chat[j]=cand[ids[0]]
              else:Chat[j]=I
              if good.sum()>g/2:
                  assert len(ids)>0
                  dist=float(projdist(Chat[j],C[j]));assert dist<=3*theta+1e-10;max_rec=max(max_rec,dist)
              else:allmajor=False
              # analysis-only nearest lift
              if Chat[j]@C[j]<0:Chat[j]*=-1
              counts['erased_links']+=1
          # arbitrary projective lift convention; product aggregate sign invariant
          shat=1;guard=True;rec=mul(R,Chat)
          for x in B:
              sign=-1 if m and x==(N2-1,N3-1) else 1
              a=plaq(raw,x)[:,0].sum()*sign
              b=plaq(rec,x)[:,0].sum()*sign
              if a<=g/2:guard=False
              if allmajor:assert abs(a-b)<=12*theta*g+1e-10;counts['aggregate_checks']+=1
              shat*=1 if plaq(rec,x)[:,0].sum()>=0 else -1
          lift=rng.choice([-1,1],len(es));rec2=mul(R,Chat*lift[:,None]);shat2=1
          for x in B:shat2*=1 if plaq(rec2,x)[:,0].sum()>=0 else -1
          assert shat==shat2;counts['arbitrary_lift_checks']+=1
          if allmajor and guard:
              assert shat==(-1)**m;counts['guarded']+=1
          else:counts['guard_failures']+=1
          counts['cases']+=1
    counts['max_reconstruction_angle_on_good_majority']=max_rec
    counts['max_angle_inequality_excess']=max_geom_error
    return counts

def missing_fisher():
    q,w=hopf(28,48);maxerr=max_ward=max_crratio=0.;rows=[]
    for rep in range(80):
        c=5;hs=rng.normal(size=(c,4))*rng.uniform(0,3);AA=rng.normal(size=(c,4,4))*rng.uniform(0,1);AA=(AA+AA.transpose(0,2,1))/2
        prior=rng.uniform(.1,1.,c);prior/=prior.sum()
        fs=[];gs=[]
        for h,A in zip(hs,AA):
            t=q@h+np.sum(q*(q@A),axis=1);ff=np.exp(t-t.max());ff/=(w@ff)
            amb=h+2*q@A;gg=amb-q*np.sum(q*amb,axis=1)[:,None];fs.append(ff);gs.append(gg)
        fs=np.array(fs);gs=np.array(gs);mass=prior[:,None]*fs;p=mass.sum(axis=0);mean=np.sum(mass[:,:,None]*gs,axis=0)/p[:,None]
        complete=np.sum(w[None,:]*mass*np.sum(gs*gs,axis=-1));marg=w@(p*np.sum(mean*mean,axis=-1));miss=np.sum(w[None,:]*mass*np.sum((gs-mean[None,:,:])**2,axis=-1))
        err=abs(complete-marg-miss);assert err<1e-10;maxerr=max(maxerr,err)
        et=w@(p*q[:,0]);ev=w@(p*(1-q[:,0]**2));lower=9*et*et/ev
        assert marg>=lower-1e-8;max_crratio=max(max_crratio,lower/max(marg,1e-30))
        # directional left-invariant scores are dot(ambient tangent, imaginary-axis*q)
        axes=np.eye(4)[1:];frames=np.stack([mul(v,q) for v in axes],axis=1);scores=np.sum(mean[:,None,:]*frames,axis=-1)
        ward=abs(np.sum(w*p*np.sum(scores*q[:,1:],axis=-1))+3*et);max_ward=max(max_ward,ward);assert ward<1e-7
    # sharpness of exact lower Fisher identity for central tilted Haar law
    sharp=[]
    for h in [.1,1.,4.,16.,64.]:
        et=ive(2,h)/ive(1,h);exact=3*h*et;ev=3*et/h;lower=9*et*et/ev
        assert abs(exact-lower)<1e-12;sharp.append(dict(h=h,mean_trace=float(et),Fisher=float(exact),lower=float(lower)))
    return dict(mixtures=80,max_missing_information_residual=maxerr,max_score_Ward_residual=max_ward,max_lower_to_actual=max_crratio,central_equality=sharp)
if __name__=='__main__':print(json.dumps(dict(status='PASS',decoder=decoder(),missing_fisher=missing_fisher()),indent=2))
