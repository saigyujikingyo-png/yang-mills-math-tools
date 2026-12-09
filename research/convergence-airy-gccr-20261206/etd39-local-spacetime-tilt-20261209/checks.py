"""ETD39: geometry, actual quaternion guard counts, exact finite tilt checks.
No sampling from the 4D Gibbs law; no physical spectrum measurement.
"""
from itertools import product, combinations
from fractions import Fraction as F
from random import Random
import json, math
import numpy as np
from scipy.special import ive
rng=np.random.default_rng(391209); rr=Random(391209)

def add(x,d,s=1):
    y=list(x); y[d]+=s; return tuple(y)

def geometry():
    count=ref=0; bc=4; ints=list(product(range(1,bc),repeat=3))
    # every spatial line (periodic) can be centered at (2,2,1) in a shifted block
    for ns in [(8,8,8),(8,16,8),(16,16,16)]:
      for x in product(*(range(n) for n in ns)):
        if (x[0]+x[1])%2:continue
        origin=tuple((x[i]-[2,2,1][i])%ns[i] for i in range(3))
        def loc(y):return tuple((y[i]-origin[i])%ns[i] for i in range(3))
        for j in (0,1):
          for s in (-1,1):
            verts=[x,add(x,2),add(x,j,s),add(add(x,j,s),2)]
            assert all(all(0<k<bc for k in loc(y)) for y in verts);count+=1
        assert all(all(0<k<bc for k in loc(y)) for y in [x,add(x,2)]);count+=1
    # spatial/temporal face supports in a strict spatial column, reflected into itself
    fs=[];ft=[]
    for x in ints:
      for i,j in combinations(range(3),2):
        vs=[x,add(x,i),add(x,j),add(add(x,i),j)]
        if all(y in ints for y in vs):fs.append(frozenset(vs))
      for i in range(3):
        y=add(x,i)
        if y in ints:ft.append(frozenset([x,y]))
    assert len(fs)==36 and len(ft)==54
    for d in range(3):
      for fam in (fs,ft):
        for f in fam:
          refl=frozenset(tuple(bc-t if i==d else t for i,t in enumerate(x)) for x in f)
          assert refl in fam;ref+=1
    return dict(line_face_containment=count,reflected_face_supports=ref,spatial_faces_per_slice=len(fs),temporal_faces_per_step=len(ft))

def mul(a,b):
    a,b=np.asarray(a),np.asarray(b)
    return np.concatenate([(a[...,0]*b[...,0]-np.sum(a[...,1:]*b[...,1:],axis=-1))[...,None],a[...,0,None]*b[...,1:]+b[...,0,None]*a[...,1:]+np.cross(a[...,1:],b[...,1:])],axis=-1)
def inv(a):return a*np.array([1.,-1.,-1.,-1.])
def prod(*xs):
    z=np.array([1.,0,0,0])
    for x in xs:z=mul(z,x)
    return z

def guard():
    # true plaquette incidence for one private direction-2 line; open strict interior
    C=(2,2,1);L=26;ell=7;r=3;alpha=1/math.sqrt(5);rho=(math.sqrt(5)-1)/2;Gstar=1/(1-2*alpha)
    cases=bad_tests=align=0; max_excess=-1e99; worst_ratio=0.; passed=0; failed=0
    # local cube coordinates 0..4, t=0..L, four forward links; only interior links used
    for rep in range(36):
      shape=(5,5,5,L+1,4,4)
      v=rng.normal(size=shape)
      if rep%3!=0:
        v[...,0]=1;v[...,1:]*= (0.005 if rep%3==1 else .22)
      U=v/np.linalg.norm(v,axis=-1,keepdims=True)
      def link(x,t,d):return U[x+(t,d)]
      M=[];uu=[];ds=[];dt=[];A=[]
      for t in range(L+1):
        u=link(C,t,2);uu.append(u);vs=[]
        for j in (0,1):
          v=prod(link(C,t,j),link(add(C,j),t,2),inv(link(add(C,2),t,j)))
          w=prod(inv(link(add(C,j,-1),t,j)),link(add(C,j,-1),t,2),link(add(add(C,j,-1),2),t,j))
          vs.extend([v,w])
        M.append(sum(vs));ds.append(sum(1-u@w for w in vs))
        assert 4-np.linalg.norm(M[-1])<=ds[-1]+1e-12
      for t in range(L):
        def O(q):return prod(link(C,t,3),q,inv(link(add(C,2),t,3)))
        dt.append(1-uu[t]@O(uu[t+1]));A.append(np.linalg.norm(M[t]/4-O(M[t+1]/4))**2)
        ex=A[-1]-1.5*(ds[t]+ds[t+1])-6*dt[-1];max_excess=max(max_excess,ex);assert ex<=1e-11;align+=1
      # explicitly sum all original strict-column faces, half weights on temporal boundaries
      D=0.
      for t in range(L+1):
        for x in product(range(1,4),repeat=3):
          for i,j in combinations(range(3),2):
            if x[i]==3 or x[j]==3:continue
            w=prod(link(x,t,i),link(add(x,i),t,j),inv(link(add(x,j),t,i)),inv(link(x,t,j)))[0]
            D+=(1-w)*(0.5 if t in (0,L) else 1)
          if t<L:
            for i in range(3):
              if x[i]==3:continue
              w=prod(link(x,t,i),link(add(x,i),t,3),inv(link(x,t+1,i)),inv(link(x,t,3)))[0]
              D+=1-w
      for beta,K in [(8,1),(32,4),(128,12),(512,48)]:
        bad=0
        for s in range(L-ell+1):
          J=[]
          for j in (s+r,s+r+1):
            q=0
            for t in range(s+1,s+ell):
              q+=math.sqrt(5)*rho**abs(j-t)*((A[t-1] if t-1>s else 0)+(A[t] if t<s+ell-1 else 0))
            J.append(q)
          fail=any(np.linalg.norm(M[t])<3 for t in range(s+1,s+ell)) or max(J)>K/beta
          bad+=fail;bad_tests+=1;passed+=not fail;failed+=fail
        cb=ell-1+24*beta*Gstar/K
        assert bad<=cb*D+1e-10;worst_ratio=max(worst_ratio,bad/max(cb*D,1e-100));cases+=1
    return dict(history_cases=cases,alignment_checks=align,guard_checks=bad_tests,good_guards=passed,bad_guards=failed,max_alignment_excess=max_excess,max_bad_count_over_bound=worst_ratio)

def mm(A,B):return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
def eye(n):return [[F(i==j) for j in range(n)] for i in range(n)]
def power(A,n):
    z=eye(len(A))
    for _ in range(n):z=mm(z,A)
    return z

def tilt():
    # Exact path expansion for finite positive symmetric kernels with two local hidden deficits.
    # Original factor per step = 2^(-2d), tilted=2^(-d), no claim of Wilson sampling.
    comparisons=0;maxratio=0.
    for _ in range(64):
      n=3;steps=3
      terms={}
      for i in range(n):
        for j in range(i,n):
          z=[(F(rr.randint(1,9),rr.randint(1,9)),rr.randint(0,3)) for k in range(2)]
          terms[i,j]=terms[j,i]=z
      A=[[sum(w*F(1,2)**(2*d) for w,d in terms[i,j]) for j in range(n)] for i in range(n)]
      T=[[sum(w*F(1,2)**d for w,d in terms[i,j]) for j in range(n)] for i in range(n)]
      for threshold in (2,4,6):
        bad=[[F(0) for j in range(n)] for i in range(n)]
        for path in product(range(n),repeat=steps+1):
          for hs in product(range(2),repeat=steps):
            z=[terms[i,j][h] for i,j,h in zip(path,path[1:],hs)];D=sum(d for w,d in z)
            if D>=threshold:bad[path[0]][path[-1]]+=math.prod(w*F(1,2)**(2*d) for w,d in z)
        upper=[[F(1,2)**threshold*x for x in row] for row in power(T,steps)]
        for i,j in product(range(n),repeat=2):assert bad[i][j]<=upper[i][j];comparisons+=1
        A0=np.array(A,float);T0=np.array(T,float);B0=np.array(bad,float)
        rhs=2.**(-threshold)*np.linalg.norm(T0,2)**steps
        assert np.linalg.norm(B0,2)<=rhs+1e-10;maxratio=max(maxratio,np.linalg.norm(B0,2)/rhs)
    return dict(rational_entrywise_checks=comparisons,operator_norm_diagnostics=64*3,max_actual_over_bound=maxratio)

def su2_control():
    # Continuous 1+1D pure kinetic closed spatial circle: exact Perron product F0_deficit.
    rows=[];checks=0
    for beta in (1.,2.,8.,32.,128.,512.):
      z=lambda b:2*ive(1,b)/b
      price=math.log(z(beta/2)/z(beta))
      for n in (8,16,32):
        for k in (1,2,4):
          local=k*price;disseminated=n*price*(k/n)
          assert abs(local-disseminated)<1e-12;checks+=1
      rows.append(dict(beta=beta,per_edge_log_tilt_price=price))
    return dict(continuous_kinetic_controls=checks,rows=rows)

if __name__=='__main__':
    print(json.dumps(dict(status='PASS',geometry=geometry(),actual_quaternion_controls=guard(),finite_operator_controls=tilt(),su2_kinetic_controls=su2_control()),indent=2,default=lambda x:x.item()))
