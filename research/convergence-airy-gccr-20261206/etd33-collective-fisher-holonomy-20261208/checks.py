"""ETD33: original Wilson collective-link geometry, SU(2) Fisher/Fourier diagnostics.
No Gibbs samples, interval arithmetic, or physical-spectrum inference.
"""
import itertools, json, math
import numpy as np
from scipy.special import comb, ive
from numpy.polynomial.legendre import leggauss
rng=np.random.default_rng(331208)
I=np.array([1.,0,0,0])

def mul(a,b):
    a,b=np.asarray(a),np.asarray(b)
    return np.concatenate([(a[...,0]*b[...,0]-np.sum(a[...,1:]*b[...,1:],axis=-1))[...,None], a[...,0,None]*b[...,1:]+b[...,0,None]*a[...,1:]+np.cross(a[...,1:],b[...,1:])],axis=-1)
def inv(a): return a*np.array([1,-1,-1,-1])
def prod(xs):
    u=I
    for v in xs:u=mul(u,v)
    return u

def unit(shape=()):
    q=rng.normal(size=(*shape,4));return q/np.linalg.norm(q,axis=-1,keepdims=True)

def geometry():
    cases=faces=selected_checks=0
    for N in [(4,4,4,4),(6,6,5,7),(8,8,8,8)]:
      for ell in [1,2,3,4]:
        if ell>min(N[:2]):continue
        group={(i,j) for i in range(ell) for j in range(ell)};g=len(group)
        def s(v,d):
            a=list(v);a[d]=(a[d]+1)%N[d];return tuple(a)
        verts=list(itertools.product(*(range(n) for n in N)))
        # private common links on both based coordinate loops, omit crossing-adjacent edges
        selected={((i,0),2) for i in range(1,N[2]-1)}|{((0,j),3) for j in range(1,N[3]-1)}
        for v in verts:
          for i,j in itertools.combinations(range(4),2):
            es=[(v,i),(s(v,i),j),(s(v,j),i),(v,j)]
            keys={(a[2:],d) for a,d in es if a[:2] in group and d>=2}
            # different collective variables cannot appear jointly on selected set
            assert len(keys&selected)<=1
            if i<2 and j>=2 and all(a[:2] in group for a,d in es):
                assert len(keys)==1
            faces+=1;selected_checks+=int(bool(keys&selected))
        # cross-section counts for each common edge: count internal and boundary F edges
        internal=boundary=0
        for y in itertools.product(range(N[0]),range(N[1])):
            for d in range(2):
                z=list(y);z[d]=(z[d]+1)%N[d];z=tuple(z)
                k=int(y in group)+int(z in group)
                internal+=int(k==2);boundary+=int(k==1)
        assert 2*internal+boundary==4*g
        assert internal>=g-1
        adj=internal-(g-1)
        assert 3*(2*g+boundary)+8*adj==14*g+8-boundary
        assert 3*(2*g+boundary)+8*adj<=22*g
        cases+=1
    return dict(geometry_cases=cases,face_incidences=faces,selected_face_incidences=selected_checks)

def hopf(n,na):
    x,w=leggauss(n);u=(x+1)/2;w=w/2
    aa=2*np.pi*np.arange(na)/na
    u,a,b=np.meshgrid(u,aa,aa,indexing='ij')
    q=np.stack([np.sqrt(u)*np.cos(a),np.sqrt(u)*np.sin(a),np.sqrt(1-u)*np.cos(b),np.sqrt(1-u)*np.sin(b)],axis=-1).reshape(-1,4)
    return q,np.repeat(w/(na*na),na*na)

def irrep_matrix_integral(q,w,d):
    n=d-1
    a=q[:,0]+1j*q[:,1];b=q[:,2]+1j*q[:,3];c=-q[:,2]+1j*q[:,3];e=q[:,0]-1j*q[:,1]
    aa=[a**k for k in range(n+1)];bb=[b**k for k in range(n+1)];cc=[c**k for k in range(n+1)];ee=[e**k for k in range(n+1)]
    M=np.zeros((d,d),complex)
    for r in range(d):
        for k in range(d):
            p=np.zeros(len(q),complex)
            for i in range(max(0,r-k),min(r,n-k)+1):
                j=r-i
                p+=math.comb(n-k,i)*math.comb(k,j)*aa[n-k-i]*cc[i]*bb[k-j]*ee[j]
            M[r,k]=np.sum(w*p)*math.sqrt(math.comb(n,k)/math.comb(n,r))
    return M

def eval_law(q,w,h,A,ds=range(2,9)):
    linear=q@h;Aq=q@A;quad=np.sum(q*Aq,axis=1)
    t=linear+quad;ww=w*np.exp(t-t.max());ww/=ww.sum()
    ambient=h+2*Aq;grad=ambient-q*np.sum(ambient*q,axis=1)[:,None]
    FI=np.sum(ww*np.sum(grad*grad,axis=1));FI_lap=np.sum(ww*(3*linear+8*(quad-np.trace(A)/4)))
    mats=[irrep_matrix_integral(q,ww,d) for d in ds]
    norms=[np.linalg.norm(v,2)**2 for v in mats]
    bound=[FI/(FI+d*d-1) for d in ds]
    assert abs(FI-FI_lap)<5e-7*(1+FI),(FI,FI_lap)
    assert all(x<=y+1e-10 for x,y in zip(norms,bound)),(norms,bound)
    return FI,FI_lap,norms,bound,mats

def fisher_quad():
    q,w=hopf(26,48);q2,w2=hopf(36,64)
    cases=[];max_fierr=max_merr=max_ward=max_boundratio=0.
    # noncentral quadratic mixtures with two-well cases and linear term up to 24
    for strength in [0.,.1,1.,4.,12.,24.]:
        for kind in range(3):
            h=(strength*unit()) if kind!=1 else np.zeros(4)
            A=rng.normal(size=(4,4));A=(A+A.T)/2;A-=np.trace(A)*np.eye(4)/4;A*=strength/(2*max(np.linalg.norm(A,2),1e-30)) if kind!=0 else 0
            out=eval_law(q,w,h,A);out2=eval_law(q2,w2,h,A)
            fi,fil,ns,bs,ms=out2
            max_fierr=max(max_fierr,abs(out[0]-fi));max_ward=max(max_ward,abs(fi-fil));max_merr=max(max_merr,max(np.max(abs(m-n)) for m,n in zip(out[4],ms)))
            assert abs(out[0]-fi)<1e-6*(1+fi)
            assert max(np.max(abs(m-n)) for m,n in zip(out[4],ms))<1e-7
            max_boundratio=max(max_boundratio,max((x/y for x,y in zip(ns,bs) if y>1e-12),default=0.))
            cases.append(dict(strength=strength,kind=kind,fisher=float(fi),d2_norm_sq=float(ns[0]),d2_bound=float(bs[0])))
    # central analytic character and Fisher value for explicit normalization check
    ctests=0
    for hval in [.1,1.,4.,12.,24.]:
        h=np.array([hval,0,0,0]);fi,_,ns,bs,ms=eval_law(q2,w2,h,np.zeros((4,4)))
        assert abs(fi-3*hval*ive(2,hval)/ive(1,hval))<1e-7
        for d,m in zip(range(2,9),ms):
            assert np.max(abs(m-np.eye(d)*ive(d,hval)/ive(1,hval)))<1e-7
            ctests+=1
    return dict(noncentral_cases=len(cases),noncentral_rep_checks=len(cases)*7,central_rep_checks=ctests,max_FI_refinement_error=float(max_fierr),max_matrix_refinement_error=float(max_merr),max_Ward_error=float(max_ward),max_ratio_to_bound=float(max_boundratio),cases=cases)

def group_action():
    # Direct actual 4D action with a single varying collective link in one group.
    N=(4,4,4,4);verts=list(itertools.product(*(range(n) for n in N)))
    def st(v,d):
        a=list(v);a[d]=(a[d]+1)%N[d];return tuple(a)
    faces=[]
    for v in verts:
      for i,j in itertools.combinations(range(4),2):
        es=[(v,i,1),(st(v,i),j,1),(st(v,j),i,-1),(v,j,-1)]
        faces.append((v,i,j,es))
    def fac(U,es):return prod([U[(a,d)] if z==1 else inv(U[(a,d)]) for a,d,z in es])[0]
    errors=[];ward_cases=0
    for ell in [1,2,3,4]:
      group=set(itertools.product(range(ell),repeat=2));g=len(group)
      for rep in range(4):
        # Treat gauge-fixed transverse tree links as I: these are legal original coordinates.
        U={(v,d):unit() for v in verts for d in range(4)}
        for v in verts:
            y=v[:2]
            if y in group:
                if y[1]==0 and y[0]<ell-1:U[v,0]=I
                if y[1]<ell-1:U[v,1]=I
        base=(1,1);d0=2;keys={(y+base,d0) for y in group}
        raw=np.stack([U[k] for k in sorted(keys)]);V=raw.sum(axis=0);V/=np.linalg.norm(V);R=mul(raw,inv(V))
        assert np.linalg.norm(R.sum(axis=0)[1:])<1e-12
        flist=[(v,i,j,es) for v,i,j,es in faces if any((a,d) in keys for a,d,z in es)]
        labels={(0,2),(2,3)} if rep%2 else set()
        beta=.4+rep*.7
        def energy(q):
            VU=U.copy()
            for k,r in zip(sorted(keys),R):VU[k]=mul(r,q)
            return beta*sum((-1 if (i,j) in labels and v[i]==N[i]-1 and v[j]==N[j]-1 else 1)*fac(VU,es) for v,i,j,es in flist)
        # Reconstruct exact degree <=2 log weight using deterministic evaluations,
        # and check on independent points. Constant + linear + tracefree quadratic.
        pts=unit((60,));
        def design(q):
            q=np.asarray(q);return np.column_stack([np.ones(len(q)),q,*[q[:,i]*q[:,j] for i in range(4) for j in range(i+1,4)],*[q[:,i]**2-q[:,3]**2 for i in range(3)]])
        coeff=np.linalg.lstsq(design(pts),np.array([energy(q) for q in pts]),rcond=None)[0]
        xx=unit((20,));err=max(abs(design(xx)@coeff-np.array([energy(q) for q in xx])));assert err<1e-10;errors.append(float(err))
        h=coeff[1:5];A=np.zeros((4,4));idx=5
        for i in range(4):
            for j in range(i+1,4):A[i,j]=A[j,i]=coeff[idx]/2;idx+=1
        for i in range(3):A[i,i]=coeff[idx];A[3,3]-=coeff[idx];idx+=1
        q,w=hopf(24,40);o=eval_law(q,w,h,A,range(2,5));assert o[0]<=22*beta*g+1e-6;ward_cases+=1
    return dict(actual_fixed_relative_action_cases=len(errors),independent_action_eval_checks=20*len(errors),max_action_fit_error=max(errors),actual_conditional_fisher_checks=ward_cases)

def tail():
    rows=[]
    for beta,g,L in [(32,1,4096),(32,4,4096),(64,16,65536),(64,64,65536),(64,256,65536),(64,4096,65536),(64,65536,65536)]:
        K=max(1.,22*beta*g);t=L/K
        d=np.arange(2,10001,dtype=float);logs=2*np.log(d)-L/2*np.log1p((d*d-1)/K)
        # upper bound via monotone tail integral (for L/K>=5, d^-power tail)
        direct=np.exp(logs).sum() if logs.max()<700 else float('inf')
        upper=2**(2-t)*(1+2/(t-3)) if t>3 else None
        if t>=5:assert direct<=upper+1e-12
        q=ive(2,2*beta*g)/ive(1,2*beta*g);coherent=np.exp(L*np.log(q))
        rows.append(dict(beta=beta,group=g,length=L,K=K,L_over_K=t,series_partial=float(direct),power_bound=upper,coherent_odd=float(coherent)))
    return rows

if __name__=='__main__':
    res={'status':'PASS','geometry':geometry(),'fisher':fisher_quad(),'actual_action':group_action(),'tail_examples':tail()}
    print(json.dumps(res,indent=2))
