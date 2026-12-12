"""Quadrature on one open Wilson link column with physical SU(2) staple fields.

All remaining links are fixed. Values are a numerical cross-check, never a
certificate on the unconditioned time circle.
"""
import numpy as np
from scipy.linalg import block_diag, eigvalsh


def angular_moments(z):
    # Uniform relative S^2 cosine tilted by exp(z*x).
    k=np.sinh(z)/z
    c=1/np.tanh(z)-1/z
    v=1/z**2-1/np.sinh(z)**2
    small=z<.005
    x=z[small]
    c[small]=x*(1/3-x*x/45+2*x**4/945-x**6/4725)
    v[small]=1/3-x*x/15+2*x**4/189-x**6/675
    return k,c,v


def compute(beta,fields,N=56,degree=4):
    B=float(beta)
    h=np.asarray(fields,float)
    n=len(h)-1
    angles=np.pi*np.arange(1,N+1)/(N+1)
    x=np.cos(angles)
    s=1-x*x
    node=2*s/(N+1)
    b=np.sqrt(s[:,None]*s[None,:])
    u=x[:,None]*x[None,:]
    a,r,v=angular_moments(B*b)
    mu=u+b*r
    var=b*b*v
    kernel=np.exp(B*u)*a
    pref=node*np.exp(B*h[:,None]*x)
    l=[pref[0]]
    q=[pref[-1]]
    for j in range(1,n+1):
        l.append(pref[j]*(l[-1]@kernel))
        q.append(pref[n-j]*(kernel@q[-1]))
    q=q[::-1]
    Z=(l[-1]).sum()
    pair=[l[i][:,None]*kernel*q[i+1][None,:]/Z for i in range(n)]
    mass=[p.sum(axis=1) for p in pair]+[pair[-1].sum(axis=0)]
    assert max(abs(float(m.sum())-1) for m in mass)<1e-13
    initial=np.stack([x,x*x],axis=1)
    f=[initial-mass[0]@initial]
    for i in range(1,n+1):
        f.append((pair[i-1].T@f[-1])/mass[i][:,None])
    A=[val.T@(p[:,None]*val) for p,val in zip(mass,f)]
    D=A[0]-A[-1]
    p=np.stack([x**j for j in range(degree+1)],axis=1)
    dp=np.stack([np.zeros_like(x) if j==0 else j*x**(j-1) for j in range(degree+1)],axis=1)
    tangent=s[:,None]*p
    J0=(3*x[:,None]*p-s[:,None]*dp)/np.sqrt(B)
    force=x[None,:]-x[:,None]*mu
    second=force**2+x[:,None]**2*var
    errors=[]
    rows=[]
    cost=[]
    geom=[]
    marginal=[]
    score=[]
    terms=[]
    flo=[]
    gamma=[]
    for j in range(1,n):
        w=mass[j]
        left=pair[j-1].T/w[:,None]
        right=pair[j]/w[:,None]
        fl,fr=[np.einsum('ij,ij->i',k,force) for k in (left,right)]
        cond=[np.einsum('ij,ij->i',k,second)-m*m for k,m in ((left,fl),(right,fr))]
        sig=B*(cond[0]+cond[1])
        flo.append(np.min(sig/s))
        gamma.append(w @ sig)
        norm=p.T@(w[:,None]*tangent)
        geom.append(norm)
        jp=J0-np.sqrt(B)*p*(h[j]*s+fl+fr)[:,None]
        score.append(jp)
        terms.append((fl,fr))
        marg=jp.T@(w[:,None]*jp)
        marginal.append(marg)
        raw=marg+p.T@((w*sig)[:,None]*p)
        cost.append(raw)
        # Independent one-dimensional Bochner integral on the sphere.
        hess=h[j]*x+np.einsum('ij,ij->i',left+right,mu)
        deriv=s[:,None]*dp-x[:,None]*p
        bochner=(deriv.T@(w[:,None]*deriv)+2*p.T@(w[:,None]*p))/B
        bochner+=p.T@((w*hess)[:,None]*tangent)
        errors.append(float(np.max(abs(raw-bochner))))
        y=jp.T@(w[:,None]*f[j])
        rows.append(y)
        independent=np.sqrt(B)*p.T@((pair[j-1].T*force)@f[j-1]-(w*fl)[:,None]*f[j])
        errors.append(float(np.max(abs(y-independent))))
        # Multiplying the true earlier source by the very same raw score gives zero.
        errors.append(float(np.max(abs(y-np.sqrt(B)*p.T@(
             (pair[j-1].T*(force-fl[:,None]))@f[j-1])))))
    full=block_diag(*cost)
    alt=full.copy()
    for j in range(1,n-1):
        w=pair[j]
        first=np.einsum('ij,ia,jb->ab',w,score[j-1],score[j])
        a=force-terms[j-1][1][:,None]
        c=force.T-terms[j][0][None,:]
        raw=first-np.sqrt(B)*(p.T@(w*a)@score[j]+score[j-1].T@(w*c)@p)
        raw+=B*p.T@(w*(a*c+u*var))@p
        mixed=-p.T@(w*(1-x[:,None]**2-x[None,:]**2+u*mu))@p
        errors.append(float(np.max(abs(mixed-raw))))
        i0=slice((j-1)*p.shape[1],j*p.shape[1])
        i1=slice(j*p.shape[1],(j+1)*p.shape[1])
        alt[i0,i1]=-raw
        alt[i1,i0]=-raw.T
        full[i0,i1]=raw
        full[i1,i0]=raw.T
    diag=block_diag(*cost)
    T=diag+2*block_diag(*geom)
    Y=np.vstack(rows)
    def spectrum(M):
        G=4*Y.T@np.linalg.solve(M,Y)
        return eigvalsh((G+G.T)/2,D)
    # The sine weights bound the path-adjacency cost, including the endpoints.
    p0=1/(1.5+np.sqrt(6.25+49*B**2+4*B))
    T38=diag+2*(1-p0)*np.cos(np.pi/n)*block_diag(*geom)
    assert eigvalsh(T38-alt).min()>0 and eigvalsh(T-T38).min()>0
    exact=spectrum(alt)
    safe=spectrum(T)
    improved=spectrum(T38)
    assert (improved>=safe-1e-11).all() and (improved<=exact+1e-11).all()
    wrong=spectrum(block_diag(*marginal))
    checks=(float(eigvalsh(T-alt).min()),min(flo),float(eigvalsh(D).min()))
    assert checks[0]>0 and checks[1]>B/((4+6*B)*(3+12*B)) and checks[2]>0
    assert exact.min()>0 and exact.max()<1 and (exact>=safe-1e-10).all()
    assert max(errors)<1e-10
    return np.array([*exact,*safe,*wrong,np.mean(gamma),*improved]),max(errors)


def verify():
    cases=[]
    for beta in (1.125,2.299188,2.510363):
        for fields in ([5,4,4,4,5],[5,2,0,-2,4,3]):
            v,e=compute(beta,fields,48)
            w,e2=compute(beta,fields,72)
            assert max(abs(v-w))<2e-9
            cases.append({'beta':beta,'staples':fields,
                          'joint_minmax':[round(float(x),7) for x in w[:2]],
                          'diagonal_plus_two_minmax':[round(float(x),7) for x in w[2:4]],
                          'sine_tangent_minmax':[round(float(x),7) for x in w[7:9]],
                          'missing_conditional_cost_max':round(float(w[5]),7),
                          'mean_tangent_force_variance':round(float(w[6]),7)})
    return cases


if __name__=='__main__':
    for row in verify():print(row)
