"""Rationally exact signed costs, varying channels, and singular Gram tests."""
import sympy as sp
from sympy import Matrix as M, Rational as Q, zeros, eye, trace


def inertia(a):
    """Real symmetric congruence with exact one- or two-dimensional pivots."""
    a=M(a)
    if a!=a.T or any(not x.is_Rational for x in a):
        raise ValueError('expected a symmetric rational matrix')
    pos=neg=0
    while a.rows:
        i=next((i for i in range(a.rows) if a[i,i]),None)
        if i is not None:
            p=[i]
            pos+=int(bool(a[i,i]>0))
            neg+=int(bool(a[i,i]<0))
        else:
            p=next(([i,j] for i in range(a.rows) for j in range(i) if a[i,j]),None)
            if p is None:
                return pos,neg,a.rows
            pos+=1
            neg+=1
        q=[i for i in range(a.rows) if i not in p]
        b=a.extract(q,p)
        a=a.extract(q,q)-b*a.extract(p,p).inv()*b.T
    return pos,neg,0


def realify(a):
    a=M(a).applyfunc(sp.expand)
    return a.applyfunc(sp.re).row_join(-a.applyfunc(sp.im)).col_join(
        a.applyfunc(sp.im).row_join(a.applyfunc(sp.re)))


def rank_test(cost, response, source, tau):
    c,y,a=[M(t).applyfunc(sp.expand) for t in (cost,response,source)]
    if c!=c.H or a!=a.H or not Q(tau)>0:
        raise ValueError('Hermitian costs, positive threshold required')
    if c.rows!=y.rows or a.rows!=y.cols:
        raise ValueError('incompatible Gram shapes')
    if inertia(realify(c))[1] or inertia(realify(a))[1]:
        raise ValueError('negative cost')
    if c.row_join(y).rank()!=c.rank():
        raise ValueError('response on a zero-cost field')
    if a.row_join(y.H).rank()!=a.rank():
        raise ValueError('response on a zero-norm source')
    bordered=c.row_join(y).col_join(y.H.row_join(Q(tau)*a))
    strong=inertia(realify(bordered))[1]
    assert strong%2==0
    return {'strong':strong//2,'effective_source_rank':a.rank(),
            'cost_rank':c.rank()}


def family(n,tag):
    """An inhomogeneous Gaussian chain. Its covariance is the exact raw inverse."""
    size=n+1
    K=sp.diag(*[Q(5+(3*i+tag)%7,2) for i in range(size)])
    for i in range(n):
        K[i,i+1]=K[i+1,i]=-1
    C=K.inv()
    e=[eye(size)[:,i] for i in range(size)]
    z=zeros(size,1)
    def poly(u,v):return (u,v)
    def add(*terms):
        return poly(sum((t[0] for t in terms),z),sum((t[1] for t in terms),zeros(size)))
    def mul(a,f):return poly(a*f[0],a*f[1])
    def ip(f,g):return (f[0].T*C*g[0])[0]+2*trace(C*f[1]*C*g[1])
    def norm(f):return ip(f,f)
    def field_ip(a,b):return a[0]*b[0]+(a[1].T*C*b[1])[0]
    def fld(*items):
        return (sum(t[0] for t in items),sum((t[1] for t in items),z))
    def scale(a,t):return (a*t[0],a*t[1])
    zero=(Q(0),z)
    aa=[C[0,j]/C[j,j] for j in range(size)]
    bb=[Q(-3,7)*x*x for x in aa]
    f=[poly(aa[j]*e[j],bb[j]*e[j]*e[j].T) for j in range(size)]
    source=[Q((-1)**(j//2)*(j+1),j+2) for j in range(n)]
    mask=[Q((2*j+tag)%5,4) for j in range(n)]
    D=high=Wbad=0
    diff=[];rem=[];w=[]
    cs=[Q(1) if tag%2==0 else Q(2+j,1+2*j) for j in range(n)]
    for j in range(1,size):
        i=j-1
        c=cs[i]
        channel=c*e[i]+e[j]/c
        rho=(e[i].T*C*channel)[0]/(1+(channel.T*C*channel)[0])
        # Adjacent inner and outer coordinates must be conditionally independent.
        assert C[i,j]==rho*(channel.T*C*e[j])[0]
        l=source[i]*aa[i]*rho
        q=source[i]*bb[i]*rho*rho
        h=poly(l*channel,q*channel*channel.T)
        w.append((l,2*q*channel))
        d=mul(source[i],add(f[j],mul(-1,f[i])))
        r=add(mul(2,h),mul(-source[i],f[i]),mul(-source[i],f[j]))
        assert norm(d)==norm(r)+4*field_ip(w[-1],w[-1])+8*q*q
        assert all(ip(d,l0)==0 for l0 in diff) and all(ip(r,l0)==0 for l0 in rem)
        diff.append(d)
        rem.append(r)
        D+=norm(d)
        high+=2*q*q
        Wbad+=mask[i]*field_ip(w[-1],w[-1])
    vs=[zero]
    scores=[]
    B=N=A=shift=0
    for j in range(1,n):
        tau=2-mask[j-1]-mask[j]
        mid=(source[j-1]+source[j])/2
        u=mid*aa[j]/(K[j,j]+tau)
        t=2*mid*bb[j]/(K[j,j]+tau+1/C[j,j])
        v=(u,t*e[j])
        vs.append(v)
        # Jv=(KX)_j(u+t X_j)-t in centered Wick coordinates.
        score=poly(u*K[:,j],t*(K[:,j]*e[j].T+e[j]*K[:,j].T)/2)
        scores.append(score)
        assert norm(score)==K[j,j]*field_ip(v,v)+t*t
        assert all(ip(f[i],score)==0 for i in range(size) if j!=i)
        assert mid*ip(f[j],score)==norm(score)+tau*field_ip(v,v)
        A+=mid*ip(f[j],score)
        B+=norm(score)
        N+=field_ip(v,v)
        shift+=(cs[j-1]**-2+cs[j]**2-2)*field_ip(v,v)
    vs.append(zero)
    for i in range(n-1):
        for j in range(i+1,n-1):
            assert ip(scores[i],scores[j])==(-field_ip(vs[i+1],vs[j+1]) if i+1==j else 0)
    E=D-8*A+4*B+8*N
    alt=add(*(mul((-1)**(j+1),d) for j,d in enumerate(diff)),
            *(mul(-2*(-1)**(j+1),d) for j,d in enumerate(scores)))
    # Eq (27)-(28) with the actual two neighboring weights, no surrogate norm.
    jpos=add(*scores)
    left=add(*(mul((-1)**(j+1),d) for j,d in enumerate(diff)))
    jneg=add(*(mul((-1)**(j+1),d) for j,d in enumerate(scores)))
    assert D==4*A-2*B+norm(jpos)+norm(add(left,mul(-1,jneg)))
    for i in range(1,n):
        l1=norm(add(f[i-1],mul(-1,f[i])))
        l2=norm(add(f[i],mul(-1,f[i+1])))
        r0=aa[i]**2/K[i,i]+4*bb[i]**2*C[i,i]/(K[i,i]+1/C[i,i])
        assert r0*(l1+l2)<=l1*l2
    plus=add(*rem,*(mul(2,d) for d in scores))
    dif=mis=badcost=err=missgood=diffgood=erralt=0
    for i,c in enumerate(cs):
        x,y=vs[i],vs[i+1]
        vminus=fld(x,scale(-1,y))
        vplus=fld(scale(c,x),scale(1/c,y))
        miss=fld(w[i],scale(-1,vplus))
        dif+=field_ip(vminus,vminus)
        mis+=field_ip(miss,miss)
        missgood+=(1-mask[i])*field_ip(miss,miss)
        diffgood+=(1-mask[i])*field_ip(vminus,vminus)
        badcost+=mask[i]*(field_ip(x,x)+field_ip(y,y))
        err+=8*mask[i]*(field_ip(x,y)-field_ip(w[i],vplus))
        erralt-=8*mask[i]*field_ip(x,y)
    assert E==norm(alt)+4*dif
    assert E+4*shift==norm(plus)+4*high+4*mis
    assert E==D-4*A+4*badcost
    assert D==4*A+4*diffgood+norm(alt)+erralt
    if tag%2==0:
        assert D==4*A+4*high+4*Wbad+4*missgood+norm(plus)+err
        # Compute the exact finite masked response (15).
        Rp=0
        for j in range(1,n):
            tau=2-mask[j-1]-mask[j]
            mid=(source[j-1]+source[j])/2
            g=fld(scale(mask[j-1],w[j-1]),scale(mask[j],w[j]))
            a=mid*aa[j]-g[0]/2
            b=2*mid*bb[j]-(g[1].T*C*e[j])[0]/(2*C[j,j])
            Rp+=a*a/(K[j,j]+tau)+b*b*C[j,j]/(K[j,j]+tau+1/C[j,j])
        assert D>=4*Rp+2*high+2*Wbad
    assert high>0
    return (1 if err>0 else -1 if err<0 else 0,erralt!=0)


def verify():
    rows=[family(n,i) for n in range(2,7) for i in range(4)]
    count=0
    for k in range(1,33):
        a=M([[1+sp.I,k,0],[1,0,sp.I],[0,2,1]])
        b=M([[sp.I,0],[1,k],[1,1],[0,1]])
        c=b*b.H
        y=b*M([[1,k,0],[2,0,-sp.I]])*a
        source=a.H*a
        rank=rank_test(c,y,source,Q(1,3))
        assert rank['strong']==2 and rank['cost_rank']==2
        count+=1
    try:
        rank_test(zeros(1),M([[1]]),eye(1),1)
    except ValueError:pass
    else:raise AssertionError('accepted false kernel')
    assert inertia(M([[0,1,0],[1,0,0],[0,0,0]]))==(1,1,1)
    # The conditional Bernoulli event disproves division of (10) by phi.
    p=Q(1,1000)
    assert p*(1-p)/p==1-p>2*p
    return {'wick_chains':len(rows),'fixed_channel_masked':len(rows)//2,
            'nonzero_adjacent_costs':sum(int(ok) for _,ok in rows),
            'complex_singular_border_tests':count,'rare_event_ratio':'999/1000'}


if __name__=='__main__':print(verify())
