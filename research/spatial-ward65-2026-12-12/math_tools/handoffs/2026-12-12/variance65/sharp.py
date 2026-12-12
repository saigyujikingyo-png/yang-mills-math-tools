"""Improved bounds for two conditioned projections and partial face observations."""
from fractions import Fraction as F
from math import factorial,comb
from walks import kernel,caps,walsh,ceilq
from visits import paid
from costs import f,magnetic,exception,sqrtceil,constants


def fsq(A,C):
    y=C/A
    assert 0<y<=16
    return ceilq(A*f(y)**2/y)


def face(b,k):
    # The observable after integrating k links of one elementary face.
    a=sqrtceil(f(9*b*b))
    top=bot=0
    for j in range(1,14):
        delta=(b/2)**j/factorial(j+1)
        rem=2*(3*b/2)**(j-1)/factorial(j+1)
        m=(j+1)**2*delta*rem**k
        top+=m*j/b
        bot+=m
    top+=m*j/b
    bot+=m
    assert F(15,14)**2*b/30*F(14,13)<F(1,2) and 3*b<30 and bot*a**k<1
    return ceilq(top/(1-bot*a**k))


def conditioned(b,verbose=False):
    q,o,pi,O=magnetic(b)
    A=ceilq(b*b*(4+12*o))
    H=f(16*b*b)
    B=ceilq(o*H)
    for _ in range(5):
        C=b**4*(16+96*o+24*q+96*O+24*B)
        B=min(B,fsq(A,C))
    U=ceilq(b*b*(3+6*o))
    V=b**4*(9+36*o+12*q+24*O)
    T=fsq(U,V)
    xs=[q,pi]+[min(pi,ceilq(face(b,k)**2*T*f(9*b*b)**(k-2))) for k in (2,3,4)]
    assert xs==sorted(xs,reverse=True) and 0<B<O<o<q
    if verbose:
        print('mag q o O B',*[float(r) for r in (q,o,O,B)],'faces',*[float(r) for r in xs])
    return q,o,O,B,xs


def repeat(ts,rho,h):
    signed=[64*sum(kernel(ts,nu)[2][d,d] for d in range(3)) for nu in range(8)]
    n=192 if h in (0,7) else 64
    coeff=65280 if h==0 else 10240 if h.bit_count()==1 else 0
    weight=(walsh(signed,h)-coeff*ts**8)/rho**2
    return ceilq(weight/6),ceilq(weight*10/(6*n))


def sharp(b,verbose=False,visits=True,pairs=False,matching=False,improve=False):
    t,rho,ts=constants(b)
    if improve:
        from vector import vector
        q,o,O,L,xs,Q=vector(b,verbose)
    else:
        q,o,O,L,xs=conditioned(b,verbose)
        Q=q
    alpha=L**2
    beta=(Q*O-alpha)/2
    gamma=(Q*Q-alpha-4*beta)/2
    delta=beta/2
    assert min(alpha,beta,gamma,delta)>0
    # Worst case among i,j=0,1,2 hits. k is the number of cross conflicts.
    bound={
          (0,0):(L*L,L*O,O*O,O*O,Q*O),
          (0,1):(L*O,O*O,Q*O),
          (0,2):(L*Q,),
          (1,1):(O*O,Q*O),
          (1,2):(O*Q,),
          (2,2):(Q*Q,),
    }
    for (i,j),vals in bound.items():
        for k,val in enumerate(vals):
            assert alpha+beta*(i+j)+gamma*((i==2)+(j==2))+delta*k>=val
    # Elementary versus a graph with two noncofacial singleton edges.
    seq=[q*min(O,xs[4-j]) for j in range(5)]
    a=seq[0]
    u=seq[1]-a
    v=max([F(0)]+[(seq[j]-a-u*j)/comb(j,2) for j in (2,3,4)])
    total=F(0)
    for j,(M,E,C,D) in enumerate(caps(t)):
        h=(1<<j)-1
        if visits:
            M,E=paid(t,rho,h)
            C,D=min(C,E),min(D,E)
        if pairs and not matching:
            from pairs import close_far
            C,D=close_far(t,rho,h)
        B,H=repeat(ts,rho,h)
        P=768*t**4 if j==0 else F(0)
        M-=P
        E-=P/48
        if matching:
            from matching import extended,triple_bound,face_mixed
            tighter,C,D,X=extended(Q,O,L,(alpha,beta,gamma,delta),(t,rho,ts,h),M,E,B,H,verbose)
        if matching and h:
            bnew,hnew=triple_bound(ts,rho,h,2)
            B,H=min(B,bnew),min(H,hnew)
        C-=P/192
        assert min(B,H,M,E,C,D)>=0
        # Pure faces: one equal face, twelve that share an edge, all others.
        pp=P**2*q*(q+12*xs[3]+179*xs[4])/192
        pg=2*P*(a*M+u*4*E+v*6*C)
        gg=alpha*M*M+4*beta*M*E+2*gamma*M*D+delta*M*M/4
        if matching:
            gg=min(gg,tighter)
            pg=min(pg,face_mixed(P,M,E,C,X,q,O,L,xs))
        # One leftover graph against the two preceding classes by (267).
        bg=2*B*M*(o*O+(q-O)*o/16)+2*B*E*O*(q-o)+2*M*H*o*(q-O)
        # Joint saturation forces a hit in either selected direction.
        bg+=2*(q-o)*(q-O)*min(M*H,B*E)
        assert all(4*(xs[4-j]-xs[4])<=j*(q-xs[4]) for j in range(5))
        bp=2*P*(B*q*xs[4]+H*q*(q-xs[4]))
        bb=B**2*q**2
        parts=[pp,pg,gg,bg,bp,bb]
        if verbose:
            print('charge',h,'parts',*[float(a) for a in parts])
        total+=comb(3,j)*sum(parts)
    hs0=exception(b)
    hs1=sqrtceil(total)
    p=(1+(hs0+hs1)**2)**-2
    if verbose:
        print('b',float(b),'hs0 hs1 p',*[float(a) for a in (hs0,hs1,p)])
    return hs0,hs1,p


def strengthened(b):
    return sharp(b,matching=True,improve=True)


def matched(b):
    return sharp(b,matching=True)


if __name__=='__main__':
    for b in map(F,['.706','.716','.726','.736','.746']):
        sharp(b,True)
