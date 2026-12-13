"""Short real-period cycles, one-sided three-halves inequality and strengthened cooling."""
from fractions import Fraction as F
from functools import lru_cache
from cycore import DEFAULT, Triangles
from fine_verify import check, low, high, sqrt0, sqrt1, ep, ln, up, down
from twoheight import last_step

q=F(7,4)
@lru_cache(None)
def multi():
    C2=last_step()
    out=[]
    # K is an upper bound for the sum including the first item.
    for k in range(13,25):
        K=F(k,10)
        prod3=((K-1)/2)**2
        for n in range(2,105):
            if C2*prod3**(n-1)*K**3<3:
                out.append((n,K))
                break
    check(out and all(n<=104 for n,K in out),"multi")
    return out

def exits(S,base):
    tests=[]
    for n in (1,2,3):
        # rational lower root of 1/55 by fixed bisection
        l=F(0);u=F(1)
        for _ in range(90):
            a=(l+u)/2
            if a**n< F(1,55):l=a
            else:u=a
        tests.append(((1-S/(1+l))/(base*(q*n)**3),'one'+str(n)))
    for n,K in multi():
        tests.append(((1-S/K)/(base*(8*n)**3),'multi'+str(n)+'@'+str(K)))
    value,label=max(tests)
    check(value>0,"no exit")
    return low(min(F(1,100),value)*F(99,100)),label

def preliminary(l,v,b1,B,D,repeat=14):
    # Independent Newton bounds of FINE §3. Skip if an auxiliary premise is absent.
    A=1-v*v
    if A<=B[2] or b1>=F(1,100):return D
    D=min(D,high((1-l*l+B[2])/2))
    J=lambda x:1+6*x*x+x**4
    z=4*l**3*(1-v)**2/J(v)
    Z=4*v**3*(1-l)**2/J(l)
    for _ in range(repeat):
        def triple(n):
            t=v**n+b1**n+(n-1)*D
            return high(B[n]*min(F(21,10),t+t*t/2))
        e=max(b1*b1,triple(2))
        if 81*e+F(201,100)**2/2>F(21,10):return D
        E4=550*e+11*triple(3)
        E5=1772*e+27*triple(3)
        s=3*triple(5)+E5+F(5,4)*(1+v)*(1+v*v)*E4
        w1=sqrt1(8*s/(15*(1+l)*(1+l*l)**2*(1-v)**2))
        w2=(Z+sqrt1(Z**2+F(8,3)*(3*triple(4)+E4)/J(l)))/2
        w=min(w1,w2)
        if w<z:w=min(w,2*E4/(3*J(l)*(z-w)))
        theta=min(D,high(2*w/(A-B[2])))
        if theta==D:break
        D=theta
    return D

def twin(l,v,b1,b2,b3,D):
    # Convexity of the first root forces d = O((1-v)^2 + sqrt(error)).
    E=F(3,2)*(v*v+D+b1*b1)**2*b1*b1+b1**3+(v**3+2*D+b1**3)*b3
    if b2<=(1-v)/2 and E<F(3,16)*l**3*(1-v)**2:
        K=(1+2*v+3*v*v)/(5-3*v*v)
        return min(D,high(K*(1-l)**2+sqrt1(E)))
    return D

def halves(l,v,b1,b2,D):
    if not (0<l<=v<1 and 0<=b1<F(1,100)):return D
    lower=sqrt0(l)
    upper=sqrt1(v)
    if upper>=1 or lower<=0:return D
    for _ in range(6):
        A=1-v*v-D
        if A<=0:break
        s=v*v+D
        if s+b1*b1>F(201,100):break
        linear=l*(1-upper)**2/((1+v)*(1+v*upper))
        loss=F(3,8)*(1+v*v)**2*(1-l*l)*D/(l*lower*(1+l*lower)**3)
        if linear<=loss:break
        num=4*b1*sqrt1(b1)+(s+b1*b1)**2*b1**2+(1+v*upper)*sqrt1(s)*b2+3*b1**3
        d=min(D,high(num/(A*(linear-loss))))
        if d==D:break
        D=d
    return D



Z0=(F(7,8),F(15,16),F(9,10),F(4,5),F(3,4),F(2,3))
N0=(F(5,4),F(9,8),F(3,2),F(7,4))

def job(M,left,right,p=F(1,2),run=False,maxleaves=40000,stages=3,js=DEFAULT, 
        Z=Z0,N=N0,refine=6):
    check(type(M)==int and M>=6 and F(1,3)<p<=F(1,2) and
          all(type(z)==F for z in (left,right,p)) and 0<=left<right<=1,"geometry")
    if (1/p-1)*up(right,M/q-1)<F(1,55):return dict(exit='direct',rule='first')
    def cutoff(x):
        a=p*(1+x)
        y=1+x*x-p*(1+x)**2
        check(a*a>=(1-p)*y,"cutoff")
        return high(y/(a+sqrt0(a*a-(1-p)*y)))
    b=max(cutoff(left),cutoff(right))
    check(0<=b<1 and 2*p*(1+left+b)>b and all(
        p*(1+x+b)**2>=1+x*x+b*b for x in (left,right)),"tail")
    if up(right,M/q)+up(b,M/q)<F(1,55):return dict(exit='direct',rule='first+tail')
    # Original ordered two-point entropy seed. Keep the negative term of the leading pair.
    G=F(3892,1000)
    y=up(right,M/q)
    if (y<1 and q*ln(1+y)[1]-ln(1+right**M)[0]+q*up(b,M/q)
        <q*ln(1+ep(-G)[0])[0]-ln(1+ep(-q*G)[1])[1]):
        return dict(exit='direct',rule='renyi')
    S=1+up(right,M)+up(b,M)
    r=F(1,M)
    g=high(ln(min(1/p,1+right+b))[1]/(1-r*r))
    l=low(left**M)
    v=high(right**M)
    def tail(k,z=F(1)):
        a=(k-r)/(1-r)
        if a>1:a=1/a
        check(a>0 and M*z*a>=1 and k>=a,"tail power")
        return up(b,M*z*a,z*(1-a)*g)
    B={i:tail(i) for i in (1,2,3,4,5) if i<=M-1}
    B[1]=high(b**M)
    if right==1:
        t=F(7,8)
        def H4(i):
            a=(i*t-r)/(1-r)
            if a>1:a=1/a
            check(M*t*a>=1,"H4")
            return up(b,M*t*a,t*(1-a)*g)
        check(S<=F(129,64) and 3*max(H4(i) for i in (1,2,3))*2**110<=1 
              and 3*H4(5)*2**50<=1,"last interval")
        return dict(exit='multi104',rule='H4')
    check(0<l<=v<1 and 1 in B and B[1]<F(1,100),"heads")
    cap,label=exits(S,F(1))
    candidates=[]
    for z in Z:
        check(type(z)==F and r<z<1,"anchor")
        L=1/(1-z*z)
        capz=cap*z/(1+L+L*L)
        W=tail(z)
        for n in N:
            check(type(n)==F and 1<n<=2,"extrapolation")
            root=down(l,n*(1-z))
            u=up(v,z*(n-1))
            if root<=0 or u>=1:continue
            a=1/root
            error=(z*a*up(B[1],n)+tail(n,z)+n*u*W)
            coeff=z*(a-1)+F(200,297)*z*n*(1-u)
            cand=low((capz*n*(1-u)-error)/coeff)
            candidates.append((cand,z,n))
    goal,z,n=max(candidates)
    check(0<goal<=F(1,100),"clipping")
    D=preliminary(l,v,B[1],B,min(high(2*r*g),high((1-l*l+B[2])/2)))
    res=dict(exit=label,z=str(z),n=str(n))
    if D<=goal:return dict(**res,rule='newton')
    for k in range(refine):
        tmp=twin(l,v,B[1],B[2],B[3],D)
        new=halves(l,v,B[1],B[2],tmp)
        if new==D:break
        D=new
    if D<=goal:return dict(**res,rule='halves')
    if not run:
        return dict(**res,rule='open',l=l,v=v,D=D,goal=goal,B2=B[2])
    J={i:tail(F(i,16)) for i in (16,*js)}
    trial=Triangles(l,v,goal,D,J,js)
    return dict(**res,rule='cycle',**trial.prove(maxleaves,stages))
