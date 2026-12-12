"""Rational verification of the first three radial-response coefficients."""
from math import isqrt
from itertools import groupby
from chaos import *


# Rounding here is on positive bounds, never on the wave moments themselves.
UNIT = 10**27


def root(x):
    assert x >= 0
    return F(1+isqrt(int(x*UNIT*UNIT)),UNIT)


def ceil(x):
    return F(-((-x*UNIT)//1),UNIT)


def rounded(x):
    return F(int(x*10**20),10**20)


def trial_data():
    stream = iter((ROOT/"waves.txt").read_text().splitlines())
    for name,degree_cut,spin,digits in (("ground",68,0,20),("tensor",80,2,20),("scalar",108,0,22)):
        assert next(stream).split() == [name,str(degree_cut),str(digits)]
        tags = basis(degree_cut,spin)
        bits = [(fischer(t,t).bit_length()-1)//2 for t in tags]
        common = max(bits)
        x,y,z = {},{},{}
        for t,offset in zip(tags,bits):
            a,b,c = map(int,next(stream).split())
            x[t],y[t],z[t] = a<<(common-offset),b<<(common-offset),c<<(common-offset)
        yield name,x,y,z
    assert next(stream,None) is None


def matrix(polys):
    # Fischer Gram on equal homogeneous blocks, no floating-point linear algebra.
    v = len(polys)
    total = [[0]*v for _ in range(v)]
    tags = set().union(*(p.keys() for p in polys))
    tags = sorted(tags,key=lambda t:(grade(t),t))
    for _,group in groupby(tags,grade):
        labels = list(group)
        block = [[p.get(t,0) for t in labels] for p in polys]
        for i,t in enumerate(labels):
            gram = [fischer(t,k) for k in labels]
            for j,row in enumerate(block):
                a = sum(x*y for x,y in zip(gram,row))
                for k in range(j+1):
                    total[j][k] += a*block[k][i]
    for i in range(v):
        for j in range(i):
            total[j][i] = total[i][j]
    return total


class Gram:
    def __init__(self,w,t,z):
        waves = [w,t,z]
        self.s = [mult(0,x) for x in waves]
        self.H = [h(x,2,1) for x in waves]
        normals = [1]*3+[4]*3+[32]*3
        g = matrix(waves+self.s+self.H)
        self.norm = g[0][0]
        assert self.norm > 0
        self.G = [[F(v,self.norm*normals[i]*normals[j]) for j,v in enumerate(row)]
                  for i,row in enumerate(g)]

    def __call__(self,a,b):
        return sum(x*y*self.G[i][j] for i,x in a.items() for j,y in b.items())

    def length(self,a):
        return root(self(a,a))


def boundX(a,b):
    # (3/2) X^2 <= b X + (13/8) a^2.
    x=ceil((b+root(b*b+F(39,4)*a*a))/3)
    assert F(3,2)*x*x >= b*x+F(13,8)*a*a
    return x


SPECTRAL = {
    "ground": (F("4.11671973485"),F("4.11671973489"),F("6.38")),
    "tensor": (F("6.0144991505"),F("6.0144991608"),F("6.4")),
    "scalar": (F("6.3863457"),F("6.38635831"),F("6.4")),
}


def check_state(name,w,t,z,detail=None):
    G = Gram(w,t,z)
    g,T,Z,sg,sT,sZ,hg,hT,hZ = ({i:1} for i in range(9))
    assert G(g,g)==1 and G(T,T)>0 and G(Z,Z)>0
    for left in (G.s,G.H):
        index = 3 if left is G.s else 6
        assert all(G.G[i][index+j] == G.G[j][index+i]
                   for i in range(3) for j in range(i))
    low,high,barrier=SPECTRAL[name]
    mu=G(g,hg)
    ell=rounded(mu)
    var=G(hg,hg)-mu**2
    sigma=root(var)
    assert 0 < var < F(1,10**10)
    assert F("4.12") < mu < barrier if name=="scalar" else 0<mu<barrier
    sep=barrier-mu
    gap=barrier-high
    if name=="scalar":
        assert mu-F("4.12")>sep and low-F("4.12")>gap
    err_e=ceil(var/sep+abs(mu-ell))
    assert 0<gap and ell-err_e > low and ell+err_e < high
    a=ceil(sigma/sep)
    assert a<F("0.00001")
    X=boundX(a,ceil(sigma+mu*a))
    residual=plus((ell.denominator,G.H[0]),(-32*ell.numerator,w))
    omega=root(F(inner(residual,mult(0,residual)),
                 4*(32*ell.denominator)**2*G.norm))
    assert boundX(1,high)<5
    J=ceil(abs(ell)*X+omega+5*err_e)
    Y=ceil((J+root(J*J+F(27,4)*a*X))/3)
    assert F(3,2)*Y*Y >= Y*J + F(9,8)*a*X

    # S = r^2, B = S-m0.  Use one common denominator for w,T,Z.
    m0=rounded(G(g,sg))
    Bg=plus((1,sg),(-m0,g))
    BT=plus((1,sT),(-m0,T))
    BZ=plus((1,sZ),(-m0,Z))
    p0=rounded(G(g,BT))
    Lg=plus((1,hg),(-ell,g))
    LT=plus((1,hT),(-ell,T))
    LZ=plus((1,hZ),(-ell,Z))
    E=plus((1,LT),(-1,Bg))
    D=plus((1,LZ),(-1,BT),(p0,g))
    tn,zn=G.length(T),G.length(Z)
    eps,f=G.length(E),G.length(D)
    PT=ceil(abs(G(g,T))+a*tn) # bound on |<Pw,T>|
    PZ=ceil(abs(G(g,Z))+a*zn)
    loss=a*a
    keep=1-loss
    cross_m=abs(G(Lg,T))+err_e*PT+a*eps
    err_m=ceil((abs(G(g,Bg))+2*cross_m+X*X+abs(m0)*loss)/keep)
    r4=G(sg,sg)
    err4=ceil((2*G.length(sg)*Y+Y*Y+r4*loss)/keep)

    # eta = T - (h-e)^dagger S Pw.  Remove the null component first.
    projected=ceil(eps+err_e*tn+Y+abs(m0)*a)
    orth=ceil(projected/gap)
    eta=ceil(orth+PT/keep)
    xeta=ceil(boundX(orth,ceil(high*orth+projected))+5*PT/keep)
    Aeta=ceil(projected+err_m)

    # Second order p = <Su, (h-e)^dagger Su>, allowing an indefinite inverse.
    p=2*G(T,Bg)-G(T,LT)-2*G(Lg,Z)
    err_p=ceil((2*(err_e*PZ+abs(p0)*loss+a*f+err_m*PT)
                + err_e*G(T,T) + eta*Aeta + abs(p)*loss)/keep)

    # Third order C. Dual residual eliminates the linear eta contribution.
    gamma0=G(T,BT)
    cross=G(E,Z)+p0*G(g,T)
    err_cross=ceil(eta*f+err_e*eta*zn+err_e*tn*zn+
                   a*G.length(plus((1,BZ),(-p0,T)))+err_m*PZ+abs(p0)*eta*a)
    gamma=gamma0-2*cross
    err_gamma=ceil((2*err_cross+xeta*xeta+abs(m0)*eta**2+
                    err_m*(tn+eta)**2+abs(gamma)*loss)/keep)
    result={"e":(ell,err_e),"m":(m0,err_m),"r4":(r4,err4),
            "p":(p,err_p),"gamma":(gamma,err_gamma)}
    diagnostics=dict(sigma=sigma,omega=omega,a=a,X=X,Y=Y,eps=eps,f=f,
                     tn=tn,zn=zn,PT=PT,PZ=PZ,eta=eta,xeta=xeta,err_cross=err_cross)
    if detail is not None:
        detail.update(G=G,ell=ell,m0=m0,p0=p0,loss=loss,keep=keep,J=J,
                      cross=err_cross,gamma=gamma,sT=G(sT,T),
                      wt=G(g,T),pterm=G(T,BT),cross0=cross,
                      err_cross_tail=err_cross-a*G.length(plus((1,BZ),(-p0,T))))
    return result,diagnostics


if __name__=="__main__":
    from time import perf_counter
    for name,w,t,z in trial_data():
        start=perf_counter()
        r,diag=check_state(name,w,t,z)
        print(name,"secs",perf_counter()-start,flush=True)
        print(" ".join("%s=%.5g"%(k,float(v)) for k,v in diag.items()),flush=True)
        for key,(v,e) in r.items():
            print(key,format(float(v),".16g"),format(float(e),".6g"),
                  format(float(v-e),".16g"),format(float(v+e),".16g"),flush=True)
