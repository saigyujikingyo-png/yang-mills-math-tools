"""Second certificate checker for CYCLE. No imports from the search programs.
Real interval endpoints use 42 fractional exponent bits. The inner checker
uses one rounded sixteenth root raised to an integer power on an independent
grid. All hints, including the two starting cuts, must pass independently.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, isqrt, factorial
from pathlib import Path
import json
import argparse

def need(x,note):
    if not x:raise ArithmeticError(note)

ROOT=Path(__file__).resolve().parent
S=10**54
def upp(x):return F(-int((-x*S)//1),S)
def dwn(x):return -upp(-x)
def sqlo(x):return F(isqrt(int(x*S*S)),S)
def sq(x):return sqlo(x)+F(1,S)
def ex(x):
    need(0<=x<=7,"exponential domain")
    l=h=y=z=F(1)
    for i in range(1,90):
        y=dwn(y*x/i);z=upp(z*x/i)
        l+=y;h+=z
    need((7**90)*2*S<factorial(90),"exp remainder")
    return l,h+F(1,S)
def log1(x):
    need(0<=x<=1,"log domain")
    r=x/(2+x)
    a=b=F(0)
    p=q=F(2)*r
    for i in range(1,142,2):
        a+=p/i;b+=q/i
        p=dwn(p*r*r)
        q=upp(q*r*r)
    return dwn(a),upp(b+2*q)
@lru_cache(None)
def pw(x,y,down=False):
    need(0<=x<=1 and y>=0,"pow")
    k=(y*2**42).__ceil__() if down else int(y*2**42)
    n,frac=divmod(k,2**42)
    v=x**n
    for i in range(41,-1,-1):
        if frac==0:break
        x=(sqlo if down else sq)(x)
        if frac&(1<<i):
            v=(dwn if down else upp)(v*x);frac-=1<<i
    return v

q=F(7,4)
def initial(c,boxes):
    cid,name=c['id'],c['rule']
    l=F(c['left']);u=F(c['right'])
    need(0<=l<u<=1,"base")
    if name=="first":
        need(55**7*u**29<1,"first")
        return
    b=upp((1-sqlo(l))**2)
    need(0<b<1 and all((1+x+b)**2>=2*(1+x*x+b*b) for x in (l,u)),"tail")
    if name=="first+tail":
        need(55*(pw(u,F(36,7))+pw(b,F(36,7)))<1,"direct")
        return
    if name=="renyi":
        y=pw(u,F(36,7))
        G=F(973,250)
        lhs=q*(log1(y)[1]+pw(b,F(36,7)))-log1(u**9)[0]
        rhs=q*log1(1/ex(G)[1])[0]-log1(1/ex(q*G)[0])[1]
        need(lhs<rhs and q*(G-F(388866,100000))>F(331,100000),"renyi")
        return
    v,w=l**9,u**9
    g=upp(log1(min(F(1),u+b))[1]*81/80)
    def tail(i,j=F(1)):
        i=F(i)
        a=(9*i-1)/8
        a=min(a,1/a)
        need(9*j*a>=1 and i>=a,"tail premise")
        return upp(pw(b,9*j*a)*ex(j*(1-a)*g)[1])
    S0=1+w+b**9
    if name=="H4":
        tau=F(7,8)
        need(S0<=F(129,64) and all(3*tail(n*tau,tau)*2**k<1
                for n,k in ((1,110),(2,110),(3,110),(5,50))),"H4")
        return
    z,n=F(c['z']),F(c['n'])
    need(F(1,9)<z<1 and 1<n<=2 and 0<v<=w<1,"columns")
    B={i:tail(i) for i in range(1,6)}
    p=B[1]
    need(p<=F(1,100) and B[2]<1-w*w,"two heads")
    D=min(2*g/9,(1-v*v+B[2])/2)
    # Sharper Newton remainder than the search, using the actual powers of B1.
    def J(r):return 1+6*r*r+r**4
    def triple(j):
        s=w**j+(j-1)*D+p**j
        return upp(B[j]*min((2+p)**2/2,s+s*s/2))
    for _ in range(22):
        e3=triple(2)
        h3=(F(201,50)*p**3+13*p*p+3*e3)/2
        h4=(F(201,50)*p**4+34*p*p+11*e3)/2
        h5=(F(201,50)*p**5+130*p*p+27*e3)/2
        if max(h3,h4,h5)+(2+p)**2/2>F(21,10):break
        err4=67*p**3+25*h3+11*triple(3)+19*p**4+7*h4
        err5=232*p**3+84*h3+27*triple(3)+19*p**5+7*h5
        rad=4*v**3*(1-w)**2/J(w)
        hi=4*w**3*(1-v)**2/J(v)
        A=(3*triple(5)+err5+F(5,4)*(1+w)*(1+w*w)*err4)*8
        W=min(sq(A/(15*(1+v)*(1+v*v)**2*(1-w)**2)),
              (hi+sq(hi**2+F(8,3)*(3*triple(4)+err4)/J(v)))/2)
        if W<rad:W=min(W,2*err4/(3*J(v)*(rad-W)))
        Z=upp(2*W/(1-w*w-B[2]))
        if Z>=D:break
        D=Z
    for _ in range(48):
        old=D
        e=F(3,2)*(w*w+D+p*p)**2*p*p+p**3+(w**3+2*D+p**3)*B[3]
        if 2*B[2]<=1-w and 16*e<3*v**3*(1-w)**2:
            # Solve the actual positive quadratic root in C5.
            t0=(1+2*w+3*w*w)*(1-v)**2
            t1=5-3*w*w
            D=min(D,upp((t0+sq(t0*t0+8*t1*e))/(2*t1)))
        k0=v*(1-sq(w))**2/((1+w)*(1+w*sq(w)))
        k1=3*(1+w*w)**2*(1-v*v)*D/(8*v*sqlo(v)*(1+v*sqlo(v))**3)
        if k0>k1 and D<1-w*w:
            y=w*w+D
            cost=4*p*sq(p)+(y+p*p)**2*p*p+(1+w*sq(w))*sq(y)*B[2]+3*p**3
            D=min(D,upp(cost/((1-w*w-D)*(k0-k1))))
        if D>=old:break
    if name=="cycle":
        H,U=map(lambda x:F(x,10**30),boxes[str(cid)])
        U*=1+F(1,10**10)
        need(D<=U and H>0 and U>H,("starting rectangle",cid))
    else:
        need(name in ("newton","halves"),"unknown method")
        H=D
    need(0<H<F(1,100),"size")
    # Verify that any d <= H gives the claimed exit, directly at target K.
    y=pw(w,z*(n-1))
    a=1/pw(v,n*(1-z),down=True)
    err=(z*(a-1)*H+z*a*pw(p,n)+tail(n,z)+n*y*tail(z))/(n*(1-y))
    fac=1/(1-z*z)
    cost=(1+fac+fac*fac)*(F(200,297)*H+err/z)
    out=c['exit']
    if out.startswith("one"):
        k=int(out[3:])
        den=1-cost*(k*q)**3
        need(k in (1,2,3) and den>0 and (S0/den-1)**k*55<1,"one exit")
    else:
        i,t=out.removeprefix("multi").split("@")
        k=int(i);K=F(t)
        M2=8**3*(2**9*4**3*comb(54,9))**3
        need(2<=k<=104 and 1<K<3 and S0<K*(1-cost*(8*k)**3)
              and M2*((K-1)/2)**(2*k-2)*K**3<3,("multi exit",cid))
    if name=="cycle":
        js=(17,19,21,23,26,29,32,36) if l<F(55,100) else (18,21,24,27,32,38,44)
        return (v,w,H,U,js,{i:tail(F(i,16)) for i in (16,*js)})

B=192
U=1<<B

def upper(n,d):
    if d<=0:raise ArithmeticError("nonpositive divisor")
    return -((-n)//d)

@lru_cache(maxsize=48000)
def sixteenth(x):
    # floor[2^B (x/2^B)^(1/16)] by one 16th root before powering.
    if x<0:raise ArithmeticError("negative root")
    return isqrt(isqrt(isqrt(isqrt(x<<(15*B)))))

@lru_cache(maxsize=310000)
def bracket(x,j):
    if j==0:return U,U
    need(0<j<=48 and x>=0,"power")
    if j==16:return x,x
    y=sixteenth(x)
    r=B*(j-1)
    return (y**j>>r,-((-(y+1)**j)>>r))

def angle(y,a,j):
    # y=z_i, a=d_i. Compute one endpoint enclosed in both directions.
    z0,z1=bracket(y,j)
    w0,w1=bracket(y+a,j)
    b0,b1=bracket(U-a,j)
    den=a*j
    return ((U+z0-w1-b1)*(16*U)//den,
            upper((U+z1-w0-b0)*16*U,den))

class VerifyTree:
    def __init__(self,v,w,d,D,js,t):
        self.begin=(int(v*U),-int((-w*U)//1),int(d*U),-int((-D*U)//1))
        self.js=js
        self.mass={j:-int((-z*U)//1) for j,z in t.items()}
        self.a0={i:U if i==32 else min(U,((i*i-256)*U)//(32*i)) for i in js}
        self.b0={i:max(U,(i-16)*U//16) for i in js}
        self.p={i:bracket(self.mass[16],i)[1] for i in js}
        self.pairs=[(i,j)for i in js for j in js if i!=j]

    def check_leaf(self,cell,stage,kind,cycle):
        l,u,h,t=cell
        J=self.js
        f={j:bracket(l,j)[0] for j in J}
        g={j:bracket(u,j)[1] for j in J}
        a,b=self.a0,self.b0
        for level in range(stage+1):
            R={i:a[i]*h//U for i in J}
            T={i:upper(b[i]*t,U) for i in J}
            need(all(0<R[i]<=T[i]<U for i in J),"invalid d_i")
            edges=self.pairs
            if level==stage and kind!='x':
                # Only three vertices matter for this witness.
                edges=[(i,j) for i in cycle for j in cycle if i!=j]
            L={};H={};A={};E={};N={};P={}
            for i,j in edges:
                H[i,j]=angle(f[i],R[i],j)[1]
                L[i,j]=angle(g[i],T[i],j)[0]
                need(H[i,j]>0,"nonpositive numerator bound")
                P[i,j]=bracket(g[i]+T[i]+self.p[i],j-16)[1]
                A[i,j]=upper(P[i,j]*self.p[i],U)
                N[i,j]=upper(bracket(g[i]+T[i],j-16)[1]*self.mass[i],U)
            for i,j in edges:E[i,j]=upper((A[i,j]*j+N[j,i]*i)*U,j*h)
            if level==stage and kind!='x':break
            aa,bb=a.copy(),b.copy()
            for i,j in edges:
                if L[i,j]<=0:continue
                aa[j]=max(aa[j],(L[i,j]*a[i]-E[i,j]*U)*j//(i*H[j,i]))
                bb[i]=min(bb[i],upper(H[j,i]*b[j]*i+j*E[i,j]*U,j*L[i,j]))
            if any(aa[i]>bb[i]for i in J):return True
            a,b=aa,bb
        if kind=='x':return False
        mult=1
        for _ in range(3):
            i,j,k=cycle
            cycle=(j,k,i)
            if kind=='t':
                value=(L[i,j]*a[i]-E[i,j]*U)*U//(a[i]*H[j,i])
            else:
                # Combine the original phi comparison with a monotone ratio at one corner.
                z=(L[i,j]*R[i]-A[i,j]*U)*U//(R[i]*H[i,k])
                if L[i,k]>0:
                    den=L[i,k]
                    if 2*T[i]+g[i]<=U and min(j,k)<=32:
                        y0,r0=(f[i],R[i]) if j>k else (g[i],T[i])
                        direct=angle(y0,r0,j)[0]*U//angle(y0,r0,k)[1]
                        z=max(z,direct-upper(A[i,j]*U*U,R[i]*den))
                else:den=H[i,k]
                M=self.mass[i]
                low=max(0,bracket(max(0,f[i]+R[i]-M),j-16)[0]
                          -upper(16*bracket(M,j-16)[1],j))
                value=min(z,(z*den*R[i]+U*low*M)//(den*R[i]+M*P[i,k]))
            if value<=0:return False
            mult*=value
        return mult>U**3

    def verify(self,line,rowid):
        stack=[self.begin]
        cur=0
        count=0
        while stack:
            cell=stack.pop()
            l,u,h,t=cell
            ch=line[cur]
            cur+=1
            if ch=="v":
                mid=(l+u)//2
                need(l<mid<u,"horizontal cut")
                stack.extend([(mid,u,h,t),(l,mid,h,t)])
            elif ch=="d":
                mid=isqrt(h*t)
                need(h<mid<t,"vertical cut")
                stack.extend([(l,u,mid,t),(l,u,h,mid)])
            else:
                need(ch in ('x','t','j'),"unknown witness")
                step=int(line[cur])
                cur+=1
                need(0<=step<=5,"unknown refinement")
                cycle=None
                if ch!='x':
                    cycle=tuple(self.js[int(m)] for m in line[cur:cur+3]);cur+=3
                    need(len(set(cycle))==3,"repeated vertex")
                need(self.check_leaf(cell,step,ch,cycle),
                     ("independent failure",rowid,count,ch,step,cycle))
                count+=1
        need(cur==len(line),"unparsed suffix")
        return count

def run(ids=None):
    cuts=json.loads((ROOT/"cut-values.json").read_text())
    tab=json.loads((ROOT/"cycle-results.json").read_text())
    pf={int(k):v for k,v in [line.split() for line in (ROOT/"cycle-proof.txt").read_text().splitlines()]}
    edge=F(0)
    trees=set();rows=pieces=0
    for i,c in enumerate(tab):
        need(i==c["id"] and F(c["left"])==edge,"coverage")
        edge=F(c["right"])
        if c['rule']=='cycle':trees.add(i)
        if ids is not None and i not in ids:continue
        bounds=initial(c,cuts)
        if bounds:
            n=VerifyTree(*bounds).verify(pf[i],i)
            need(n==c["leaves"],"count")
            pieces+=n
        rows+=1
    need(edge==1 and rows>0 and trees==set(pf)==set(map(int,cuts)),"incomplete")
    return dict(cover_rows=rows,terminal_boxes=pieces,bits=B)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("ids",type=int,nargs="*")
    a=p.parse_args()
    print(json.dumps(run(a.ids or None)))
