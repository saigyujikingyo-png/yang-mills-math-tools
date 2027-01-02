"""TW1--3. Exact two-state path enumeration; rational enclosures for radicals."""
from fractions import Fraction as F
from itertools import product
from math import prod, isqrt, comb
from functools import lru_cache


def check(ok,tag):
    if not ok:
        raise ArithmeticError(tag)


@lru_cache(None)
def sqrt_bounds(z):
    check(z >= 0, "square")
    den=1<<90
    l=isqrt(int(z*den*den))
    return F(l,den), F(l+int(l*l<z*den*den),den)


def run(base,L):
    r=range(2)
    M=[[[1,0],[0,1]]]
    for _ in range(4*L):
        M.append([[sum(M[-1][a][i]*base[i][b] for i in r) for b in r] for a in r])
    z=lambda k:sum(M[k][i][i] for i in r)
    Z=z(4*L)
    def ratio(p,k,d):
        v,w,x,y=p[0],p[2*L],p[k*d],p[(2*L-k)*d]
        return F(M[k][v][x]*M[k][w][y],M[k][v][y]*M[k][w][x])
    paths=[]
    for p in product(r,repeat=4*L):
        weight=F(prod(base[p[i-1]][p[i]] for i in range(4*L)),Z)
        uv=[]
        for k in range(1,L+1):
            R=ratio(p,k,1)*ratio(p,k,-1)
            uv.append((R-1)/(R+1))
        paths.append((weight,uv,p))
    check(sum(w for w,_,_ in paths)==1,"normalization")
    S=[]
    for k in range(1,L+1):
        low=high=odd=single=U2=dual=aug=F(0)
        for w,U,p in paths:
            u=U[k-1]
            a,b=sqrt_bounds(1-u*u)
            low+=w*a
            high+=w*b
            R=ratio(p,k,1)
            single+=w*sqrt_bounds(1-((R-1)/(R+1))**2)[0]
            U2+=w*u*u
            g=F(2,3)*u
            h=U[0]
            dual+=w*(1-g*h)/sqrt_bounds(1-g*g)[0]
            aug+=w*sqrt_bounds(1-h*h)[0]
            odd+=w*(2*g*h-g*g)
        check(aug<=high and low<=dual and odd<=U2,"path brackets")
        check(1-U2<=high and low**2<=1-U2,"Brier")
        check(single**2<=high and low<=single+F(1,1<<90),"one arc")
        S.append(U2)
        # Compute A_k/A_L directly from three-slice swapped masses.
        lo=hi=F(0)
        for v,w in product(r,repeat=2):
            a=b=F(0)
            for x,y in product(r,repeat=2):
                q=M[2*L-2*k][x][y]
                l,h=sqrt_bounds(M[k][v][x]*M[k][w][x]*M[k][v][y]*M[k][w][y])
                a+=l*q
                b+=h*q
            lo+=a*a/Z
            hi+=b*b/Z
        check(max(lo,low)<=min(hi,high) and hi-lo<F(1,10**23),"doubling")
    check(S[-1]==0,"opposite")
    for i in range(L):
        for j in range(i+1,L):
            gain=F(0)
            moment=[F(0)]*4
            for w,U,_ in paths:
                x,y=U[i],U[j]
                gain+=w*(x-y)**2
                for m in range(1,5):
                    rem=x**(2*m)-y**(2*m)-2*m*y**(2*m-1)*(x-y)
                    check(rem>=0,"Bregman")
                    moment[m-1]+=w*rem
            check(gain==S[i]-S[j],"sparse energy")
            check(sum(F(comb(2*m,m),4**m*(2*m-1))*moment[m-1]
                      for m in range(1,5))<=1,"moment budget")
    return len(paths)


if __name__=="__main__":
    total=sum(run([[a,b],[b,c]],L) for a,b,c,L in [(3,1,2,3),(1,1,1,2),(5,2,4,2)])
    print("TW PASS |",total,"exact paths | doubling, one arc, sparse posterior energy, brackets")
