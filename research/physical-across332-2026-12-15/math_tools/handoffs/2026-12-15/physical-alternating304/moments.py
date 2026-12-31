"""Integer-only enclosures of the infinite Z^4 path constants.
The floating headings in paths.py are independent diagnostics."""
from fractions import Fraction as F
from math import comb

def mul(u, v):
    z = [0]*(len(u)+len(v)-1)
    for i, a in enumerate(u):
        if a:
            for j, b in enumerate(v):
                z[i+j] += a*b
    return z

def divone(u):
    z = [u[0]]
    for a in u[1:]:
        z.append(z[-1]+a)
    assert z.pop() == 0
    return z

def build(m):
    # (1-T_m)/(1-x); square and multiply once more.
    t, s = [1], [0,1]
    for _ in range(1,m):
        z = [0]+[2*a for a in s]
        for j, a in enumerate(t):
            z[j] -= a
        t, s = s, z
    s[0] -= 1
    f = divone([-a for a in s])
    assert sum(f) == m*m
    h = mul(f, mul(f, f))
    assert sum(h) == m**6
    n = len(h)-1
    denom = m**6 << (3*n)
    # use common denominator for R=F^3, G=(1-R)/q.
    r = [a << (3*(n-i)) for i, a in enumerate(h)]
    h[0] -= m**6
    g = [a << (3*(n-1-i)) for i, a in enumerate(divone([-a for a in h]))]
    assert [denom] + [0]*n == [a+b for a,b in zip(r,mul(g,[8,-1]))]
    return r, g, denom

def two(n, r=0, d=0):
    if (n+r+d)%2 or n < abs(r)+abs(d):
        return 0
    return comb(n,(n+r+d)//2)*comb(n,(n+r-d)//2)

def reduce(coeff, arr):
    n=len(coeff)
    return [sum(coeff[j+i]*comb(j+i,i)*arr[j] for j in range(n-i)
                if arr[j]) for i in range(n)]

def axis(n,j):
    return 0 if n<abs(j) or (n+j)%2 else comb(n,(n+j)//2)

def heading(s,t=12):
    a=10**t*s.numerator//s.denominator
    return f"{a//10**t}.{a%10**t:0{t}d}"

def enclose(m):
    r, g, den = build(m)
    n = len(g)
    z = [two(j) for j in range(n+1)]
    err = F(sum(a*b for a,b in zip(reduce(r,z),z)),2*den)
    # planar g then apply q0+q1
    p = mul(reduce(g,z), [4,-1])
    def line(y):
        u = reduce(p,[axis(j,y) for j in range(n+1)])
        return [F(sum(u[i]*axis(i,k) for i in range(k,n+1,2)), den)
                for k in range(n+1)]
    a,b=line(0),line(1)
    assert abs(a[0]-F(1,2))<=err and abs(a[1]-b[0])<=err
    assert min(abs(x)+2*err-abs(y) for x,y in zip(a,b))>=0
    delta=[x*x-y*y for x,y in zip(a,b)]
    # |sum (delta-hat minus delta)| <= e*(4/12+2ne) away from zero
    # including infinity by hat=0 outside 0..n. At zero use exact a0.
    d=F(1,4)-b[0]**2
    e0=err*(F(1,6)+err)
    e=err*(F(1,3)+2*n*err)
    print("degree", n, "cell error <",heading(err+F(1,10**12)))

    z = []
    for sgn, label in ((-1,'alternating'),(0,'diagonal'),(1,'constant')):
        mid = 4*(d+2*sum(sgn**j*delta[j] for j in range(1,n+1)))
        rad = 4*(e0+abs(sgn)*2*e)
        z.append((mid-rad,mid+rad))
        print("four times",label,">",heading(mid-rad),"<",heading(mid+rad+F(1,10**12)))
    assert z[0][1] < z[1][0] and z[1][1] < z[2][0]
    margin = 2*(delta[1]-2*delta[2]+delta[3])-4*e
    assert margin>0
    print("margin >",heading(margin))
    return z, margin

if __name__=="__main__":
    enclose(48)
    z,b = enclose(216)
    for (lo,hi),(x,y) in zip(z,[(9470137424,9470137446),(9810250771,9810250776),
                                 (10166126514,10166126535)]):
        assert F(x,10**10)<lo<hi<F(y,10**10)
    assert b>F(8306379,10**9)
