"""Local checks for WS452-469. Python 3.10+, standard library, no posterior sampling."""
from itertools import product
from math import sinh, cosh, cos, sin, sqrt, log, exp
from random import Random


def grids():
    transitions = 0
    for N in range(32, 2049):
        largest = 1 << ((N//32).bit_length()-1)
        prev = list(range(N+1))
        for j in range(1, largest.bit_length()):
            s = 2**j
            count = 32*largest//s
            pts = [k*N//count for k in range(count+1)]
            assert all(s <= b-a <= 2*s for a,b in zip(pts,pts[1:]))
            if s == 2:
                assert all(prev[x] == x for x in pts)
            else:
                assert pts == prev[::2]
            assert 16*(N-2*s+2) >= 15*N
            prev = pts
            transitions += 1
        assert len(prev)-1 <= 63
    return transitions


# Twice a unit quaternion in the binary tetrahedral group. No rounding.
one = (2,0,0,0)
units = list(product((-1,1), repeat=4))
units += [tuple(k*(i == j) for j in range(4)) for i in range(4) for k in (-2,2)]
rng = Random(9331281)


def mul(p,q):
    a,b,c,d = p
    x,y,z,t = q
    pre = (a*x-b*y-c*z-d*t, a*y+b*x+c*t-d*z, a*z-b*t+c*x+d*y, a*t+b*z-c*y+d*x)
    assert all(v%2 == 0 for v in pre)
    return tuple(v//2 for v in pre)


def inv(p):
    return (p[0],-p[1],-p[2],-p[3])


def along(seq):
    out = one
    for p in seq:
        out = mul(p,out)
    return out


def disk(n,m):
    # Each oriented cell gives two ways of traversing a corner.
    # Sweep the staircase, transporting the loop error by the *current* prefix.
    edge = {(i,j,d):rng.choice(units) for i in range(n+1)
            for j in range(m+1) for d in (0,1) if (i<n if d==0 else j<m)}
    def walk(path):
        i=j=0
        out=[]
        for d in path:
            out.append(edge[i,j,d])
            i += int(d==0)
            j += int(d==1)
        return along(out)
    path=[0]*n+[1]*m
    start=walk(path)
    acc=raw=one
    fee=count=0
    for j in range(m):
        for i in range(n-1,-1,-1):
            a=i+j
            assert path[a:a+2] == [0,1]
            p=walk(path[:a])
            uv=along([edge[i,j,0],edge[i+1,j,1]])
            vu=along([edge[i,j,1],edge[i,j+1,0]])
            ring=mul(inv(uv),vu)
            acc=mul(acc,along([p,ring,inv(p)]))
            raw=mul(raw,ring)
            path[a:a+2]=[1,0]
            assert mul(inv(start),walk(path)) == acc
            fee += 2-ring[0]
            count += 1
    assert count == n*m and 2-acc[0] <= count*fee
    return int(acc != raw)


def shells():
    # Changed edges cannot affect plaquettes outside Q, including at corners.
    tests = 0
    for n in range(2,9):
        for x in product(range(n+1),repeat=4):
            for a in range(4):
                if x[a] == n or any(x[b] in (0,n) for b in range(4) if b!=a):
                    continue
                for b in range(4):
                    if b!=a:
                        assert x[b]-1 >= 0 and x[b]+1 <= n
                        tests += 2
    return tests


def filt(T,s,x):
    c=sqrt(1+s)
    if x<s:
        v=sqrt(s-x)
        p=c*cosh(T*v)-v*sinh(T*v)
    else:
        v=sqrt(x-s)
        p=c*cos(T*v)+v*sin(T*v)
    return (p-c*exp(-c*T))/(1+x)


def tests():
    total = 0
    for T in (6,6.5,7,7.5,8):
        for s in (1.e-7,.01,.04,.0625,.1,.25,.5,1,2,3):
            c=sqrt(1+s)
            high=(1+exp(-c*T))**2
            H0=filt(T,s,0)
            last=H0**2
            for i in range(1001):
                x=s*i/1000
                q=(1+x)*filt(T,s,x)**2
                assert q <= last*(1+1.e-12)
                last=q
                x=s+10**(i/50-10)
                assert (1+x)*filt(T,s,x)**2 <= high*(1+1.e-12)
                total+=2
            # Simpson quadrature: check the sign of the derivative term in (468).
            for x in (0,s,2*s,7):
                def g(t):
                    return exp(-c*(T-t))*(cosh(t*sqrt(s-x)) if x<s else cos(t*sqrt(x-s)))
                n=2048
                val=sum((1 if i in (0,n) else 2 if i%2==0 else 4)*g(T*i/n)
                        for i in range(n+1))*T/(3*n)
                assert abs(val-filt(T,s,x)) < 2.e-9*max(1,abs(val))
            if T==7 and s in (.1,.25,1):
                r=high/(H0*H0)
                print(f"s={s:g} r={r:.11g} Q_low/d for K=10 >= {max(0,(1-10*r)/(1-r)):.11g}")
    return total


if __name__ == "__main__":
    assert all(mul(x,inv(x)) == one for x in units)
    assert all(mul(x,y) in units for x in units for y in units)
    print("grids N=32..2048, nested transitions",grids())
    print("checked incident plaquettes with multiplicity",shells())
    fails=sum(disk(n,m) for n in range(1,9) for m in range(1,9) for _ in range(4))
    assert fails>0
    print("256 exact disks, discrepancies if base paths omitted",fails)
    print("two-sided kernel samples",tests())
    print("1/sinh(7)^2",1/sinh(7)**2)
    print("log exponent",log(2)/log(4/3))
