"""Independent sign audit by exact two-angle integration, without contour shifts."""
from bounds import Q, ex, z, pi, factorial, down, report
from math import comb, lcm
from functools import lru_cache

N=128
k=45
common=factorial(N+1)*2**N
den=lcm(*range(1,2*(N+k+2)+1))**2

@lru_cache(None)
def trig(A,B,m):
    # cos F = h(theta) sin(theta) sin(m theta), WITHOUT the normalization Z.
    # Taylor to total degree N after the exact S^2 azimuthal average.
    assert A*A+B*B in (0,169)
    f=[0]*(N+1)
    for r in range(N//2+1 if B else 1):
        for a in range(N-2*r+1 if A else 1):
            q=factorial(N+1)//(factorial(a)*factorial(2*r+1))*A**a*B**(2*r)
            for i in range(r+1):
                f[a+2*i]+=q*comb(r,i)*(-1)**i
    c=[0]*(N+m+2)
    # denominator 2*common, for cos((m-1)theta) - cos((m+1)theta)
    for a,v in enumerate(f):
        if not v:continue
        for i in range(a+1):
            u=v*comb(a,i)*2**(N-a)
            c[abs(m-1+a-2*i)]+=u
            c[abs(m+1+a-2*i)]-=u
    return [(j,x) for j,x in enumerate(c) if x]

@lru_cache(None)
def kernel(i,j):
    # Integral sign(phi-theta) cos(i theta) cos(j phi) on [0,pi]^2.
    if (i+j)%2==0:return 0
    if i==0:return -4*(den//(j*j))
    return 2*(den//((i+j)*i)+den//((i-j)*i))

def integral(x,y):
    return sum(a*sum(b*kernel(i,j) for j,b in y) for i,a in x)

def verify():
    pool=((0,0),(13,0),(-13,0),(0,13),(5,12),(-5,12),(12,5),(-12,5))
    for i in range(N+k+2):
        for j in range(N+k+2):
            assert kernel(i,j)==-kernel(j,i)
    err=ex(13)[1]*Q(39,N+1)**(N+1)
    err=2*k*(k+1)*err*(2*ex(13)[1]+err)
    assert err<Q('1e-50')
    rows=[]
    for i,x in enumerate(pool):
        for y in pool[i:]:
            num=(integral(trig(*x,k+1),trig(*y,k))-
                 integral(trig(*x,k),trig(*y,k+1)))
            q=Q(num,den*common**2)
            zx,zy=[z(13) if any(a) else (1,1) for a in (x,y)]
            lo=(q/pi()[1]**2-err)/(zx[1]*zy[1])
            hi=(q/pi()[0]**2+err)/(zx[0]*zy[0])
            assert lo>Q('1e-11') and hi-lo<Q('1e-40')
            rows.append((lo,x,y))
    report(dict(pairs=len(rows),order=k,degree=N,minimum=down(min(rows)[0],16),
                maximum=down(max(rows)[0],12),min_pair=min(rows)[1:],denominator='pi^2 Z0 Z1',
                orientation='sgn(t-u)',method='real cosine integral'))
if __name__=='__main__':
    verify()
