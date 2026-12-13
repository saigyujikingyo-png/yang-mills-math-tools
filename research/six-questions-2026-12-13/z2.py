"""Two orientations of the same three-dimensional Z2 Wilson rectangle. Standard library."""
from functools import lru_cache
from fractions import Fraction as Q
from math import isqrt
from spectrum import require, dot, root, coarse, gram, gate, log_hi, outward
import json


def data(nx, ny):
    n = nx*ny
    require(2 <= nx <= 4 and ny == 2, "example only")
    def point(x,y):
        return x%nx + nx*(y%ny)
    directions = [(1,0),(0,1)]
    edges = [(point(x,y), point(x+dx,y+dy))
             for y in range(ny) for x in range(nx) for dx,dy in directions]
    def mask(ids):
        return sum(1<<i for i in ids)
    tree = [2*point(x,y) for y in range(ny) for x in range(nx-1)]+[1]
    chords = [i for i in range(2*n) if i not in tree]
    require(len(chords)==n+1, "tree size")
    def vector(j):
        return mask(e for i,e in enumerate(chords) if j>>i & 1)
    reps=[vector(j) for j in range(1<<len(chords))]
    gauges=[mask(i for i,(a,b) in enumerate(edges) if (g>>a ^ g>>b)&1)
            for g in range(0,1<<n,2)]
    require(len({v^w for v in reps for w in gauges})==1<<(2*n),"orbit partition")
    flux=[mask([2*point(x,y), 2*point(x,y)+1, 2*point(x+1,y)+1, 2*point(x,y+1)])
          for y in range(ny) for x in range(nx)]
    def val(v,z):
        return 1-2*((v&z).bit_count()&1)
    mag=[sum(val(v,z) for z in flux) for v in reps]
    # Two explicit loops, along the coordinate lines through (0,0).
    wx=mask([2*point(x,0) for x in range(nx)])
    wy=mask([2*point(0,y)+1 for y in range(ny)])
    tag=[int(val(v,wx)<0)+2*int(val(v,wy)<0) for v in reps]
    return reps, gauges, mag, tag


@lru_cache(None)
def lattice(nx, y):
    # y = exp(2 beta) an integer. Only 2 by 2 or 4 by 2 spatial examples.
    n=2*nx
    reps,gauges,m,labels=data(nx,2)
    K=len(reps)
    elec=[sum(y**(2*n-(a^g).bit_count()) for g in gauges) for a in reps]
    require(all((v+n)%4==0 for v in m),"integral half magnetism")
    mag=[y**((v+n)//4) for v in m]
    T=[[mag[i]*mag[j]*elec[i^j] for j in range(K)] for i in range(K)]
    return T,labels


def action(T,f):
    return [sum(a*b for a,b in zip(row,f,strict=True)) for row in T]


def square(T):
    return [[sum(a*b for a,b in zip(row,col,strict=True)) for col in T] for row in T]


def norm2(T):
    return sum(a*a for row in T for a in row)


def vec2(v):
    return sum(x*x for x in v)


def collatz(T,steps):
    # Collatz bounds on positive one-step eigenvalue, then Rayleigh for G_s.
    r=[1]*len(T)
    v=[]
    for j in range(steps+1):
        s=action(T,r)
        if j in (0,1,2,3,4,8,12,steps):
            hi=max(Q(b,a) for a,b in zip(r,s,strict=True))
            lo=min(Q(b,a) for a,b in zip(r,s,strict=True))
            v.append((j,lo**2,Q(vec2(s),vec2(r)),hi**2))
        r=s
    return v


def report_table(T,labels):
    m=max(labels)+1
    n=norm2(T)
    entries=[[0]*m for _ in range(m)]
    for i,row in enumerate(T):
        for j,t in enumerate(row):
            entries[labels[i]][labels[j]]+=t*t
    return [[Q(a,n) for a in row] for row in entries]


def twocuts(y):
    long0,lx=lattice(2,y)
    long=square(long0)
    short,ls=lattice(4,y)
    z=norm2(short)
    # Each slice has an unfixed common Z2 gauge. undo the tree gauge and Haar.
    # (2**(-2*n))^time y**(-3*n*time/2) multiplies each transfer trace.
    require(z==norm2(long),"two axes must give the same trace")
    time=collatz(short,16)
    space=collatz(long,16)
    gl=time[-1][2]/z
    gu=time[-1][3]/z
    xu=space[-1][3]/z
    xl=space[-1][2]/z
    require(gl<=gu and xl<=xu and xl>gu and gl>0, "separation")
    uniform=report_table(long,lx)
    upper=coarse(uniform)
    require(xl<=upper, "upper tag")
    require(all(sum(r)==Q(1,4) for r in uniform),"unbroken centre symmetry")
    return {"y":y,"trace":str(z),"gl":gl,"gu":gu,"xl":xl,"xu":xu,
            "short_trials":[[i,a/z] for i,_,a,_ in time],
            "long_loops":upper, "long_full":xu, "ratio_lower":xl/gu,
            "ratio_upper":xu/gl,"coarse_ratio":upper/gl,
            "log_ratio_full":log_hi(xu/gl),"log_ratio_loops":log_hi(upper/gl),
            "log_ratio_no_long_info":log_hi(1/gl)}


def tiny(y, half):
    T,L=lattice(2,y)
    a=T
    for _ in range(half-1):
        a=[[sum(a0*b0 for a0,b0 in zip(i,j,strict=True)) for j in T] for i in a]
    z=norm2(a)
    B=square(a)
    u=Q(norm2(B),z**2)
    bb=square(B)
    v=Q(sum(B[i][j]*bb[i][j] for i in range(len(B)) for j in range(len(B))), z**3)
    t=v/u**2-1
    require(0<=t and u<=1,"norm check")
    table=report_table(a,L)
    weights=list(map(sum,table))
    d=[]
    for i,w in enumerate(weights):
        pos=[m for m in range(len(L)) if L[m]==i]
        d.append(1-sum(B[m][n]**2 for m in pos for n in pos)/((z*w)**2))
    require(len(set(d))==1 and all(w==Q(1,4) for w in weights),"Z2 centre")
    rows=[[r/w for r in row] for row,w in zip(table,weights,strict=True)]
    g=gate(weights,d,tag_rows_upper=rows)
    # Newton identities for the exact fifth exterior mass
    power=B
    e=[Q(1)]
    traces=[]
    for j in range(1,6):
        traces.append(Q(sum(power[i][i] for i in range(len(B))),z**j))
        e.append(sum((-1)**(l+1)*traces[l-1]*e[j-l] for l in range(1,j+1))/j)
        if j!=5:
            power=[[sum(x*t for x,t in zip(r,s,strict=True)) for s in B] for r in power]
    require(traces[0]==1 and traces[1:3]==[u,v] and 0<=e[5]<=g['exterior_upper'],
            "exterior cancellation")
    require(u>=g["u_lower"] and t<=g["expJ_minus_one_upper"],"tag bound")
    return {"y":y, "n":2*half,"u":u,"Jexp_loss":t,"e5":e[5],
            "within_loss":d[0], "u_lower":g['u_lower'],
            "upper":g['expJ_minus_one_upper'],"triangle":g["triangle_bound"],
            "e5_upper":g["exterior_upper"],"coarse_top":coarse(table)}


def run():
    res={"box_2x4x2":[twocuts(y) for y in (2,3,5,15)],
         "box_2x2xn":[tiny(y,half) for y in (2,3,5,15,64) for half in (1,2,4,8)]}
    lattice.cache_clear()
    return outward(res)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
