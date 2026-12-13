"""按物理能量对指数多项式分段验下界，仅用整数与有理数。"""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, floor, factorial, comb, lcm
from pathlib import Path
import json
import sys
from rows import system, species

P=2**240
M=14
N=M+2
D=lcm(*[comb(N,k) for k in range(N+1)])
WEIGHTS=[[comb(j,k)*(D//comb(N,k)) for k in range(j+1)] for j in range(N+1)]


@lru_cache(maxsize=200000)
def exponential(z):
    """lo/P <= exp(z) <= hi/P，由 (1+x/n)^n 和 (1-x/n)^(-n) 给出。"""
    if z< -180:
        return 0,1
    assert -180<=z<=8
    p,q=z.as_integer_ratio()
    n=2**100
    lo=P+(P*p)//(n*q)
    hi=-((-P*n*q)//(n*q-p))
    for _ in range(100):
        lo=lo*lo//P
        hi=-((-hi*hi)//P)
    return lo,hi


def polynomial(parts, A, H, v):
    # F(E) = E*exp(vE)*residual(E)，E=A+H z.
    coef=[0]*(N+1)
    for s,a,b,c in parts:
        p0=a+A*(b+A*c)
        p1=H*(b+2*A*c)
        p2=H*H*c
        terms=[(j,t.numerator,t.denominator) for j,t in enumerate((p0,p1,p2)) if t]
        if not terms:
            continue
        theta=(v-s)*H
        u,w=theta.as_integer_ratio()
        lo,hi=exponential((v-s)*A)
        for k in range(M):
            for j,r,d in terms:
                coef[k+j]+=(r*(lo if r>=0 else hi))//d
            if u>=0:
                lo,hi=(lo*u)//((k+1)*w),-((-hi*u)//((k+1)*w))
            else:
                lo,hi=(hi*u)//((k+1)*w),-((-lo*u)//((k+1)*w))
        # Taylor 余项保留 z^M，在 A=0 时仍可除回 E。
        if u<=0:
            error=max(-lo,hi)
        else:
            high=exponential((v-s)*(A+H))[1]
            error=-((-high*u**M)//(w**M*factorial(M)))
        for j,r,d in terms:
            coef[M+j]+=(-abs(r)*error)//d
    if A==0:
        # 常数项 sum a_s=0 在转写时已核对。
        coef[0]=0
    return [sum(q*c for q,c in zip(row,coef)) for row in WEIGHTS]


def bound(poly, A, H, level=0):
    # 给 E*R(E) 的 Bernstein 下包络，以 E 的同阶系数作分母。
    if min(poly)>=0:
        return F(0)
    num=A.numerator*H.denominator*N
    inc=H.numerator*A.denominator
    denom=A.denominator*H.denominator*N
    bad=F(0)
    edge=F(0)
    for j,u in enumerate(poly):
        if u>=0:
            continue
        assert num+j*inc>0
        v=F(-u*denom,(num+j*inc)*D*P)
        bad=max(bad,v)
        if j==0 or j==N or (A==0 and j==1):
            edge=max(edge,v)
    if level>=15 or bad-edge <= F(1,10**17):
        return bad
    # 中点二分仅对有负系数的段执行。每次向下舍入。
    row=poly
    left=[row[0]]
    right=[row[-1]]
    for _ in range(N):
        row=[(x+y)//2 for x,y in zip(row,row[1:])]
        left.append(row[0])
        right.append(row[-1])
    return max(bound(left,A,H/2,level+1), bound(right[::-1],A+H/2,H/2,level+1))


def budget_one(shape, V):
    # 可先设 y<=1/20。其余情形已给 63/80。
    i,j=shape
    if j==0:return F(1,21)
    return (F(4,3) if i==0 else F(2))*(V-F(20,21))


def charge(groups, shape, volume):
    groups=[rows for rows in groups if rows]
    if not groups:
        return F(0),0
    assert all(sum(a for _,a,_,_ in rows)==0 for rows in groups)
    s0=min(s for rows in groups for s,_,_,_ in rows)
    s1=max(s for rows in groups for s,_,_,_ in rows)
    assert 0<s0<=320
    v=min(F(1),s0/2)
    error=max(sum(abs(a)+abs(b)+4*abs(c)/s0 for s,a,b,c in rows) for rows in groups)
    cost=volume*(1+3/v**4)*error/2**100
    unit=budget_one(shape,volume)
    low,high=F(0),F(4)
    total=0
    anchor=F(0)
    while low<max(F(8),320/s0):
        n=ceil(12*s1+1) if not low else 14
        step=(high-low)/n
        choices=[F(1)] if not low else [F(3)/low]
        if low==4:choices.append(F(1))
        outcomes={}
        for v in choices:
            loss=F(0)
            for rows in groups:
                for k in range(n):
                    A=low+k*step
                    poly=polynomial(rows,A,step,v)
                    loss=max(loss,bound(poly,A,step))
                total+=n
            outcomes[v]=loss
        if low==0:
            anchor=outcomes[F(1)]
        elif low==4:
            v=choices[0]
            one=unit*max(anchor,outcomes[F(1)])
            two=unit*anchor+volume*(1+3/v**4)*outcomes[v]
            cost+=min(one,two)
        else:
            v=choices[0]
            cost+=volume*(1+3/v**4)*outcomes[v]
        low,high=high,2*high
    assert low>=8
    return cost,total


def verify(path):
    assert __debug__
    data=json.loads(Path(path).read_text(encoding="utf-8"))
    n,r=data["n"],F(data["r"])
    assert type(n) is int and n>=1
    assert type(data["scale"]) is int and data["scale"]>0
    assert 1+F(7,10)+F(49,200)+F(343,6000)>2
    assert F(7,10)*240 < 180 and F(7,10)*100 < 80
    assert P==2**240 and M==14 and N==16
    out,rows=system(n,r)
    mixed_count=0
    for key,weight in data["dual"].items():
        assert type(weight) is int and 0<=int(key)<len(rows)
        label,row,eq,pad=rows[int(key)]
        z=F(weight,data["scale"])
        assert eq or z>=0
        mixed_count+=int(label[0]=="mixed" and z!=0)
        out=out-z*row-abs(z)*pad
    members=set(species(n))
    assert all(d in members for d,t in out.a)
    loss=F()
    total=0
    groups={}
    for d in sorted(members):
        data_d=[(t,a,b,c) for (e,t),(a,b,c) in out.a.items() if d==e]
        groups.setdefault(d[:2],[]).append(data_d)
    for shape,data_shape in groups.items():
        error,steps=charge(data_shape,shape,r**sum(shape))
        loss+=error
        total+=steps
    assert 1+loss>out.y
    result=min(F(63,80),F(3,4)*(1+(out.c-loss)/(1+loss-out.y)))
    print("rows",len(rows),"weights",len(data["dual"]),"mixed",mixed_count,
          "segments",total,"loss12",ceil(loss*10**12),"lower12",floor(result*10**12),flush=True)
    return result


if __name__ == '__main__':
    for path in sys.argv[1:]:
        verify(path)
