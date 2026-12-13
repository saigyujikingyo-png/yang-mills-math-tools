"""四轴积分、支撑线和混合偏导的精确有理行。每个核直接按物理能量书写。"""
from fractions import Fraction as F
from itertools import combinations_with_replacement as choose


def log_bounds(x):
    if x<1:
        a,b=log_bounds(1/x)
        return -b,-a
    if x>2:
        a,b=log_bounds(F(2))
        c,d=log_bounds(x/2)
        return a+c,b+d
    z=(x-1)/(x+1)
    value=sum(2*z**j/j for j in range(1,65,2))
    return value,value+2*z**65/(65*(1-z*z))


class Row:
    # 常数 + y 系数 + sum_(分量,s) (a/E + b + c E) exp(-sE).
    def __init__(self,constant=0,y=0,kernels=None):
        self.c=F(constant)
        self.y=F(y)
        self.a={} if kernels is None else kernels

    def __add__(self,other):
        if not isinstance(other,Row):
            return Row(self.c+other,self.y,self.a)
        data=dict(self.a)
        for key,(a,b,c) in other.a.items():
            x,y,z=data.get(key,(0,0,0))
            entry=a+x,b+y,c+z
            if any(entry):
                data[key]=entry
            else:
                data.pop(key,None)
        return Row(self.c+other.c,self.y+other.y,data)

    __radd__=__add__

    def __mul__(self,k):
        if k==0:
            return Row()
        return Row(k*self.c,k*self.y,
                   {key:(k*a,k*b,k*c) for key,(a,b,c) in self.a.items()})

    __rmul__=__mul__

    def __truediv__(self,k):
        return self*(F(1)/k)

    def __neg__(self):
        return self*(-1)

    def __sub__(self,other):
        return self+(-other)

    def __rsub__(self,other):
        return other+(-self)


def labels(shape):
    return sorted({0,*shape})


def species(n):
    return [(i,j,h) for i,j in choose(range(n+1),2) for h in labels((i,j))]


def kernel(shape,t,a=0,b=1,c=0,axis=None):
    axes=labels(shape) if axis is None else [axis]
    return Row(kernels={((*shape,g),F(t)):(F(a),F(b),F(c)) for g in axes})


def flux(shape,axis,t,derivative=False):
    # 2 dm_axis - dm. 等长分量合并后按该长度的重数均分。
    count=(0,*shape).count(axis)
    assert count
    return sum((F(2*(g==axis),count)-1)
               *kernel(shape,t,0,int(not derivative),int(derivative),g)
               for g in labels(shape))


def system(n,r):
    assert n>=1 and r>1 and isinstance(r,F)
    pairs=list(choose(range(n+1),2))
    y=Row(y=1)
    sheet=[]
    def put(name,row,eq=False,pad=0):
        if row.c or row.y or row.a or pad:
            sheet.append((name,row,eq,pad))

    cube=(0,0)
    val0={cube:Row()}
    slope={cube:Row(1)}
    def value(t,shape):
        # (55) 中 W_t 的 1/E 和常数两部分。
        w=kernel(shape,t,1,0)+kernel(shape,1,-1,t-1)
        return val0[shape]+(t-1)*slope[shape]+w
    def partial(t,shape):
        return t*(slope[shape]+kernel(shape,1)-kernel(shape,t))
    def d(a,b,c,d):
        z,i,j=sorted((b,c,d))
        return partial(r**(a-z),(i-z,j-z))
    def pressure(a,b,c):
        z,i,j=sorted((a,b,c))
        shape=i-z,j-z
        return (slope[shape]+kernel(shape,1))/r**z

    for j in range(1,n+1):
        z=r**j
        val0[0,j]=value(z,cube)
        slope[0,j]=(4-partial(z,cube))/3
    for i,j in pairs:
        if i==0:
            continue
        a,b=r**i,r**j
        val0[i,j]=value(a,(0,j))
        slope[i,j]=(4-partial(a,(0,j))-partial(b,(0,i)))/2
        if i<j:
            put(('line',i,j),val0[i,j]-value(b,(0,i)),True)
    for i,j,k in choose(range(1,n+1),3):
        a,b,c=r**i,r**j,r**k
        axes=[(1/a,(j-i,k-i)),(a,(j,k)),(b,(i,k)),(c,(i,j))]
        put(('euler',i,j,k),sum(partial(t,l) for t,l in axes)-4,True)
        lo,hi=log_bounds(a)
        ref=value(*axes[0])+2*(lo+hi)
        used=set()
        for t,l in axes[1:]:
            if t not in used:
                put(('axis',i,j,k,str(t)),value(t,l)-ref,True,2*(hi-lo))
                used.add(t)

    put(('zero',),y-kernel(cube,1))
    times={r**(-i) for i in range(1,n+1)}
    times.update([F(1,8),F(1,16),F(1,5),F(8,25),F(2,5),F(1,2),F(5,8)])
    for t in sorted(times):
        put(('short',str(t)),(1+y)*(t**(-3)-1)+2*log_bounds(t)[1]-value(t,cube))
    for i,j in pairs[1:]:
        put(('cap',i,j),(1+y)*r**(i+j)-pressure(0,i,j))

    v=F(4,3)
    for i,j in pairs[1:]:
        shape=i,j
        for g in labels(shape):
            rest=[0,i,j]
            rest.remove(g)
            initial=d(g,0,*rest)
            for p in range(j-n,n+1):
                if not p:
                    continue
                t=r**p
                row=d(g,p,*rest)-v-t*(initial-v+flux(shape,g,1)-flux(shape,g,t))
                put(('flux',i,j,g,p),row,True)

    for j in range(n+1):
        for i in range(j-n,n+1):
            a,b,c=sorted((i,0,j))
            shape=b-a,c-a
            direction=(d(i,a,0,j)-v+flux(shape,i-a,1))/r**a
            for step in (-1,1):
                if j-n<=i+step<=n:
                    obj=pressure(i+step,0,j)-pressure(i,0,j)-(r**step-1)*direction
                    put(('support',i,j,step),obj)

    def cross(time,axis,other1,other2):
        a,b,c=sorted((axis,other1,other2))
        t=r**(time-a)
        return d(axis,time,other1,other2)-v+t*t*flux((b-a,c-a),axis-a,t,True)

    for i,j,k in choose(range(n+1),3):
        all_axes=(0,i,j,k)
        for a,b in choose(sorted(set(all_axes)),2):
            if a==b:
                continue
            rest=list(all_axes)
            rest.remove(a)
            rest.remove(b)
            put(('mixed',a,b,*rest),cross(a,b,*rest)-cross(b,a,*rest),True)
    return y,sheet
