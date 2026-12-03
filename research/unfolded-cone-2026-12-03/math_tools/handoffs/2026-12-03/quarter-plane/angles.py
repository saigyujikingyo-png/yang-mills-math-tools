"""Finite quarter-plane bounds. All matrix operations here use exact fractions."""
from fractions import Fraction as Q

def transpose(a):
    return list(map(list,zip(*a,strict=True)))
def product(a,b):
    bt=transpose(b)
    return [[sum(x*y for x,y in zip(row,col,strict=True)) for col in bt] for row in a]
def add(a,b,alpha=1,beta=1):
    return [[alpha*x+beta*y for x,y in zip(r,s,strict=True)] for r,s in zip(a,b,strict=True)]
def inverse_action(a,b):
    """Solve for all columns. Singular costs must be reduced before this step."""
    n=len(a)
    x=[[Q(v) for v in (r+s)] for r,s in zip(a,b,strict=True)]
    if any(len(r)!=n for r in a) or a!=transpose(a):raise ValueError('cost must be square and symmetric')
    for i in range(n):
        pivot=x[i][i]
        if pivot<=0:raise ValueError('cost has a nonpositive pivot')
        x[i]=[v/pivot for v in x[i]]
        for j in range(n):
            if i!=j:
                y=x[j][i]
                x[j]=[v-y*w for v,w in zip(x[j],x[i],strict=True)]
    return [r[n:] for r in x]
def lower(D,B,H,J,b,C=None):
    """D=Kt(O), B=Kt(G,O), H=Kt(G), J=Kx(G); C fixed or trained here."""
    b=Q(b)
    if not 0<b<1:raise ValueError('need 0<b<1')
    a,d=2/(1+b),2/(1-b)
    cost=add(H,J,a,d)
    if C is None:C=inverse_action(cost,[[a*x for x in row] for row in B])
    t=product(transpose(C),B)
    l=add(D,add(t,transpose(t)),1-a,a)
    return add(l,product(transpose(C),product(cost,C)),1,-1),C
def pd(a):
    try: inverse_action(a,[[] for _ in a])
    except ValueError:return False
    return True
def cert(D,V,bits=28):
    if not pd(D):raise ValueError('reduce the source Gram to its support')
    lo,hi=Q(-1),Q(1)
    if not pd(add(V,D,1,-lo)):raise ValueError('no lower endpoint in search range')
    for _ in range(bits):
        z=(lo+hi)/2
        if pd(add(V,D,1,-z)):lo=z
        else:hi=z
    return lo,hi
def model(k,m,b,times=(1,2)):
    """Massless scalar, kth transverse derivative, common constants discarded."""
    src=[(Q(r),Q(0)) for r in times]
    aux=[]
    for r in times:
        for i in range(1,m+1):
            s=Q(i,m+1)
            aux.append((r*(1-s*s)/(1+s*s),2*r*s/(1+s*s)))
    def kernel(a,b,axis):
        t,x=a; u,y=b
        z=(t+u)**2+(x-y)**2 if axis=='t' else (t-u)**2+(x+y)**2
        return 1/z**(1+k)
    def mat(a,b,axis='t'):
        return [[kernel(x,y,axis) for y in b] for x in a]
    D,B,H,J=mat(src,src),mat(aux,src),mat(aux,aux),mat(aux,aux,'x')
    V,C=lower(D,B,H,J,b)
    # Freeze a short dyadic vector. Re-evaluate the full signed cross costs.
    for exp in (18,32,60,100):
        F=[[Q(round(x*2**exp),2**exp) for x in row] for row in C]
        U,_=lower(D,B,H,J,b,F)
        if pd(add(U,D,1,Q(1,2))):break
    lo,hi=cert(D,U)
    assert pd(add(U,D,1,-lo)) and not pd(add(U,D,1,-hi))
    return dict(k=k,angles_per_radius=m,b=str(b),bits=exp,lo=str(lo),hi=str(hi),coeff=[[str(x) for x in r] for r in F])
if __name__=='__main__':
    for k,b in [(0,Q(16,25)),(8,Q(3,4))]:
        for m in (1,2,3,4,5,6,8):
            a=model(k,m,b)
            print(k,m,float(Q(a['lo'])),float(Q(a['hi'])))


def fixed_pair():
    """Use separate rescaled copies of one precomputed stencil. Bound every entry."""
    from pathlib import Path
    import json
    x=json.loads(Path(__file__).with_name('frozen.json').read_text())
    m,d=x['m'],x['d']
    assert (m,d)==(64,9) and len(x['numerators'])==m
    # Coordinates (t,x), effective amplitude and coefficient in each of O, G.
    def terms(r):
        out=[(r,0,2*r,1,0)]
        for i,n in enumerate(x['numerators'],1):
            u=Q(i,m+1)
            out.append((r*(1-u*u)/(1+u*u),2*r*u/(1+u*u),2*r/(1+u*u),0,Q(n,2**x['bits'])))
        return out
    def entry(r,s):
        base=2**90
        acc=0
        for t,y,p,f,g in terms(r):
            for t1,y1,p1,f1,g1 in terms(s):
                u=(Q(p*p1)/((t+t1)**2+(y-y1)**2))**d
                val=Q(8,7)*(f-g)*(f1-g1)*u
                if g*g1:
                    v=(Q(p*p1)/((t-t1)**2+(y+y1)**2))**d
                    val+=8*g*g1*v
                acc+=val*base//1
        return Q(acc,base),Q(acc+(m+1)**2,base)
    lo,hi=entry(1,1)
    cross=entry(1,2)
    h=Q(8,9)**d
    bounds=[]
    for sign in (-1,1):
        N=1+sign*h
        worst=hi+(cross[1] if sign==1 else -cross[0])
        best=lo+(cross[0] if sign==1 else -cross[1])
        bounds.append((1-worst/N,1-best/N))
    return dict(basis=m,diagonal=[str(1-hi),str(1-lo)],
                lower=[str(u[0]) for u in bounds],upper=[str(u[1]) for u in bounds])
