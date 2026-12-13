"""Four-dimensional SU(2) and U(1) Taylor and frame diagnostic, fixed smooth fields.

This is a check of the change of variables, not a simulation or a proof.
"""
from incidence import Box
from math import sqrt,sin,cos
import json

one=(1.,0.,0.,0.)

def mul(p,q):
    w,x,y,z=p
    a,b,c,d=q
    return (w*a-x*b-y*c-z*d,w*b+x*a+y*d-z*c,w*c-x*d+y*a+z*b,w*d+x*c-y*b+z*a)

def inv(p):
    return p[0],-p[1],-p[2],-p[3]

def ad(p,q):
    return mul(mul(p,q),inv(p))

def add(p,q):
    return tuple(x+y for x,y in zip(p,q))

def sub(p,q):
    return tuple(x-y for x,y in zip(p,q))

def smul(r,p):
    return tuple(r*x for x in p)

def dp(p,q):
    return sum(x*y for x,y in zip(p,q))

def norm(p):
    return sqrt(dp(p,p))

def exponential(p):
    assert p[0]==0.
    t=norm(p)
    if t==0:
        return one
    return (cos(t),)+smul(sin(t)/t,p[1:])

def algebra(i,dim):
    return (0.,)+tuple((sin(i*(j+3)+1.71)+.2*cos(i+j))*.17 if j<dim else 0.
                       for j in range(3))

def frame(b,u):
    g={b.root:one}
    for y in b.ov[1:]:
        e=b.parent[y]
        g[y]=mul(g[e[0]],u[e])
    return g

def act(b,u,z,s):
    g=frame(b,u)
    v={}
    for e,x in u.items():
        if e not in z:
            v[e]=x
            continue
        v[e]=mul(ad(inv(g[e[0]]),exponential(smul(1/s,z[e]))),x)
    return v

def back(b,v,z,s):
    g={b.root:one}
    u={}
    def solve(e):
        if e not in z:
            u[e]=v[e]
        else:
            u[e]=mul(ad(inv(g[e[0]]),exponential(smul(-1/s,z[e]))),v[e])
    for y in b.ov[1:]:
        e=b.parent[y]
        solve(e)
        g[y]=mul(g[e[0]],u[e])
    for e in b.e:
        if e not in u:
            solve(e)
    return u

def probe(b,u,z,s):
    g=frame(b,u)
    total=0.
    dot=0.
    e2=0.
    for (x,i,j),row in b.f.items():
        p=one
        grad=(0.,)*4
        for a,e in row:
            p=mul(p,u[e] if a>0 else inv(u[e]))
            if e in z:
                grad=add(grad,smul(a,z[e]))
        total+=.5*s*s*dp(sub(p,one),sub(p,one))
        dot+=s*dp(ad(g[x],p),grad)
        e2+=dp(grad,grad)
    return total,dot,e2

def test(R,d):
    b=Box(R)
    axis={e:algebra(i+11,d) for i,e in enumerate(b.e)}
    z={e:algebra(i+825,d) for i,e in enumerate(sorted(b.active))}
    vals=[]
    for s in [32,64,128,256,512,1024]:
        u={e:exponential(smul(1/s,v)) for e,v in axis.items()}
        v=act(b,u,z,s)
        assert all(v[e]==u[e] for e in u if e not in z)
        old=back(b,v,z,s)
        wrong=act(b,v,{e:smul(-1,y) for e,y in z.items()},s)
        mistaken=max(norm(sub(wrong[e],u[e])) for e in u)
        if d==1:
            assert mistaken<1e-12
        else:
            assert mistaken>1e-9
        diff=max(norm(sub(old[e],u[e])) for e in old)
        assert diff<1e-12
        e,dot,e2=probe(b,u,z,s)
        f,after,e22=probe(b,v,z,s)
        assert abs(e2-e22)<1e-14
        rel=abs(f-e-dot-e2/2)/e2
        rec=abs(after-dot-e2)/e2
        assert max(rel,rec)<1/s
        vals.append([s*s,round(10**10*rel),round(10**10*rec)])
    assert max(vals[-1][1:])*12<max(vals[0][1:])
    return dict(R=R,dim=d,grid_1e10=vals)

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    print(json.dumps([test(R,d) for d in (1,3) for R in (3,4)],indent=2))
