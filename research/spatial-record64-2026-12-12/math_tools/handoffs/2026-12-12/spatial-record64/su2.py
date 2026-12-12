"""Rigorous one-step estimates on the periodic Wilson 4^3 slice.
Run with Python >=3.10 and assertions enabled. All tests use rational data.
"""
from fractions import Fraction as Q
from itertools import product, combinations
from math import comb, ceil
from pathlib import Path
from importlib.util import spec_from_file_location,module_from_spec

spec=spec_from_file_location("pressure55",Path(__file__).resolve().parents[1]/"pressure55"/"check.py")
p=module_from_spec(spec)
spec.loader.exec_module(p)
p.SHIFT=Q('1.30')
U=Q('1.145')
KAP=Q('.853')
LIM=Q('.17185')
GOAL=Q('.94345')


def show(x,n=12):
    return f'{float(x):.{n}g}'


def geometry():
    step={(i,d):j for i,j,d,s in p.edges()}
    near=[set() for i in range(64)]
    for (i,d),j in step.items():
        near[i].add(j)
        near[j].add(i)
    squares=[]
    adj={e:set() for e in step}
    for i in range(64):
        for j,k in combinations(range(3),2):
            z={(i,j),(i,k),(step[i,j],k),(step[i,k],j)}
            assert len(z)==4
            squares.append(z)
            for e in z:
                adj[e]|=z-{e}
    assert len(set(map(frozenset,squares)))==192
    assert all([sum(f[1]==d for f in adj[e]) for d in range(3)]==[4,4,4] for e in step)
    for a,b in combinations(squares,2):
        assert any(f not in adj[e] for e in a-b for f in b-a)
    # All closed nonbacktracking simple undirected cycles of length four.
    total=sum(t in near[i] and t!=a for i in range(64)
              for a in near[i] for b in near[a]-{i} for t in near[b]-{a})
    assert total==8*240
    for z in squares:
        pts={e[0] for e in z}|{step[e] for e in z}
        assert len(pts)==4
        assert all(len(near[i]-pts)==4 for i in pts)
        assert all(len(near[i]&pts)<=1 for i in range(64) if i not in pts)
        paths=sum(len((near[b]&pts)-{i}) for i in pts for a in near[i]-pts for b in near[a]-pts)
        assert paths==32
    return [192,total//8,paths//2]


def forest(b):
    a=1-1/p.series(b*b)[1]
    assert 5*a<1
    bad=240*a**4+64*6*5**4*a**6/(12*(1-25*a*a))+16*a**3+4*4*5**2*a**4/(1-5*a)
    keep=(1-bad)/(8*p.series(b*b,"D")[1])**4
    assert keep>KAP
    return keep


def exceptional(b):
    c=p.series(b*b)[0]
    v=p.upper(p.series(4*b*b)[1]-4*b*b*p.series(b*b,'D')[0]+b*b/4-c*c)
    eta=b*b/(2*(1-b/3))
    t=v**2*poly(v)*poly(v*poly(eta))/4
    a,z=0,10**6
    while z>a+1:
        m=(a+z)//2
        if (1+t)**16 < (1+Q(m,10**6))**3:
            z=m
        else:
            a=m
    e=Q(z,10**6)
    assert (1+t)**16 < (1+e)**3
    return e


def solve(A,b):
    ar=[list(map(Q,row))+[v] for row,v in zip(A,b)]
    for k in range(4):
        ix=next((j for j in range(k,4) if ar[j][k]),None)
        if ix is None:
            return None
        ar[k],ar[ix]=ar[ix],ar[k]
        base=[v/ar[k][k] for v in ar[k]]
        for j in range(4):
            if j!=k:
                ar[j]=[v-ar[j][k]*s for v,s in zip(ar[j],base)]
        ar[k]=base
    return [row[-1] for row in ar]


def dot(x,y):
    return sum(s*t for s,t in zip(x,y))


def sign(i,h):
    return (-1)**((i&h).bit_count())


def caps(b,u):
    up=[p.signed_upper(b,u,nu) for nu in range(8)]
    def orb(h,j):
        return h.bit_count()==j.bit_count() and (u==1 or j%2==h%2)
    up=[min(up[i] for i in range(8) if orb(i,h)) for h in range(8)]
    lo=-p.signed_lower(b,u)
    assert all(lo<=r for r in up)
    return lo,up


def vertices(b,w):
    lower,upper=caps(b,Q(1))
    # Fourier signs acting on four untwisted probabilities grouped by weight.
    rows=[]
    rhs=[]
    for k in range(4):
        nu=2**k-1
        r=[sum(sign(nu,h) for h in range(8) if h.bit_count()==j) for j in range(4)]
        rows.extend((r,[-u for u in r]))
        rhs.extend((upper[nu],-lower))
        rows.append([-int(j==k) for j in range(4)])
        rhs.append(-(w,w/12,0,0)[k])
    pts=set()
    for idx in combinations(range(len(rows)),4):
        y=solve([rows[t] for t in idx],[rhs[t] for t in idx])
        if y and all(dot(r,y)<=v for r,v in zip(rows,rhs)):
            pts.add(tuple(y))
    assert pts
    return sorted(pts)


def tilted_post(b):
    # Row (h,d) for a fixed extra tilt in direction zero. Group the other
    # two axes. This retains the common Walsh variables for all directions.
    lo,up=caps(b,U)
    keys=sorted({(nu.bit_count(),nu%2) for nu in range(8)})
    rhs=[up[next(i for i in range(8) if (i.bit_count(),i%2)==key)] for key in keys]
    def row(k,bit):
        h=next(i for i in range(8) if (i.bit_count(),i%2)==(k,bit))
        return [Q(sum(sign(nu,h) for nu in range(8)
                      if (nu.bit_count(),nu%2)==key),8) for key in keys]
    return row,lo,rhs


def estimate(b0,b,verbose=False):
    xi=b0*b0/8
    keep=forest(b)
    a,o,q=p.magnetic(b)
    op=p.upper(b*b*(3*q+6*o+a/(48+a))/16)
    assert op<o<q/2 and op**2+(q*q-o*o)/2>=q*o
    den=p.series(b*b)
    tilt=p.upper((1+(U-1)*(1-1/den[1]))**64)
    count=p.upper((p.series((U*b)**2)[1]/den[0])**64)
    assert (1+U)*(8+b*b)<24
    im=7
    assert im+1 <= im*U and im >= (im-1)*U
    peak=im/U**im
    w=p.upper(p.angular(b))-Q(1,p.DEN)
    assert 0<w<=p.angular(b)
    alpha=o*o+o*(q-o)/16-(q*q-o*o)*xi
    chi=2*o*(o-op)-(o*o-op*op)/24
    save=o*(q-o)/16+(q*q-o*o)/48+(o*o-op*op)/24-(q*q-op*op)/192
    gamma=(o-op)**2-save
    gain=(q*q-o*o)*peak/64
    aa=(1+xi)*tilt
    cc=xi*count/8
    assert 2*alpha>chi>2*gamma>0 and save>0
    assert 2*(alpha-chi*KAP+gamma*KAP**2)+gain*aa>0
    pts=vertices(b,w)
    row,lo,up=tilted_post(b)
    best=Q(-1)
    arg=None
    for W in pts:
        base=alpha*sum(comb(3,k)*W[k]**2 for k in range(4))
        base+=-chi*KAP*w*W[0]+gamma*(KAP*w)**2
        for x1,x2 in product((0,1),repeat=2):
            coeff=[Q() for _ in up]
            for k,bit in enumerate((0,x1,x2,1)):
                f=comb(3,k)*W[k]
                single=row(k,bit)
                for i,c in enumerate(single):
                    coeff[i]+=f*(aa*c+cc*((3-k)*row(k,0)[i] if k<3 else 0)
                                 +cc*(k*row(k,1)[i] if k>0 else 0))
            val=base+gain*sum(t*(u if t>=0 else lo) for t,u in zip(coeff,up))
            if val>best:
                best=val
                arg=[x1,x2]
    hs=p.sqrt_upper(best)+exceptional(b)
    purity=1/(1+hs**2)**2
    ans={'b0':str(b0),'b':str(b),'forest':show(keep),'o':show(o),'q':show(q),
         'o_p':show(op),'xi':show(xi),'nvert':len(pts),'arg':arg,
         'sqrt_hs1':show(p.sqrt_upper(best)),'hs0':show(exceptional(b)),
         'hs':show(hs),'purity':show(purity)}
    if verbose: print(ans)
    assert hs<LIM and purity>Q(".9438497")>GOAL,ans
    return ans


def poly(x):
    return sum(comb(6,j)*x**(j-2) for j in range(2,7))


def compact():
    assert 1/(1+LIM**2)**2>GOAL
    ret=[]
    for d in range(1,13):
        def ok(j):
            e=p.series(Q(j,1000),'exp')[1]
            eta=p.upper(e-1)
            v=p.upper(min(((e-1/e)/2)**2,(eta/d)**2))
            y=v*v*poly(v)*poly(v*poly(eta))/d**2
            return (1+y)**16<(1+LIM)**3
        a,z=0,2000
        while z>a+1:
            m=(a+z)//2
            if ok(m):
                a=m
            else:
                z=m
        assert ok(a)
        ret.append(a)
    return ret


def verify():
    r=geometry()
    return {'faces_cycles_paths':r,'compact_1000':compact(),
            'intervals':[estimate(Q(lo),Q(hi)) for lo,hi in
                         (('.630','.655'),('.655','.659'))]}


if __name__=='__main__':
    print(verify())
