"""Dual tests for the scalar transition and the vacuum norm of q."""
from radial import *
from tables import I
from math import isqrt


def projected(target,w,n):
    c=F(inner(target,w),n)
    return plus((c.denominator,target),(-c.numerator,w)),c


def targets(waves):
    g=waves["ground"][0]
    s=waves["scalar"][0]
    yield "ground",mult(0,s),4,s
    yield "scalar",mult(0,g),4,g
    yield "ground",mult(1,mult(1,g)),256,g


def generate(waves):
    sys.path.insert(0,str(ROOT))
    from propose import SHIFTS,Box,compress
    for name,y,d,scale in targets(waves):
        w=waves[name][0]
        box=Box(68,0,2,1)
        n=inner(w,w)
        v,c=projected(y,w,n)
        size=isqrt(inner(scale,scale))
        rhs={t:v.get(t,0)*box.prec//(size*d*c.denominator) for t in box.tags}
        x=box.solver(F(SHIFTS[name]),rhs,4)
        p=F(inner(x,w),n)
        x={k:u-p.numerator*w.get(k,0)//p.denominator for k,u in x.items()}
        print(name,d)
        print(*compress(x,box.prec,18),sep="\n")


def verify(waves):
    lines=iter((ROOT/"transition.txt").read_text().splitlines())
    unit=10**20
    estimates=[]
    for name,y,d,scale in targets(waves):
        assert next(lines)==name+" "+str(d)
        w,base,diag=waves[name]
        n=inner(w,w)
        ell,de=base["e"]
        a=diag["a"]
        v,c=projected(y,w,n)
        n2=inner(scale,scale)
        size=isqrt(n2)
        x={t:(int(next(lines))*size//10**18)>>((fischer(t,t).bit_length()-1)//2)
           for t in basis(68,0)}
        Lx=plus((unit//32,h(x,2,1)),(-int(unit*ell),x))
        error=plus((unit,v),(-c.denominator*d,Lx))
        eps=root(F(inner(error,error),n2*(unit*c.denominator*d)**2))
        xsize=root(F(inner(x,x),n2))
        loss=ceil(root(c*c*F(n,n2))*a*a/d + a*eps + de*xsize)
        estimates.append((F(inner(w,Lx),unit),loss))
    assert next(lines,None) is None
    (cg,rg),(cs,rs),(cq,rq)=estimates
    g,bg,dg=waves["ground"]
    s,bs,ds=waves["scalar"]
    ng=inner(g,g)
    ns=inner(s,s)
    a,b=dg["a"],ds["a"]
    err=rg+rs+dg["X"]*ds["X"]
    x=F(inner(s,mult(0,g)),4)-cg-cs
    z=(abs(x)/I(ng*ns).sqrt()+I(-err,err))/I(1-a*a-b*b,1)
    eg=I(bg["e"][0])+I(-bg["e"][1],bg["e"][1])
    es=I(bs["e"][0])+I(-bs["e"][1],bs["e"][1])
    q=z*(es-eg)**2/6
    qw=mult(1,g)
    norm=F(inner(qw,qw),256*ng)
    base=norm-2*cq/ng
    bound=4*((dg["sigma"]+5*a)**2+2*dg["X"]**2)
    err=ceil((2*rq+bound+abs(base)*a*a)/(1-a*a))
    variance=I(base-err,base+err)-(2*eg/3)**2
    weight=q**2/variance
    print("Dual |S| |q| sigma(q) projection",z,q,variance.sqrt(),weight)
    return z,q,variance.sqrt(),weight


if __name__=="__main__":
    if "--emit" in sys.argv:
        generate({name:(w,) for name,w,t,z in trial_data() if name!="tensor"})
    else:
        verify({name:(w,*check_state(name,w,t,z)) for name,w,t,z in trial_data()
                if name!="tensor"})
