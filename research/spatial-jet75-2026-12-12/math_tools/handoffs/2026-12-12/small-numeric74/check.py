"""Replay exact radial and finite-box certificates with Python's standard library."""
import sys
sys.dont_write_bytecode = True
from time import perf_counter
from fractions import Fraction as F
from tables import I,BASIC,EXTRA,BKEY,EKEY,BRANCH,fixed,coefficients,show
from lattice import lattice
from extra import records
from chaos import crosscheck,inner,mult,fischer,adj,image,multiplication,lap,grade
from radial import check_state,trial_data
from source import verify as verify_source


def tables_only():
    """Replay the published algebra independently of the spectral bounds."""
    show(fixed(),"U A M N",11)
    c=coefficients()
    show(c,"e r4 U gamma third M N",9)
    show(c,"j4 jU jR j jG d4",10)
    show(c,"d1 d2 d3 d4",10)
    show(c,"a b dc r1 r2 r3",10)
    assert sum(F(a,j**3) for j,a in enumerate((4,-48,108,-64),1))==1
    for k in (0,1,2):
        assert sum(F(a,j**k) for j,a in enumerate((4,-48,108,-64),1))==0
    for tag,lim,r3 in (
        ("T",".0532396957 .0532396966",".0567554945 .0567555016"),
        ("E",".0267848217 .0267848226",".0428155847 .0428155918"),
        ("T2",".0708762784 .0708762793",".0660487677 .0660487748"),
        ("s","-.0050829477 -.0050829329",None),
    ):
        c[tag]["d4"].inside(lim)
        if r3:
            c[tag]["r3"].inside(r3)
    for L in (4,6,8):
        shape=lattice(L)
        print("L",L,"d,A,B,G",*(x.display(12) for x in shape))
        cc=coefficients(shape,L)
        assert cc["T2"]["d4"].lo>cc["E"]["d4"].hi>0
        assert cc["s"]["d4"].lo>0
        show(cc,"d2 d3 d4 r3",8)


def validate(values,labels,intervals):
    assert len(values)==len(intervals)
    assert set(values)==set(labels[:len(values)])
    for key,bounds in zip(labels,intervals):
        c,r=values[key]
        assert r>0
        I(c-r,c+r).inside(bounds)


def scalar_source(data):
    g,a,r4g=data["ground"]
    s,b,r4s=data["scalar"]
    x=I(F(inner(s,mult(0,g))**2,16*inner(s,s)*inner(g,g))).sqrt()
    err=(b+b*b)*I(r4g[0]).sqrt().hi+(a+a*a)*I(sum(r4s)).sqrt().hi
    amplitude=x+I(-err,err)
    gap=I(BASIC["scalar"][0])-I(BASIC["ground"][0])
    q=amplitude*gap**2/6
    weight=(q/I("2.6070 2.6074"))**2
    print("0' to 0 |S|, |q|, weight",amplitude,q,weight)
    q.inside("1.4419333 1.4419342")
    weight.inside(".305 .307")


def basic_data():
    for name,w,t,z in trial_data():
        b,d=check_state(name,w,t,z)
        yield name,w,b,d,None,None


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    clock=perf_counter()
    if "--tables" not in sys.argv:
        crosscheck()
        data={}
        transition={}
        src=basic_data if "--basic" in sys.argv else records
        for name,w,base,diag,extra,debug in src():
            validate(base,BKEY,BASIC[name])
            data[name]=w,diag["a"],base["r4"]
            if name!="tensor":
                transition[name]=(w,base,diag)
            if extra is not None:
                validate(extra,EKEY,EXTRA[name])
            print(name,"verified in %.3fs"%(perf_counter()-clock),flush=True)
            if name=="tensor":
                # Scalar and tensor Fischer blocks are disjoint.
                for fn in (fischer,adj,image,multiplication,lap,grade):
                    fn.cache_clear()
        assert list(data)==list(BASIC)
        scalar_source(data)
        if "--basic" not in sys.argv:
            z,q,d,p=verify_source(transition)
            z.inside("1.6795122729331 1.6795122729354")
            q.inside("1.4419337477309 1.4419337477329")
            d.inside("2.6071848873721 2.6071848873724")
            p.inside(".3058770919974 .3058770919983")
        for tag,cap in zip(BRANCH,("8.813637 8.813642","21.76616 21.76623",
                                   "25.13880 25.13890","19.51771 19.51780",
                                   "30.26595 30.26597")):
            name,shift=BRANCH[tag]
            e,_,_,r4,_=map(I,BASIC[name])
            u=(3*r4-8*e/3)/5+shift*I("5.621068 5.621120")
            u.inside(cap)
    if "--basic" not in sys.argv:
        tables_only()
    print("OK after %.3fs"%(perf_counter()-clock))


if __name__=="__main__":
    main()
