"""Further exact dual estimates, including the finite-volume mixed term."""
from radial import *
sys.path.insert(0,str(ROOT.parent/"small-numeric73"))
import isotropic, quartic, signed
from signed import SCALE


D = 10**20


def column_data(v,tensor):
    # Each pair is a vector of integers and its positive divisor.
    sqd = plus((1,mult(0,mult(1,v))),(3,mult(2,v)))
    out = {"force":(sqd,64)}
    mono = convert(v,-1)
    out["iso"] = convert(isotropic.operator(mono),1),SCALE
    if tensor:
        out["cub"] = convert(signed.operator(mono),1),SCALE
    return out


def probes(w,t,z):
    n = inner(w,w)
    sw,sz = mult(0,w),mult(0,z)
    m0 = rounded(F(inner(sw,w),4*n))
    p0 = rounded(F(inner(sw,t),4*n)-m0*F(inner(w,t),n))
    tensor = bool(next(iter(w))[3])
    out = {
        "r4":(mult(0,sw),16),
        "aux":(plus((D//4,sz),(-int(m0*D),z),(-int(p0*D),t)),D),
    }
    if tensor:
        out["du"] = convert(quartic.operator(convert(w,-1)),1),64*SCALE
    out.update(column_data(w,tensor))
    return out


def generate(name,w,t,z):
    # Optional proposal generation. No sparse or numerical libraries in verification.
    sys.path.insert(0,str(ROOT))
    from propose import SHIFTS, Box, compress
    tags=list(w)
    box=Box(max(map(grade,tags)),2 if name=="tensor" else 0,2,1)
    assert tags==box.tags
    n=inner(w,w)
    unit=isqrt(n)
    targets=probes(w,t,z)
    print(name,*targets,flush=True)
    cols = []
    for key,(y,den) in targets.items():
        nu=rounded(F(inner(w,y),n*den))
        rhs={t:(D*y.get(t,0)-int(D*nu)*den*w[t])*box.prec//(D*den*unit) for t in tags}
        x=box.solver(F(SHIFTS[name]),rhs,4)
        proj=F(inner(x,w),n)
        x={t:c-proj.numerator*w[t]//proj.denominator for t,c in x.items()}
        cols.append(compress(x,box.prec,18))
        print(name,key,"candidate",file=sys.stderr,flush=True)
    for row in zip(*cols):
        print(*row)
    sys.stdout.flush()


def load(stream,name,w,targets):
    assert next(stream).split()==[name,*targets]
    tags=list(w)
    unit=isqrt(inner(w,w))
    out={key:{} for key in targets}
    for t in tags:
        bits=(fischer(t,t).bit_length()-1)//2
        row=list(map(int,next(stream).split()))
        assert len(row)==len(targets)
        for key,z in zip(targets,row):
            # Integer rounding here simply selects a test vector.
            out[key][t]=(z*unit//10**18)>>bits
    return out


if __name__=="__main__" and "--emit" in sys.argv:
    for name,w,t,z in trial_data():
        generate(name,w,t,z)
    sys.exit(0)


def verify_extra(stream,name,w,t,z,base,diag,detail):
    G=detail["G"]
    n=G.norm
    ell,m0,p0=(detail[k] for k in ("ell","m0","p0"))
    a,X,Y,J=diag["a"],diag["X"],diag["Y"],detail["J"]
    loss,keep=detail["loss"],detail["keep"]
    tn,eta,xeta=(diag[k] for k in ("tn","eta","xeta"))
    de,dm=base["e"][1],base["m"][1]
    Lw=plus((D//32,G.H[0]),(-int(ell*D),w))
    E=plus((D//32,G.H[1]),(-int(ell*D),t),(-D//4,G.s[0]),(int(D*m0),w))
    assert root(F(inner(E,E),n*D*D))==diag["eps"]
    SLw=mult(0,Lw)
    J2=ceil(abs(ell)*Y+root(F(inner(SLw,SLw),16*n*D**2))+
            de*root(sum(base["r4"])))
    Y3=ceil((J2+root(J2**2+F(75,4)*X*Y))/3)
    assert F(3,2)*Y3**2 >= J2*Y3+F(25,8)*X*Y
    JE=ceil(SPECTRAL[name][1]*xeta + root(F(inner(E,mult(0,E)),4*n*D**2))
            + de*root(detail["sT"])+Y3+abs(m0)*X+5*dm)
    BV=ceil(2*X*J+9*loss)
    BE=ceil(2*xeta*JE+9*eta**2)
    target=probes(w,t,z)
    trials=load(stream,name,w,target)
    OT=column_data(t,name=="tensor")
    result={}
    debug={}
    for key,(y,den) in target.items():
        x=trials[key]
        xnorm=root(F(inner(x,x),n))
        mean=F(inner(w,y),n*den)
        nu=rounded(mean)
        residue=plus((D,y),(-int(D*nu)*den,w),(-den*(D//32),h(x,2,1)),
                     (den*int(D*ell),x))
        eps=root(F(inner(residue,residue),n*(den*D)**2))
        correction=F(inner(Lw,x),n*D)
        pairing=ceil(abs(nu)*loss+a*eps+de*xnorm)
        debug[key]=xnorm,eps,pairing
        if key=="aux":
            cross=detail["err_cross_tail"]+pairing
            gamma=detail["gamma"]-2*correction
            err=ceil((2*cross+xeta*xeta+abs(m0)*eta**2+
                      dm*(tn+eta)**2+abs(gamma)*loss)/keep)
            assert abs(gamma-base["gamma"][0])+err < base["gamma"][1]
            result["gamma"]=gamma,err
            continue
        bound={"r4":Y*Y,"du":Y*Y,"iso":BV,"cub":BV/2,
               "force":F(4,3)*BV}[key]
        center=mean-2*correction
        radius=ceil((2*a*eps+2*de*xnorm+bound+abs(center-2*nu)*loss)/keep)
        result[key]=center,radius
        if key=="r4":
            assert abs(center-base["r4"][0])+radius<base["r4"][1]
            continue
        if key=="du":
            continue
        # <R S u, O u> uses the same x as <u,O u>.
        yy,dd=OT[key]
        assert dd==den and inner(yy,w)==inner(t,y)
        c=F(inner(t,y),n*den)-nu*detail["wt"]-F(inner(E,x),n*D)
        tail=plus((D,yy),(-den*int(D*nu),t),(D*den//4,mult(0,x)),
                  (-den*int(D*m0),x))
        tailnorm=root(F(inner(tail,tail),n*(D*den)**2))
        coeff={"force":F(4,3),"iso":1,"cub":F(1,2)}[key]
        error=ceil((a*tailnorm+eta*(eps+abs(nu)*a)
                    +(de*(tn+eta)+dm)*xnorm+coeff*root(BV*BE)+abs(c)*loss)/keep)
        result["mixed_"+key]=c,error
    return result,debug


def records():
    inputs=iter((ROOT/"probes.txt").read_text().splitlines())
    for name,w,t,z in trial_data():
        detail={}
        base,diag=check_state(name,w,t,z,detail)
        extra,debug=verify_extra(inputs,name,w,t,z,base,diag,detail)
        yield name,w,base,diag,extra,debug
    assert next(inputs,None) is None


if __name__=="__main__":
    from time import perf_counter
    start=perf_counter()
    for name,w,base,diag,extra,debug in records():
        print(name,"after",perf_counter()-start,flush=True)
        for key,v in debug.items():
            print("dual",key,*(float(x) for x in v))
        for key,(v,e) in extra.items():
            print(key,format(float(v),".16g"),format(float(e),".6g"),
                  format(float(v-e),".16g"),format(float(v+e),".16g"),flush=True)
