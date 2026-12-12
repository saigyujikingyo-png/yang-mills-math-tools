"""Prepare integer state and radial-response trials. Use --emit for the payload."""
from search import Box
from chaos import *
from math import isqrt
from time import perf_counter


SHIFTS = {"ground":"4.116719735","tensor":"6.01449916","scalar":"6.38635822"}


def size(t):
    return (fischer(t,t).bit_length()-1)//2


def compress(w,D,digits):
    return [((x<<size(k))*10**digits + D//2)//D for k,x in w.items()]


def unpack(tags,values):
    power = max(map(size,tags))
    return {k:x<<(power-size(k)) for k,x in zip(tags,values) if x}


def approx(w,t):
    N=inner(w,w)
    hw=h(w,2,1)
    mu=F(inner(hw,w),32*N)
    sig=F(inner(hw,hw),32**2*N)-mu*mu
    sw=mult(0,w)
    m=F(inner(sw,w),4*N)
    st=mult(0,t)
    tau=F(inner(t,t),N)
    p=F(inner(sw,t),4*N)-m*F(inner(t,w),N)
    rsp=F(inner(st,t),4*N)-m*tau
    unit=32*mu.denominator*m.denominator
    e=plus((unit//32,h(t,2,1)),(-unit*mu.numerator//mu.denominator,t),(-unit//4,sw),
           (unit*m.numerator//m.denominator,w))
    eps=F(inner(e,e),N*unit*unit)
    return tuple(float(x)**.5 if i in (0,1) else float(x)
                 for i,x in enumerate((sig,eps,tau,p,rsp)))


def run(name,degree_cut,digits,emit):
    now=perf_counter()
    B=Box(degree_cut,2 if name=="tensor" else 0,2,1)
    w=B.state(SHIFTS[name])
    t=B.response(w,SHIFTS[name])
    N=inner(w,w)
    sw=mult(0,w)
    m=F(inner(w,sw),4*N)
    st=mult(0,t)
    rhs = {k:(st.get(k,0)*m.denominator-4*m.numerator*t.get(k,0))//(4*m.denominator)
           for k in set(t)|set(st)}
    g=F(inner(rhs,w),N)
    for k,x in w.items():
        rhs[k] = rhs.get(k,0)-g.numerator*x//g.denominator
    aux=B.solver(F(SHIFTS[name]),rhs,4)
    h0=F(inner(aux,w),N)
    aux={k:c-h0.numerator*w[k]//h0.denominator for k,c in aux.items()}
    a=compress(w,B.prec,digits)
    b=compress(t,B.prec,digits)
    u=compress(aux,B.prec,digits)
    if emit:
        print(name,degree_cut,digits)
        for x,y,z in zip(a,b,u):
            print(x,y,z)
        sys.stdout.flush()
    x=unpack(B.tags,a)
    y=unpack(B.tags,b)
    print(name,degree_cut,digits,len(x),len(y),*[("%.12g"%v) for v in approx(x,y)],
          "sec %.2f"%(perf_counter()-now),file=sys.stderr,flush=True)


if __name__=="__main__":
    run(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),"--emit" in sys.argv)
