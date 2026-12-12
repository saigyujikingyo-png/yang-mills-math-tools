"""Optional floating-point check against the separate round-73 NumPy computation."""
from hashlib import sha256
from importlib import util
from itertools import product, combinations
from pathlib import Path
import numpy as np


def magnetic():
    source = Path(__file__).resolve().parents[1]/"small-shape73"/"magnetic.py"
    if sha256(source.read_bytes()).hexdigest() != "55bdf35f45deb65ba4156375793a3b240284eda16152210aebde0cfe84789e87":
        raise ValueError("different magnetic.py")
    spec = util.spec_from_file_location("magnetic73", source)
    module = util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def derivatives(r):
    t, d = r+2, r*(r+4)
    return d**(-.5), -t*d**(-1.5), (2*t*t+4)*d**(-2.5), -6*t*(t*t+6)*d**(-3.5)


def symbol(a,b,c):
    r,u,v = a+b+c,a+b,a*b
    w,x,y,z = derivatives(r)
    return (w*(3*u*r-8*u-32*r+96)/(6*r)
            + x*((r+4)*(a*a+b*b)-8*(r+2)*u+24*r)/r
            - y*2*(u-4)*(v-2*u) - z*(8/3)*v*(a-4)*(b-4))


def full(q,p):
    a=4*np.sin(p/2)**2
    s,h=2*np.sin(p),2*np.cos(p)
    w,x,y,z=derivatives(sum(a))
    norm=np.sum(q*q,axis=1)
    fourth=-w*h+x*(3*h*h-4*s*s)+6*y*s*s*h+z*s**4
    value=(32/24)*np.dot(fourth,norm**2)
    for i,j in combinations(range(3),2):
        k=3-i-j
        mixed=x*h[i]*h[j]+y*(s[i]**2*h[j]+h[i]*s[j]**2)+z*s[i]**2*s[j]**2
        value+=8*mixed*norm[i]*norm[j]
        value+=2*symbol(a[i],a[j],a[k])*(norm[i]*norm[j]-np.dot(q[i],q[j])**2)
    return value


def run():
    m=magnetic()
    qs=[np.array([[1.,0,0],[0,1.,0],[0.,0,0]]),
        np.array([[1.,0,0],[1.,0,0],[0.,0,0]]),
        np.array([[1.,0,0],[-1.,0,0],[0.,0,0]])]
    args=[(m.face_hessians(q),m.group(q)) for q in qs]
    rng=np.random.default_rng(73)
    momenta=list(rng.uniform(-3,3,(12,3)))
    momenta.extend(np.array(p) for p in ((0.,0.,np.pi),(.01,.022,-.073),(np.pi,np.pi,np.pi)))
    errors=[0.,0.]
    q=np.array([[.75,-.21,.27],[.1,.53,.16],[-.3,-.25,-.41]])
    arg=(m.face_hessians(q),m.group(q))
    for p in momenta:
        fs=[m.kinetic_blocks(a,p,*b)[4] for a,b in zip(qs,args)]
        diff=(fs[0]-.5*(fs[1]+fs[2]))/2
        z=symbol(*(4*np.sin(p/2)**2))
        errors[0]=max(errors[0],abs(diff-z)/(1+abs(z)))
        mean=sum(m.kinetic_blocks(q,p*s,*arg)[4] for s in product((1,-1),repeat=3))/8
        target=full(q,p)
        errors[1]=max(errors[1],abs(mean-target)/(1+abs(target)))
    if not max(errors)<1.e-10:
        raise ArithmeticError(errors)
    print("15 momenta, normalized maximum errors for Q1 and Q3", *errors)


if __name__=="__main__":
    run()
