"""Check both cut geometries directly at intermediate weights and in reverse gauges."""
from confirm import sources,replace,Path,sp,tempfile,np,sys,gauge,rotated,inv,here
from middle import build
from transport import cross,mul,parity
import json
def variant(src):
    return replace(src,'    for(int steps=maxlevel;steps<=maxlevel;steps*=4){','''    a.reset();b.reset();
    for(double s : {0.,.125,.25,.5,.75,.875,1.}){
        double x=a.marginal(s),y=b.marginal(s);
        std::cout << x << "," << a.left << "," << y << "," << b.left << "\\n";
    }
    return 0;
    for(int steps=maxlevel;steps<=maxlevel;steps*=4){''')
def direct(a,z,i):
    x=a[None,:,:,1:,:];u=a[None,:,:,0,:];j=np.array([0,i])
    out=cross(z[None],x[:,j+1],u[:,j])[0,:,1]
    inc=cross(x[:,j-1],z[None],u[:,j-1])[0,:,1]
    return np.array([out.sum()+inc.sum(),out[0]+inc[1]])
def remap(a,p,g,i):
    b=a.copy()
    # Coordinate change at the two cut slices, for every incident temporal link.
    for j,t in enumerate((0,i)):
        b[t,:,0,:]=mul(g[j],a[t,:,0,:])
        b[t-1,:,0,:]=mul(a[t-1,:,0,:],inv(g[j]))
    b[[0,i],:,1:,:]=p
    return b
def main():
    pairs=entries=0
    with tempfile.TemporaryDirectory() as d:
        q=Path(d)
        for central,(src,engine) in enumerate((sources(),build())):
            for name,code in [('seed',src),('check',variant(engine))]:
                f=q/(name+'.cpp');f.write_text(code)
                sp.run(['g++','-std=c++17','-O3','-ffp-contract=off',f,'-o',q/name],check=True)
            def start(n,i):
                out=sp.run(['nice','-n','12',q/'seed',str(n),str(i)],capture_output=True,check=True)
                return np.frombuffer(out.stderr,dtype='=f8').reshape(n,216,4,4)
            def check(a,b,y1,x1):
                buf=b''.join(np.ascontiguousarray(z,dtype='=f8').tobytes() for z in [a,y1,b,x1])
                raw=sp.check_output([q/'check','0','1','1'],input=buf)
                return np.fromstring(raw.decode().strip().replace('\n',','),sep=',').reshape(7,4)
            data=np.loadtxt(here/('middle.csv' if central else 'fresh.csv'),delimiter=',')
            for i in (0,1):
                a=start(4+2*central,i);b=start(8-2*central,i+32*central)
                x=a[[0,2],:,1:,:];y=b[[0,4],:,1:,:]
                g=gauge(x,y)
                y1=rotated(y,g);x1=rotated(x,inv(g))
                C=check(a,b,y1,x1)
                assert abs((C[0]-C[-1])[::2].sum()-data[i,8])<1e-6
                for j,s in enumerate((0.,.125,.25,.5,.75,.875,1.)):
                    D=np.r_[direct(a,(1-s)*x+s*y1,2),direct(b,(1-s)*y+s*x1,4)]
                    assert np.max(abs(C[j]-D))<2e-8
                ar=remap(a,y,inv(g),2);br=remap(b,x,g,4)
                R=check(ar,br,x1,y1)
                assert np.max(abs(C-R[::-1]))<2e-8
                pairs+=1;entries+=C.size
    print(json.dumps(dict(pairs=pairs,independent_integrals=entries,
        reverse_gauge_integrals=entries,tolerance=2e-8),indent=2))
if __name__=='__main__':main()
