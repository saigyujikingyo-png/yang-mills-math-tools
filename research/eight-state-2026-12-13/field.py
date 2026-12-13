"""Read old 12^3 x 6 Wilson configurations without writing data or opening chains."""
from pathlib import Path
from hashlib import sha256
import math
import json
import sys

DIGEST="9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4"
BETA=2.299188
HERE=Path(__file__).resolve().parent
LENGTHS=(1,2,4)


def check(cond,why):
    if not cond:
        raise ValueError(why)


def raw(folder):
    import numpy as np
    def mul(q,r):
        a,b,c,d=np.moveaxis(q,-1,0)
        e,f,g,h=np.moveaxis(r,-1,0)
        return np.stack((a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,
                         a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e),axis=-1)

    def mat(q):
        a,b,c,d=np.moveaxis(q,-1,0)
        return np.stack((a+1j*b,c+1j*d,-c+1j*d,a-1j*b),-1).reshape(q.shape[:-1]+(2,2))

    def adj(m):
        return m.conj().swapaxes(-2,-1)

    def scores(q):
        # Axis order z,y,x in each slice. Direction labels t,x,y,z.
        values=[]
        for time in (2,3):
            center=q[time,...,0,:]
            left=mat(center)
            for i in (1,2,3):
                v=q[time,...,i,:]
                w=q[time+1,...,i,:]
                nxt=np.roll(center,-1,axis=3-i)
                first=mul(center,w)
                second=mul(v,nxt)
                unit=(first*second).sum(axis=-1)
                test=left@mat(w)@adj(mat(nxt))@adj(mat(v))
                real=np.trace(test,axis1=-1,axis2=-2).real/2
                check(float(np.max(np.abs(real-unit)))<4e-15,"plaquette convention")
                values.append((float(unit.sum()),float(real.sum())))
        return tuple(math.fsum(x) for x in zip(*values))

    frames=[]
    total=sha256()
    for c in range(8):
        for draw in (16,48):
            name=f"chain{c}_draw{draw}.f32"
            data=(folder/name).read_bytes()
            total.update(data)
            q=np.frombuffer(data,dtype='<f4').astype(np.float64).reshape(6,12,12,12,4,4)
            norm=np.linalg.norm(q,axis=-1,keepdims=True)
            check(float(np.max(np.abs(norm-1)))<2e-6,"link norm")
            q/=norm
            old=scores(q)
            trial={}
            for k in LENGTHS:
                for s in (k,-k):
                    g=q.copy()
                    g[3,...,1:,:]=np.roll(q[3,...,1:,:],s,axis=2)
                    check(np.array_equal(np.roll(g[3,...,1:,:],-s,axis=2),q[3,...,1:,:]),"undo")
                    new=scores(g)
                    d1=BETA*(new[0]-old[0])
                    d2=BETA*(new[1]-old[1])
                    check(abs(d1-d2)<5e-11,"log weight")
                    trial[str(s)]=round(d1,6)
            frames.append(dict(file=name,sha256=sha256(data).hexdigest(),delta=trial))
    check(total.hexdigest()==DIGEST,"raw archives")
    return dict(observable="only spatial links on slice t=3 move, x axis",beta=BETA,
                spatial=12,time=6,combined_sha256=total.hexdigest(),frames=frames)


def audit(record):
    check(record['combined_sha256']==DIGEST and record['beta']==BETA,"parameters")
    check(len(record['frames'])==16,"archive size")
    names=[f"chain{c}_draw{draw}.f32" for c in range(8) for draw in (16,48)]
    check([r['file'] for r in record['frames']]==names,"ordering")
    check(all(sorted(map(int,r['delta']))==[-4,-2,-1,1,2,4] for r in record['frames']),"steps")
    values=[d for r in record['frames'] for d in r['delta'].values()]
    check(all(math.isfinite(w) and w<-1000 for w in values),"negative control changed")
    return dict(archived_frames=16,attempts=len(values),delta_min=min(values),
                delta_max=max(values),max_log10_alpha_upper=math.ceil((max(values)+1e-5)/math.log(10)),
                interpretation="fixed old roots only, no population or statistical bound")


if __name__=="__main__":
    if len(sys.argv)==3 and sys.argv[1]=="--dump":
        print(json.dumps(raw(Path(sys.argv[2])),indent=2,sort_keys=True))
    else:
        stored=json.loads((HERE/'field.json').read_text())
        if len(sys.argv)>1:
            check(len(sys.argv)==3 and sys.argv[1]=="--raw","usage: field.py [--raw ARCHIVE_DIR]")
            check(stored==raw(Path(sys.argv[2])),"raw recomputation")
        print(json.dumps(audit(stored),sort_keys=True,indent=2))
