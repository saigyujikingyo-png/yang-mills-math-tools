"""Read both sampler builds using explicit complex 2 by 2 matrices."""
import importlib.util,tempfile
from pathlib import Path
import numpy as np
import generate,starts
s=importlib.util.spec_from_file_location('old_fixture',generate.prior/'fixture.py')
src=importlib.util.module_from_spec(s)
s.loader.exec_module(src)
def inspect(f,o):
    cols=[]
    for b in (o,o+4):
        for k in range(3):
            def val(t,x=0):
                u=f[(b+t)%8,...,k,:]
                return np.roll(u,-x,axis=2-k).reshape(-1)
            def side(t):
                z=np.stack([val(t),val(3*t),val(2*t,1),val(2*t,-1)])
                return np.stack([val(t),val(2*t),z.mean(axis=0)]),z
            L,A=side(-1);R,B=side(1)
            g,h=val(0),val(4)
            D=L@R.T
            c=np.r_[((D+D.T)/2)[np.triu_indices(3)],(L+R)@g/2,(L+R)@h/2,
                    g@g,(L[1]@val(2,4)+R[1]@val(-2,4))/2,
                    np.sum(A*B)/16,g@val(0,4),g@val(4,4)]
            cols.append(c/g.size)
    return np.mean(cols,axis=0)
def main():
    err=0.;entries=0
    with tempfile.TemporaryDirectory() as tmp:
        for batch,runner in enumerate([generate,starts]):
            exe=Path(tmp)/('c%d'%batch)
            runner.build(exe)
            for i in range(8*batch,8*(batch+1)):
                q=generate.one(exe,i,True)
                a=q[:-34].reshape(src.FRAME_SHAPE)
                assert np.max(abs((a*a).sum(-1)-1))<2e-13
                cuts=np.arange(8)%4==i%4
                changed=np.any(a[1:]!=a[:-1],axis=-1)
                expected=np.ones_like(changed);expected[:,cuts,...,1:]=False
                assert np.array_equal(changed,expected)
                f=src.sources(a)
                m=f[0].copy();m[~cuts]=f[1:,~cuts].mean(0)
                r=np.r_[inspect(f[0],i%4),inspect(m,i%4)]
                err=max(err,float(np.max(abs(q[-34:]-r))))
                entries+=len(r)
    assert err<2e-14 and entries==544
    print(dict(entries=entries,max_abs=err,production=False))
if __name__=='__main__':main()
