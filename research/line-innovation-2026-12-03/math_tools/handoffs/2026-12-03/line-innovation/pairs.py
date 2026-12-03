"""Check private pairs including periodic seams and tangential inverse-covariance constants."""
from itertools import product
from fractions import Fraction as Q
import json,numpy as np
from scipy.special import ive
def colours(L):
    return list(map(int,'0123'*(L//4) if L%4==0 else '012012'+'0123'*((L-6)//4)))
def seams():
    colours_checked=0
    for L in range(4,514,2):
        c=colours(L)
        assert len(c)==L and all(c[i]!=c[(i+j)%L] for i in range(L) for j in (1,2))
        colours_checked+=L
    pairs=0
    # Axis order: x,y,z,t. Check all elementary faces meeting any selected pair.
    for dims in product((4,6), (4,6,8,10,14),(4,6),(4,6)):
        table={}
        dye=colours(dims[1])
        def step(k,i):
            a=list(k)
            a[i]=(a[i]+1)%dims[i]
            return tuple(a)
        for k in product(*(range(i) for i in dims)):
            x,y,z,t=k
            color=((x+t)%2,dye[y])
            for edge in (k,step(k,1)):
                table.setdefault(edge,{})
                assert color not in table[edge]
                table[edge][color]=k
            pairs+=1
        for k in table:
            for j in (0,1,3):
                a,b=table[k],table[step(k,j)]
                together=a.keys()&b.keys()
                assert len(together)==int(j==1)
                for c in together:assert a[c]==b[c]==k
    return colours_checked,pairs
def bounds():
    count=0
    for j in range(801):
        r=Q(j,11)
        assert 4*(6*(8+r)+r*r)-3*(4+r)*(8+r)==(r-6)**2+60
        assert (4+r)*(3+2*r)/3<=4+r+Q(16,9)+Q(5,3)*r*r
        b=Q(2)+r
        assert (4+6*b+Q(16,9))*(4+6*b)+Q(20,3)*b*b<=Q(700,9)*b*b
        count+=1
    assert Q(9,5600)/6==Q(3,11200)
    return count
def sphere():
    count=0
    for r in np.geomspace(.000001,100000,121):
        a,b,c=ive([1,2,3],r)
        u=b/(r*a)
        v=1-3*u-(b/a)**2
        f=3*c/(r*r*a)
        assert u>=1/(4+r) and v>=3/((4+r)*(3+2*r))
        assert f<=4*u*u
        count+=1
    return count
def gaps():
    count=0
    for n in range(2,12):
        D=(np.eye(n)-np.roll(np.eye(n),1,axis=0))/2
        for i in range(1,2**n-1):
            y=np.array([(i>>k)&1 for k in range(n)],bool)
            w=max(map(len,(''.join('1' if v else '0' for v in y)*2).split('0')))
            x=D[:,y]
            a=np.linalg.eigvalsh(x.T@x)[0]
            assert abs(a-np.sin(np.pi/(2*w+2))**2)<1e-13
            assert a+1e-14>=1/(w+1)**2
            count+=1
    return count
if __name__=='__main__':
    c,n=seams()
    print(json.dumps(dict(cycle_positions=c,selected_pairs=n,scalar=bounds(),sphere=sphere(),bands=gaps()),indent=2))
