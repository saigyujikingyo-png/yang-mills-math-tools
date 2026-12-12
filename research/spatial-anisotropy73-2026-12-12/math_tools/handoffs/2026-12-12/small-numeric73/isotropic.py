"""SO(3) average of the sum of three column dilation energies."""
from moments import F, PRIOR, apply_h, basis, derivatives, inner, tensor
from signed import SCALE
from sphere import add


def ground():
    labels = basis(44,0)
    lines = (PRIOR/"vectors.txt").read_text().splitlines()
    assert lines[0] == "ground" and lines[1+len(labels)] == "scalar"
    return dict(zip(labels,map(int,lines[1:1+len(labels)])))


def insert(tab,key,x):
    if x:
        assert min(key)>=0
        tab[key] = tab.get(key,0)+x


def D(poly):
    # Twice the directional derivative after Gaussian conjugation.
    out = {}
    for (i,j,k,b,c),v in poly.items():
        insert(out,(i-1,j,k,b+1,c),4*i*v)
        insert(out,(i,j-1,k,b,c+1),-4*j*v)
        insert(out,(i,j,k,b,c),4*(j+k+b)*v)
        insert(out,(i,j,k,b+1,c),-v)
    return out


# Terms multiplying the identity in tensor space. Every average is scaled by 15.
AVERAGES = {
    (0,0): [(15,0,0,0)],
    (1,0): [(5,1,0,0)],
    (0,1): [(5,0,1,0)],
    (2,0): [(3,2,0,0),(-4,0,1,0)],
    (1,1): [(1,1,1,0),(6,0,0,1)],
    (0,2): [(3,0,2,0),(-4,1,0,1)],
}
# Terms multiplying the traceless anticommutator with the directional projector.
SPECIAL = {
    (1,0,0): [(10,0,0,0,1)],
    (1,1,0): [(6,1,0,0,1),(4,0,0,0,2)],
    (1,0,1): [(2,0,1,0,1)],
    (2,0,0): [(10,0,0,0,2)],
    (2,1,0): [(2,1,0,0,2)],
    (2,0,1): [(6,0,1,0,2),(4,0,0,1,1)],
}


def operator(w):
    out = {}
    for m in range(3):
        poly={(i,j,k,0,0):v for (i,j,k,l),v in w.items() if l==m}
        d = D(poly)
        p = add((1,D(d)),(14 if m==2 else 6,d),(40 if m==2 else 0,poly))
        for (i,j,k,b,c),v in p.items():
            for coeff,ii,jj,kk in AVERAGES[b,c]:
                insert(out,(i+ii,j+jj,k+kk,m),coeff*v)
        if not m:
            continue
        p = add((4,d),(16,poly)) if m==1 else add((-4,d),(-24,poly))
        for (i,j,k,b,c),v in p.items():
            for coeff,ii,jj,kk,l in SPECIAL[m,b,c]:
                insert(out,(i+ii,j+jj,k+kk,l),coeff*v)
        for (i,j,k,b,c),v in poly.items():
            insert(out,(i,j,k,m),16*v)
    assert SCALE % 20 == 0
    return {t:-(SCALE//20)*v for t,v in out.items() if v}


if __name__ == "__main__":
    for w in (ground(),tensor()):
        K = operator(w)
        n = inner(w,w)
        mean = F(inner(w,K),SCALE*n)
        size = F(inner(K,K),SCALE**2*n)
        print(len(w),len(K),float(mean),float(size-mean**2)**0.5,float(F(15,4)-mean/2))
        if len(w)==972:
            d,t = derivatives(w,n)
            assert mean == (2*d+3*t)/5, (float(mean),float((2*d+3*t)/5))
