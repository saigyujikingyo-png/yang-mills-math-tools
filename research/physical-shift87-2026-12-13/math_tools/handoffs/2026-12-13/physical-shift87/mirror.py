"""Exact 2+1 Z/2 Wilson check of (86) only. No large-beta conclusion."""
from itertools import product


def kernel(nx,ny,r):
    n = nx*ny
    def e(x,y,d):
        return 1 << (2*((x%nx)*ny+(y%ny))+d)
    def reflect(u):
        return sum(e(1-x-(d==0),y,d)
                   for x,y,d in product(range(nx),range(ny),range(2))
                   if u & e(x,y,d))
    faces = [e(x,y,0)|e(x+1,y,1)|e(x,y+1,0)|e(x,y,1)
             for x,y in product(range(nx),range(ny))]
    gauge = {0}
    for x,y in product(range(nx),range(ny)):
        v = e(x,y,0)|e(x,y,1)|e(x-1,y,0)|e(x,y-1,1)
        gauge |= {u^v for u in gauge}
    # For n=2 *sites per direction*, the two parallel directed links are distinct.
    assert len(gauge)==1<<(n-1)
    orbit = {}
    roots = []
    for u in range(1<<(2*n)):
        if u not in orbit:
            for v in gauge:
                orbit[u^v]=len(roots)
            roots.append(u)
    flip = sum(e(x,0,1) for x in range(nx))
    idx = range(len(roots))
    ref = [orbit[reflect(u)] for u in roots]
    ele = [orbit[u^flip] for u in roots]
    def weight(u,tw):
        f=sum(((u&mask).bit_count()%2) << k for k,mask in enumerate(faces))
        return r**(n-(f^tw).bit_count())
    # Half weights combined at one end by similarity.
    electric = {u:sum(r**(2*n-(u^g).bit_count()) for g in gauge) for u in roots}
    def mat(tw):
        return [[weight(u,tw)*electric[roots[orbit[u^v]]] for v in roots] for u in roots]
    T,M = mat(0),mat(1)
    for i,j in product(idx,repeat=2):
        assert M[i][j]==M[ref[i]][ref[j]] and T[i][j]==T[ele[i]][ele[j]]
    def full(P,per):
        if nx==2:
            return sum(P[i][j]*P[j][per[i]] for i,j in product(idx,repeat=2))
        assert nx==3
        return sum(P[i][j]*P[j][k]*P[k][per[i]] for i,j,k in product(idx,repeat=3))
    Z0,Zm,Ze,Zr=full(T,idx),full(M,idx),full(T,ele),full(M,ref)
    assert 0<Zr<=Zm==Ze<Z0
    assert (Z0-Ze)+(Zm-Zr)+Zr==Z0
    return (Z0,Zm,Zr)


def check():
    rows=[kernel(nx,ny,r) for nx,ny in [(2,2),(2,3),(3,2)] for r in (2,3,5)]
    print("finite magnetic and electric traces",len(rows),"first",rows[0])


if __name__=="__main__":
    check()
