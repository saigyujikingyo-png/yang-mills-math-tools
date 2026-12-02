"""Two- and three-replica lower bounds on the common endpoint mass of odd arms."""
from dataclasses import dataclass
from fractions import Fraction
from itertools import product

import numpy as np
from scalar.mixed_odd_translation import ising_slice


def arm(matrix,translations,r):
    pos=np.zeros_like(matrix);signed=np.zeros_like(matrix)
    for a,b,c in product(range(2),repeat=3):
        shifted=matrix[:,translations[(a+r*c)%3,b]]
        pos+=shifted;signed+=(-1)**(a+b+c)*shifted
    return pos,signed


def z2_wilson():
    """Positive integer representative of the Gauss-projected isotropic transfer at beta=ln(2)."""
    nx,ny=3,2
    def site(x,y):return x%nx+nx*(y%ny)
    def nxt(s,mu):return site(s%nx+(mu==0),s//nx+(mu==1))
    def link(x,y,mu):return 2*site(x,y)+mu
    tree={link(x,y,0)for y in range(ny)for x in range(nx-1)}|{link(0,0,1)}
    chords=[e for e in range(12)if e not in tree]
    rep=np.array([sum(((h>>i)&1)<<e for i,e in enumerate(chords))for h in range(1<<len(chords))])
    cuts=np.array([sum(((((g<<1)>>s)^((g<<1)>>nxt(s,mu)))&1)<<(2*s+mu)
                           for s in range(6)for mu in range(2))for g in range(32)])
    orbit=rep[:,None]^cuts[None,:]
    np.testing.assert_array_equal(np.sort(orbit.flatten()),np.arange(4096))
    canonical=np.empty(4096,dtype=int)
    canonical[orbit]=np.arange(len(rep))[:,None]
    translation={}
    for dx,dy in product(range(nx),range(ny)):
        moved=sum(((rep>>e)&1) << link((e//2)%nx+dx,(e//2)//nx+dy,e%2)for e in range(12))
        translation[dx,dy]=canonical[moved]
    faces=[(1<<link(x,y,0))^(1<<link(x+1,y,1))^(1<<link(x,y+1,0))^(1<<link(x,y,1))
           for y in range(ny)for x in range(nx)]
    weights=np.array([i.bit_count()for i in range(4096)])
    plaq=1-2*(weights[rep[:,None]&np.array(faces)]%2)
    unhappy=(6-plaq.sum(axis=1))//2
    kin=np.sum(4**(12-weights[orbit]),axis=1)
    ids=np.arange(len(rep));diff=ids[:,None]^ids[None,:]
    # Fourier positivity of the complete electric kernel, followed by magnetic conjugation.
    assert np.min((1-2*(weights[ids[:,None]&ids[None,:]]%2))@kin)>0
    transfer=kin[diff].astype(object)*(2**(12-unhappy[:,None]-unhappy[None,:])).astype(object)
    for shift in translation.values():assert np.array_equal(transfer,transfer[np.ix_(shift,shift)])
    assert np.array_equal(transfer,transfer.T)
    return transfer,translation,plaq


def powers(t,half):
    out=[np.eye(len(t),dtype=t.dtype),t]
    for _ in range(2,2*half):out.append(t@out[-1])
    return out


@dataclass(frozen=True)
class Interval:
    lo: Fraction
    hi: Fraction
    def __add__(self,b):return Interval(self.lo+b.lo,self.hi+b.hi)
    def center(self):return float((self.lo+self.hi)/2)
    def width(self):return float(self.hi-self.lo)


ZERO=Interval(Fraction(0),Fraction(0))
UNIT=Interval(Fraction(1),Fraction(1))
SCALE=2**80


def rational_sum(n,d,upper):
    """Outward dyadic rounding of every term, using Python integers."""
    n=np.asarray(n,dtype=object);d=np.asarray(d,dtype=object)
    d=np.broadcast_to(d,n.shape);ok=d!=0
    if np.any(n[~ok]!=0)or np.any(d[ok]<0):raise ArithmeticError("bad rational endpoint")
    nums=n[ok]*SCALE
    vec=-((-nums)//d[ok])if upper else nums//d[ok]
    return Fraction(int(vec.sum()),SCALE)


def sum_box(num,den,numhi=None,denhi=None):
    return Interval(rational_sum(num,den,False),
                    rational_sum(num if numhi is None else numhi,den if denhi is None else denhi,True))


def positive_gain(p,q):
    if p.hi<=0:return ZERO
    if q.lo<=0:raise ArithmeticError("unresolved replica cost")
    return Interval(max(p.lo,0)**2/(2*q.hi),p.hi**2/(2*q.lo))


def exact_wilson():
    transfer,tr,plaq=z2_wilson();half=4;pws=powers(transfer,half)
    center=[arm(pws[half],tr,r)for r in range(3)]
    total=sum(int(np.sum(s*s))for s,d in center);n=sum(int(np.sum(d*d))for s,d in center)
    assert n>0 and np.count_nonzero(center[0][1])==0
    # Fixed test uses only ordinary spatial plaquettes and the prescribed arm shifts.
    overlap=(plaq@plaq.T).astype(object)
    diagnostics=[]
    for k in (1,2,3):
        acc={name:ZERO for name in ("bayes","ideal","pmax","three_bins","magnetic_bins","p","q","badp","plainp")}
        kt=pws[k]
        for r,(sc,d)in enumerate(center):
            if r==0:continue
            early,_=arm(pws[half-k],tr,r);late,_=arm(pws[half+k],tr,r)
            np.testing.assert_array_equal(kt@sc,late)
            # Dyadic intervals inside the only matrix product requiring division.
            def sign_part(sign):
                t=np.maximum(sign*d,0)**2*SCALE
                return kt@(t//sc),kt@(-((-t)//sc))
            alo,ahi=sign_part(1);blo,bhi=sign_part(-1)
            mlo,mhi=alo+blo,ahi+bhi
            acc["bayes"]+=sum_box(early*np.minimum(alo,blo),SCALE*n,early*np.minimum(ahi,bhi))
            acc["ideal"]+=sum_box(early*alo*blo,SCALE*n*mlo,early*ahi*bhi,SCALE*n*mhi)
            acc["pmax"]+=sum_box(2*early*(kt@np.maximum(d,0))*(kt@np.maximum(-d,0)),n*late)
            phi=arm(overlap,tr,r)[1]
            plus,minus=phi>0,phi<0
            xp,xm=kt@(sc*plus),kt@(sc*minus)
            dp,dm=kt@(d*plus),kt@(d*minus)
            acc["p"]+=sum_box(-2*early*dp*dm,n*late)
            acc["badp"]+=sum_box(-early*(dp*dp+dm*dm),n*late)
            e_mean=kt@d
            acc["plainp"]+=sum_box(-early*e_mean**2,n*late)
            acc["q"]+=sum_box(2*early*xp*xm*mlo,n*SCALE*late**2,2*early*xp*xm*mhi)
            def restricted(cells):
                aa=np.zeros_like(sc);bb=aa.copy();aa_hi=aa.copy();bb_hi=aa.copy()
                for xp_bin,dp_bin in cells:
                    denom=np.where(xp_bin==0,1,xp_bin)
                    assert not np.any((xp_bin==0)&(dp_bin!=0))
                    for sig,low,hi in ((1,aa,aa_hi),(-1,bb,bb_hi)):
                        v=np.maximum(sig*dp_bin,0)**2*SCALE
                        low+=v//denom;hi+=-((-v)//denom)
                assert not np.any((mlo==0)&(mhi!=0))
                return sum_box(early*aa*bb,SCALE*n*mhi,early*aa_hi*bb_hi,SCALE*n*mlo)
            acc["three_bins"]+=restricted([(xp,dp),(xm,dm),(late-xp-xm,e_mean-dp-dm)])
            patterns=((plaq<0)@(2**np.arange(6)))
            cells=[np.flatnonzero(patterns==k) for k in np.unique(patterns)]
            assert len(cells)==32 and all(len(h)==4 for h in cells)
            acc["magnetic_bins"]+=restricted((kt[:,h]@sc[h],kt[:,h]@d[h])for h in cells)
        a=acc;two=positive_gain(a["p"],UNIT);three=positive_gain(a["p"],a["q"])
        ideal_two=positive_gain(a["pmax"],UNIT)
        assert 0<two.lo<=two.hi<three.lo<=three.hi<a["ideal"].lo
        assert a["badp"].hi<0 and a["plainp"].hi<0
        assert a["bayes"].hi/2<a["ideal"].lo<=a["ideal"].hi<a["bayes"].lo
        assert a["three_bins"].hi>=three.lo and a["magnetic_bins"].hi>=a["three_bins"].lo
        assert a["ideal"].hi>=a["magnetic_bins"].lo and ideal_two.hi<=Fraction(1,8)
        diagnostics.append(dict(k=k,**acc,two=two,three=three,ideal_two=ideal_two))
    return Fraction(n,total),diagnostics


def exact_binary():
    flip=Fraction(1,5)
    # Independently exclude any need to know g's magnitude or sign on individual paths.
    for amplitude in (Fraction(1),Fraction(1,5),Fraction(1,29)):
        u=amplitude**2;p=q=Fraction(0)
        for y in (-1,1):
            for c1,c2,c3 in product((-1,1),repeat=3):
                conditional=lambda c:(1-flip)if c==y else flip
                mass=conditional(c1)*conditional(c2)*conditional(c3)/2
                h=int(c1!=c2)
                for s1,s2,s3,s4 in product((-1,1),repeat=4):
                    weight=mass
                    for c,sign in zip((c1,c2,c3,c3),(s1,s2,s3,s4)):
                        weight*=(1+sign*c*amplitude)/2
                    p-=weight*h*s1*s2;q+=weight*h*h*s3*s4
        assert p*p/(2*u*u)==Fraction(32,625)
        assert p*p/(2*u*q)==flip*(1-flip)==Fraction(4,25)
    for rare in (Fraction(1),Fraction(1,5),Fraction(1,29)):
        # Endpoint independent of the center; g=+/-1 with probability rare/2 each.
        u=rare;p=rare*rare/2;q=p*u
        assert p*p/(2*u*u)==rare**2/8 and p*p/(2*u*q)==Fraction(1,4)


def ising():
    t,tr=ising_slice();pws=powers(t,4)
    bits=(np.arange(len(t))[:,None]>>np.arange(9))&1
    spins=2*bits-1
    local=(spins@spins.T).astype(float)
    out=[]
    for k in (1,2,3):
        n=p=q=ideal=risk=bad=0.
        for r in (1,2):
            sc,d=arm(pws[4],tr,r);n+=np.sum(d*d)
            early,_=arm(pws[4-k],tr,r);late,_=arm(pws[4+k],tr,r)
            kt=pws[k];a=kt@(np.maximum(d,0)**2/sc);b=kt@(np.minimum(d,0)**2/sc);m=a+b
            ideal+=np.sum(early*np.divide(a*b,m,out=np.zeros_like(m),where=m>0))
            risk+=np.sum(early*np.minimum(a,b))
            phi=arm(local,tr,r)[1];pm=phi>0;mm=phi<0
            xp,xm=kt@(sc*pm),kt@(sc*mm);dp,dm=kt@(d*pm),kt@(d*mm)
            p-=2*np.sum(early*dp*dm/late);q+=2*np.sum(early*xp*xm*m/(late*late))
            bad-=np.sum(early*(dp*dp+dm*dm)/late)
        two=max(p,0)**2/(2*n*n);three=max(p,0)**2/(2*q*n)
        assert 0<two<=three<=ideal/n<=risk/n<=.5+1e-14 and bad<0
        out.append((k,p/n,q/n,two,three,ideal/n,risk/n,bad/n))
    np.testing.assert_allclose([v[6]for v in out],[.33563,.43928,.46946],atol=6e-6)
    return out


if __name__=="__main__":
    exact_binary()
    u,actual=exact_wilson()
    print("3x2 periodic spatial Gauss-projected Z2 Wilson beta=log(2), B=4, u",float(u))
    print("k     P/u        Q/u       two-copy   three-copy   best      Bayes     agreeing P/u")
    for r in actual:
        print(r["k"],*(f"{r[key].center():.10g}"for key in ("p","q","two","three","ideal","bayes","badp")))
    print("k  best simplified two  three overlap-sign bins  all plaquette-pattern bins")
    for r in actual:print(r["k"],*(f"{r[key].center():.10g}" for key in ("ideal_two","three_bins","magnetic_bins")))
    print("maximum directed rational interval width",max(v.width()for row in actual for v in row.values()if isinstance(v,Interval)))
    print("3x3 Ising slice, ordinary signed spin-overlap feature")
    for row in ising():print(row[0],*(f"{v:.9g}"for v in row[1:]))
