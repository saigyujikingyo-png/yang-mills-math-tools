"""Independent full positive-energy verification of a finite shape certificate.

Uses the exact row formulas in cap.py and ../physical-entropy91/spectra.py.
Each delayed bin includes the offset in the Laplace majorant exponent.
"""
from fractions import Fraction as F
from pathlib import Path
from math import floor, ceil
import sys
import json
from cap import extra_rows
from spectra import species


def laplace_error(terms,vol,T):
    """Charge in units (1+y) for the negative part of all Poisson coefficients."""
    if not terms:
        return F(0), 0, 0
    P=1<<192
    smin=min(t for t,_,_ in terms)
    assert 0<smin<=T
    J=ceil(144*T/smin)
    w=min(F(1),smin/2)
    assert 1+F(7,10)+F(49,200)+F(343,6000)>2
    error=(3+w**4)*vol*sum(abs(a)+abs(b) for t,a,b in terms)/(w**4*2**100)
    rows=[]
    for t,p,q in terms:
        assert isinstance(t,F) and 0<t<=T
        base=1-t/T
        rows.append((floor(P*p),floor(P*q),base.numerator,base.denominator))
    lo=[P]*len(rows)
    hi=[P]*len(rows)
    begin=0
    end=4*T
    bad=0
    while begin<J:
        end=min(end,J)
        w=min(F(1),F(4*T,end))
        a,b=(1-w/T).as_integer_ratio()
        # Crucial offset. The power at the start is begin, even in later bins.
        weight=P
        for _ in range(begin):
            weight=weight*a//b
        assert weight>0
        worst=F(0)
        arg=begin
        negatives=[]
        for j in range(begin,end):
            num=0
            for k,(p,q,n,d) in enumerate(rows):
                value=(j+1)*p+q
                num+=value*(lo[k] if value>=0 else hi[k])
                lo[k]=lo[k]*n//d
                hi[k]=-((-hi[k]*n)//d)
            if num<0:
                bad+=1
                negatives.append((j,-num))
                point=F(-num,(j+1)*P*weight)
                if point>worst:
                    worst,arg=point,j
            weight=weight*a//b
            assert weight>0
        cost=(3+w**4)*vol*worst/w**4
        # A second rational moment may be cheaper near the maximum charge.
        if negatives:
            v=min(F(1),F(4*T,arg+4))
            if v!=w:
                a,b=(1-v/T).as_integer_ratio()
                weight=P
                position=0
                alt=F(0)
                for j,charge in negatives:
                    for _ in range(j-position):
                        weight=weight*a//b
                    position=j
                    assert weight>0
                    alt=max(alt,F(charge,(j+1)*P*weight))
                cost=min(cost,(3+v**4)*vol*alt/v**4)
        error+=cost
        begin,end=end,end*2
    return error,J,bad


def certify(path, recenter=None):
    cfg=json.loads(Path(path).read_text())
    if recenter is not None:
        assert recenter>=cfg['T']
        cfg['T']=recenter
    n,T,r=cfg['n'],cfg['T'],F(cfg['r'])
    assert type(n) is int and n>=1 and type(T) is int and T>=6
    assert cfg['depth']==10 and cfg['vel']==[] and cfg['scale']>0
    residual,sheet=extra_rows(n,r,T,[],10)
    added=0
    for k,v in cfg['dual'].items():
        assert type(v) is int and 0<=int(k)<len(sheet)
        label,row,eq,pad=sheet[int(k)]
        c=F(v,cfg['scale'])
        assert eq or c>=0
        residual=residual-c*row-abs(c)*pad
        added+=label[0]=='support'
    kinds=species(n,10)
    assert all(d in kinds for d,t in residual.a)
    error=F(0)
    N=bad=0
    for d in kinds:
        terms=[(t,p,q) for (k,t),(p,q) in residual.a.items() if k==d]
        e,l,b=laplace_error(terms,r**sum(d[:2]),T)
        error+=e
        N+=l
        bad+=b
    assert 1+error>residual.y
    y=(residual.c-error)/(1+error-residual.y)
    coeff=F(3,4)*(1+y)
    info={'rows':len(sheet),'equalities':sum(eq for _,_,eq,_ in sheet),
          'weights':len(cfg['dual']),'support_weights':added,'degrees':N,
          'negative':bad,'constant12':floor(10**12*residual.c),
          'error12':ceil(10**12*error),'coefficient12':floor(10**12*coeff)}
    return coeff,info


if __name__=='__main__':
    assert __debug__
    args=sys.argv[1:]
    new_center=None
    if args and args[0]=='--recenter':
        new_center=int(args[1])
        args=args[2:]
    for f in args or [Path(__file__).with_name('cap.json')]:
        c,info=certify(f,new_center)
        if Path(f).resolve()==Path(__file__).with_name('cap.json').resolve():
            assert c>F(78245,100000)
        print(str(f),info,flush=True)
