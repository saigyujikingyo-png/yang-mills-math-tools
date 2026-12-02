"""Exact Wilson loop objectives for a fixed Casimir difference or a drift interval.

All coordinates, b and ell are in physical units. step_links specifies the
number of lattice links per unit (b, ell and s need only be commensurate with
the lattice). Input reflection and continuum matching are supplied by the caller.
"""
import argparse
from collections import defaultdict
from fractions import Fraction as F
import json

if __package__:
    from .casimir_dyadic_drift import interval_rows
    from .energy_range_wilson_loops import loop_products, parse_reader
else:
    from casimir_dyadic_drift import interval_rows
    from energy_range_wilson_loops import loop_products, parse_reader


ZERO = (0,0,0,0)


def translate_add(target, source, shift, scale):
    for point, coefficient in source.items():
        key = tuple(a+b for a,b in zip(point,shift))
        target[key] += scale*coefficient


def laplacian(stencil, ell):
    result = defaultdict(F)
    translate_add(result,stencil,ZERO,-8/ell**2)
    for axis in range(4):
        for step in (-ell,ell):
            delta = list(ZERO)
            delta[axis] = step
            translate_add(result,stencil,delta,1/ell**2)
    return {k:v for k,v in result.items() if v}


def raw_stencil(rows, b, ell):
    """Expand C,B,D of the once-differenced point reader into W(t,space)."""
    b,ell = F(b),F(ell)
    if min(b,ell) <= 0:
        raise ValueError("positive buffer and difference length required")
    base = {(0,0,0,b):1,(0,0,0,2*b):-2,(0,0,0,3*b):1}
    first = laplacian(base,ell)
    kernels = (base,first,laplacian(first,ell))
    terms = defaultdict(F)
    for s,coefficients in rows.items():
        for kernel,coefficient in zip(kernels,coefficients):
            if coefficient:
                translate_add(terms,kernel,(0,0,0,F(s)),coefficient)
    result = {k:v for k,v in terms.items() if v}
    if any(point[3] <= 0 for point in result):
        raise ValueError("the expanded raw time separations must be positive")
    return result


def ruler_row(t, ell, q):
    t,ell,q = F(t),F(ell),F(q)
    if t <= ell or ell <= 0 or not 0 < q < 1:
        raise ValueError("the ruler requires t > ell > 0 and 0 < q < 1")
    return {t:(2-q-1/q,ell**2,0)}


def compile_loops(raw, stencil):
    stride, periods, left, right = parse_reader(raw)
    grouped = defaultdict(F)
    for point,coeff in stencil.items():
        links = [F(x)*stride for x in point]
        if any(x.denominator != 1 for x in links):
            raise ValueError("physical offsets must lie on the supplied lattice")
        shift = tuple(int(x)%p if p else int(x) for x,p in zip(links,periods))
        grouped[shift] += coeff
    output = defaultdict(F)
    for shift,coeff in grouped.items():
        if coeff:
            translated = [(tuple(x+y for x,y in zip(base,shift[:3]+(0,))),path,w)
                          for base,path,w in right]
            for path,w in loop_products(left,translated,shift[3],periods).items():
                output[path] += coeff*w
    return {k:v for k,v in output.items() if v}


def checks():
    t,ell,b,q = map(F, (8,1,2,"2/3"))
    stencil = raw_stencil(ruler_row(t,ell,q),b,ell)
    assert sum(stencil.values()) == 0
    for x in (F(1,2),F(2,3),F(4,5)):
        # Cosines of k_i ell chosen as rational unit-circle points.
        cosines = (F(3,5),F(-5,13),F(0))
        def mode(point):
            spatial = [i for i,k in enumerate(point[:3]) if k]
            return x**int(point[3])*(cosines[spatial[0]] if spatial else 1)
        actual = sum(c*mode(point) for point,c in stencil.items())
        symbol = x+1/x+2*sum(cosines)-8
        assert actual == x**int(t+b)*(1-x**int(b))**2*(symbol-(q+1/q-2))
    # Independent one-dimensional tests for both interval rows with two Casimir powers.
    rows = interval_rows(3,7,2,3,"3/4","5/4")
    x = F(3,5)
    symbol = x+1/x-2
    for row in rows:
        coefficients = raw_stencil(row,b,ell)
        actual = sum(c*x**int(k[3]) for k,c in coefficients.items())
        exact = sum(x**int(s+b)*(1-x**int(b))**2*(a+b1*symbol+d*symbol**2)
                    for s,(a,b1,d) in row.items())
        assert actual == exact
    path = [1,2,-1,-2]
    term = {"offset":[0]*4,"path":path,"weight":1}
    raw = {"step_links":1,"left":[term],"right":[term]}
    loops = compile_loops(raw,stencil)
    assert loops and sum(loops.values()) == 0
    raw["right"] = [{"offset":[0]*4,"path":[],"weight":1}]
    assert not compile_loops(raw,stencil)
    return {"plane_wave_checks":3,"quadratic_Casimir_rows":2,
            "finite_ruler_raw_points":len(stencil),"example_plaquette_loops":len(loops)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--ruler",nargs=2,metavar=("TIME","Q"))
    mode.add_argument("--interval",nargs=6,metavar=("U","V","LAMBDA","SQRT_GAMMA","Z1","Z2"))
    parser.add_argument("--b",type=F,default=F(1))
    parser.add_argument("--ell",type=F,default=F(1))
    parser.add_argument("--reader",type=argparse.FileType("r"))
    args = parser.parse_args()
    if args.ruler or args.interval:
        rows = ([ruler_row(args.ruler[0],args.ell,args.ruler[1])] if args.ruler
                else interval_rows(*args.interval))
        reader = json.load(args.reader) if args.reader else None
        result = []
        for row in rows:
            stencil = raw_stencil(row,args.b,args.ell)
            if reader is not None:
                result.append([{"path":list(k),"coefficient":str(v)}
                               for k,v in sorted(compile_loops(reader,stencil).items())])
            else:
                result.append([{"xyzt":list(map(str,k)),"coefficient":str(v)}
                               for k,v in sorted(stencil.items())])
        print(json.dumps({"require":"nonnegative" if args.ruler else "nonpositive",
                          "objectives":result},indent=2))
    else:
        print(json.dumps(checks(),indent=2))
