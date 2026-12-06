"""Independent checks of theta basis formulas and the exact certificate inputs."""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial
from pathlib import Path
import argparse
import json
import importlib.util

import numpy as np
import sympy as sp
from sympy.physics.wigner import wigner_6j
from scipy.special import ive

def load_local(name):
    location=Path(__file__).resolve().with_name(name+".py")
    spec=importlib.util.spec_from_file_location(name,location)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

spectrum=load_local("two_plaquette_spectrum")
solve=spectrum.solve
validate_exact_racah=spectrum.validate_exact_racah


x,y,c=sp.symbols("x y c",real=True)


@lru_cache(maxsize=None)
def angular_polynomial(n,m,ell):
    norm=lambda n: 2**ell*sp.factorial(ell)*sp.sqrt(
        sp.factorial(n-ell)*(n+1)/sp.factorial(n+ell+1))
    z=sp.symbols("z")
    solid=0
    for (power,),coefficient in sp.Poly(sp.legendre(ell,z),z).terms():
        solid+=coefficient*(c-x*y)**power*((1-x*x)*(1-y*y))**((ell-power)//2)
    return sp.expand(norm(n)*norm(m)*sp.sqrt(2*ell+1)*solid
        *sp.gegenbauer(n-ell,ell+1,x)*sp.gegenbauer(m-ell,ell+1,y))


def casimir_differential(p):
    return (-(1-x*x)*sp.diff(p,x,2)-(1-y*y)*sp.diff(p,y,2)
            -2*(c-x*y)*sp.diff(p,x,y)+3*x*sp.diff(p,x)+3*y*sp.diff(p,y))/4


def exact_differential_check(max_label=4):
    count=0
    for n in range(max_label+1):
        for m in range(max_label+1):
            for ell in range(min(n,m)+1):
                p=angular_polynomial(n,m,ell)
                diag=sp.Rational(n*(n+2)+m*(m+2),4)-sp.Rational(ell*(ell+1),2)
                expected=diag*p
                for other,k in ((ell-1,ell),(ell+1,ell+1)):
                    if 0<=other<=min(n,m):
                        off=-sp.Rational(k,2)*sp.sqrt(
                            sp.Rational(((n+1)**2-k*k)*((m+1)**2-k*k),(2*k-1)*(2*k+1)))
                        expected+=off*angular_polynomial(n,m,other)
                difference=sp.simplify(sp.expand(casimir_differential(p)-expected))
                if difference!=0:
                    raise RuntimeError(("differential Casimir",n,m,ell,difference))
                count+=1
    return {"exact_polynomial_identities":count,"max_outer_label":max_label}


def exact_certificate_crosscheck():
    cert=load_local("two_plaquette_certificate")
    recouplings=0
    for n in range(7):
        for m in range(7):
            for q,weights in cert.recoupling_squared(n,m):
                for ell,actual in enumerate(weights):
                    a,b,jc=sp.Rational(n,2),sp.Rational(m,2),sp.Rational(q,2)
                    expected=sp.simplify((q+1)*(2*ell+1)*wigner_6j(a,b,jc,b,a,ell)**2)
                    numerator,denominator=expected.as_numer_denom()
                    expected=F(int(numerator),int(denominator))
                    if actual!=expected:
                        raise RuntimeError(("exact 6j-square",n,m,q,ell,actual,expected))
                    recouplings+=1
    moments=0
    for n in range(7):
        for ell in range(n+1):
            values=cert.radial_moments(n,ell,10)
            square=sp.Poly(sp.expand(sp.gegenbauer(n-ell,ell+1,x)**2),x)
            normalization=F(4**ell*factorial(ell)**2*factorial(n-ell)*(n+1),factorial(n+ell+1))
            for k,actual in enumerate(values):
                expected=F(0)
                for (power,),coefficient in square.terms():
                    if power%2:
                        continue
                    j=k+power//2
                    # Independent beta-integral evaluation, leaving (1-x^2)^ell
                    # in the weight instead of expanding it into Catalan moments.
                    beta_integral=F(2*factorial(2*j)*factorial(2*ell+2),
                        4**(j+ell+1)*factorial(j)*factorial(ell+1)*factorial(j+ell+1))
                    expected+=int(coefficient)*beta_integral
                expected*=normalization
                if actual!=expected:
                    raise RuntimeError(("independent beta radial moment",n,ell,k,actual,expected))
                moments+=1
    return {"exact_6j_square_equalities":recouplings,
            "independent_exact_beta_integral_moments":moments,
            "audited_certificate_file":"scalar/two_plaquette_certificate.py"}


def free_spectrum_check():
    rows=[]
    for beta in (1,2,4,8):
        result=solve(beta,0,4,40,eigenvalues=5)
        p=float(ive(2,beta)/ive(1,beta))
        expected=np.array([1,p**4,p**4])
        actual=np.array(result["leading_scaled_eigenvalues"][:3])
        difference=float(np.max(np.abs(actual-expected)))
        if difference>2e-12:
            raise RuntimeError(("free analytic spectrum",beta,actual,expected))
        rows.append({"beta":beta,"expected_fundamental_ratio":p**4,
                     "maximum_difference":difference})
    return rows


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    results={
        "casimir_differential":exact_differential_check(),
        "casimir_racah":validate_exact_racah(),
        "exact_certificate_crosscheck":exact_certificate_crosscheck(),
        "free_spectrum":free_spectrum_check(),
    }
    if args.output is not None:
        args.output.parent.mkdir(parents=True,exist_ok=True)
        args.output.write_text(json.dumps(results,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(results,indent=2))


if __name__=="__main__":main()
