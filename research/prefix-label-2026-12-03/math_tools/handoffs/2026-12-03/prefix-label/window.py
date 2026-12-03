"""Deterministic arithmetic for two *different* sufficient criteria. No Monte Carlo inference."""
import argparse
import json
from fractions import Fraction
from math import sqrt,log,exp,tanh,atanh,sinh,isfinite
import mpmath as mp

def first_three(beta,s2,s3,s4):
    """Return endpoints and a safe threshold, using arbitrary precision decimal evaluation."""
    with mp.workdps(60):
        b,x,y,z=map(mp.mpf,map(str,(beta,s2,s3,s4)))
        if not (b>=0 and x>=0 and 0<=z<=x and y*y<=x*z+mp.mpf('1e-52')):
            raise ValueError('Require beta≥0, S2≥S4≥0 and S3²≤S2 S4')
        r=mp.tanh(6*b)
        if x*r*r+mp.mpf('1e-50')<z:raise ValueError('S4>r²S2')
        if b==0 and x!=0:raise ValueError('At zero coupling the inputs agree')
        if b<mp.mpf('.001'):
            c=mp.mpf(2)/3+2*(1+r)*sum(r**(2*k-3)/(2*k+1) for k in range(2,28))
        else:c=((1+r)*12*b-2*r-2*r**2-2*r**3/3)/r**4
        cap=2*x+2*y/3
        return {key:mp.nstr(w,23) for key,w in
                [('Cr',c),('L_lower',cap),('L_upper',cap+c*z),('A_lower',mp.exp(-(cap+c*z)/2))]}

def cutoff(n):
    if n<2: raise ValueError('N≥2 required')
    return Fraction(8,4*n*n-1)

def phi_n(d,n):
    if n<2 or not -1<d<1:raise ValueError
    h=2*atanh(d)
    u=sum(16*d**(2*j-1)/((2*j-3)*(2*j-1)*(2*j+1)) for j in range(2,n+1))
    return d*d*((2-d*d)*(1+d)*h + 2 - (10/3)*(1+d)*d + (1+d)*u)

def harmonic(s,y,w=1.):
    if not (s>0 and 0<y<=w<=1 and y<1):raise ValueError('Need s>0 and 0<y≤w≤1, y<1')
    z=2*y/(1+sqrt(max(0,1-4*y*(1-w))))
    if z>=1:return float('inf')
    return -s*s/(8*log(z))
def gaussian(width,eta):
    if not (width>0 and 0<eta<1):raise ValueError('Need lambda>0 and 0<eta<1')
    return eta**2/(4*width**2*(1-eta**2))

def ceiling(width,delta,w):
    if not (width>0 and delta>=0 and 0<=w<=1):raise ValueError
    if not delta:return 0.
    b=4*width*width*delta
    return min(w,sqrt(b/(1+b))-(1-w)*sqrt(b/(2+b)))

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    sub=ap.add_subparsers(dest='action',required=True)
    for command,args in [('labels','beta S2 S3 S4'),('frequency','s hit w_upper'),
                         ('gaussian','width hit'),('ceiling','width delta w_upper')]:
        p=sub.add_parser(command)
        for key in args.split():p.add_argument(key,type=str if command=='labels' else float)
    sub.add_parser('truncation').add_argument('N',type=int)
    a=ap.parse_args()
    if a.action=='labels':out=first_three(a.beta,a.S2,a.S3,a.S4)
    elif a.action=='frequency':out={'conditional_gap':harmonic(a.s,a.hit,a.w_upper)}
    elif a.action=='ceiling':out={'conditional_ceiling':ceiling(a.width,a.delta,a.w_upper)}
    elif a.action=='gaussian':out={'conditional_gap':gaussian(a.width,a.hit)}
    else:out={'relative_bound':str(cutoff(a.N))}
    print(json.dumps(out,indent=2,allow_nan=False))
if __name__=='__main__':main()
