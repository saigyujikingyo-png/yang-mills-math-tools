"""No-gap and isolated-top diagnostics, actual Markov conditioning and sign cutoff."""
from fractions import Fraction as Q
from math import comb,ceil
import json


def cut(beta, a, H):
    floor = Q(1,2*3**ceil(12*beta))
    bound = 4*3**ceil(24*beta)
    M=4
    while True:
        width=floor/(32*bound*M)
        leak=2*width*bound*(2*width)**(M-1)/(1-2*width)
        hit=width*floor/M
        assert 2*width*(floor*M/(M*M-1)-bound*2*width/(1-2*width)) >= hit
        if leak*(H+1/floor) <= hit*a/2:
            return M
        M+=4


def test():
    c=lambda i: Q(1,comb(i+6,6))
    rows=[]
    for n in (2,8,32,128,512,2048,8192):
        rho=c(2*n+1)/c(2*n)
        w=lambda j: c(j+2)-2*rho*c(j+1)+rho**2*c(j)
        lost=1-w(2*n+2)/w(2*n)
        drift=1-w(2*n+1)/w(2*n)
        assert 0<drift<=lost<=2*drift
        assert drift == Q(16*n+44,(2*n+7)*(2*n+9))
        rows.append(dict(n=n, single_step=str(drift), full_past=str(lost),
                         ordinary=str(1-c(2*n+2)/c(2*n))))
    x,y=Q(4,5),Q(3,5)
    cm=lambda j: (x**j+y**j)/2
    isolated=[]
    for n in (2,4,8,16,32):
        rho=cm(2*n+1)/cm(2*n)
        W=cm(2*n+2)-rho*cm(2*n+1)
        assert W==(x*y)**(2*n)*(x-y)**2/(4*cm(2*n))
        isolated.append(str(W/y**(2*n)))
    return dict(no_gap_gaussian=rows, isolated_W_div_y2n=isolated,
                sign_cut_orders=[[cut(b,Q(1,2**r),5) for r in (20,100,500,1000)]
                                 for b in (Q('2.299188'),Q('2.510363'))])


if __name__ == '__main__':
    print(json.dumps(test(),indent=2,sort_keys=True))
