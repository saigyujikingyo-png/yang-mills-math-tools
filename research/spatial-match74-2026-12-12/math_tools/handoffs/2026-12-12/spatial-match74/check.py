"""Reproduce the main coefficient arithmetic. The analytic arguments are in the notes."""
from fractions import Fraction as F
from pathlib import Path
import heat
import symbol
import tight
import profiles as p


def enclose(q, limits):
    a,b = q.both()
    l,h = map(F,limits.split())
    assert l<a<=b<h,(q,limits)


def tables():
    p.profiles()
    enclose(p.W,'0.6025196953480380 0.6025196953480387')
    joint=['1.8977794258252 1.8977794258253',
           '-.628546426146 -.628546426143',
           '-.152990917318 -.152990917271',
           '.05875382874676 .05875382874677']
    limits = [joint+['.02678383 .02678582'],
              joint+['.07087533 .07087724'],
              ['2.2696384879381 2.2696384879382',
               '-.797533162754 -.797533162753',
               '-.319430472384 -.319430472347',
               '.07026630662275 .07026630662276',
               '-.00508331 -.00508260']]
    for row,data in zip(limits,[p.E,p.T,p.scalar]):
        for q,x in zip(p.coeffs(data),row):
            enclose(q,x)
    for j in [1,2,3,4]:
        assert sum(F(w,i**j) for i,w in enumerate([4,-96,324,-256],1))==int(j==4)
    # Spherical identity using a real rank-three Gram matrix.
    for r in (p.E,p.T,p.scalar,p.ground):
        e,m,z,r4,x,u=r
        avg=(3*r4-8*e/3)/5
        if r is p.E or r is p.T:
            u=(2*p.E[-1]+3*p.T[-1])/5
        assert (avg-u).a < 0 < (avg-u).b
    # Moment factors of the fundamental and adjoint of SU(2).
    assert F(2*3**2,2*3)==3 and F(3*8**2,3*8)==8
    assert (F(8)-3)/4==F(5,4)
    tab,df,da=tight.rows()
    refine=[('.0267848217 .0267848226','-1.13250947321 -1.13250947319'),
            ('.0708762784 .0708762793','-.85742651956 -.85742651954'),
            ('-.005082948 -.005082932','-1.61035077852 -1.61035077851')]
    for (tag,x,y),(l,r) in zip(tab,refine):
        enclose(x,l)
        enclose(y,r)
    enclose(df,'.0440914566962 .0440914566968')
    enclose(da,'1.100331814618 1.100331814634')
    tight.tight()
    print("Table enclosures passed")


def sources():
    # Standalone replay includes all four proof directories as siblings.
    d=Path(__file__).resolve().parent.parent
    for child in ('small-numeric74','small-coulomb74','small-shape74'):
        assert (d/child/'check.py').is_file()


if __name__=="__main__":
    if not __debug__:
        raise SystemExit('Assertions are required')
    heat.main()
    symbol.algebra()
    symbol.weights()
    tables()
    sources()
