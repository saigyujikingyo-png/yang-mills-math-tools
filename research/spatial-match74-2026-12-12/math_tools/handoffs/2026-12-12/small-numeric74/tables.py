"""Decimal endpoints are exact input intervals for the printed tables."""
from fractions import Fraction as F
from math import isqrt


class I:
    def __init__(self,a,b=None):
        if b is None:
            if isinstance(a,I):
                self.lo,self.hi=a.lo,a.hi
                return
            if isinstance(a,str) and len(a.split())==2:
                a,b=a.split()
            else:
                b=a
        assert not isinstance(a,float) and not isinstance(b,float)
        self.lo,self.hi=F(a),F(b)
        assert self.lo<=self.hi

    def __neg__(self):
        return I(-self.hi,-self.lo)

    def __add__(self,y):
        y=I(y)
        return I(self.lo+y.lo,self.hi+y.hi)

    __radd__=__add__

    def __sub__(self,y):
        return self+(-I(y))

    def __rsub__(self,y):
        return y+(-self)

    def __mul__(self,y):
        y=I(y)
        values=[x*v for x in (self.lo,self.hi) for v in (y.lo,y.hi)]
        return I(min(values),max(values))

    __rmul__=__mul__

    def reciprocal(self):
        assert self.lo*self.hi>0
        return I(1/self.hi,1/self.lo)

    def __truediv__(self,y):
        return self*I(y).reciprocal()

    def __rtruediv__(self,y):
        return y*self.reciprocal()

    def __pow__(self,k):
        assert isinstance(k,int) and k>=0
        x=I(1)
        for _ in range(k):
            x=x*self
        return x

    def sqrt(self):
        assert self.lo>=0
        d=10**33
        return I(F(isqrt(int(d*d*self.lo)),d),F(1+isqrt(int(d*d*self.hi)),d))

    def inside(self,other):
        other=I(other)
        assert other.lo<self.lo<=self.hi<other.hi,(str(self),str(other))
        return self

    def __str__(self):
        return self.display(14)

    def display(self,k):
        D=10**k
        def decimal(m):
            a,b=divmod(abs(m),D)
            return ("-" if m<0 else "")+str(a)+"."+str(b).zfill(k)
        return "("+decimal((D*self.lo)//1)+","+decimal(-((-D*self.hi)//1))+")"


BASIC = dict(zip(("ground","tensor","scalar"),[
    ["4.116719734879705 4.116719734879708","3.9014424755213 3.9014424755214",
     "1.312322747375 1.312322747379","18.348702 18.348709","1.1076714 1.1076718"],
    ["6.01449916070493 6.01449916070497","5.989313256531 5.989313256536",
     "3.0004227044 3.0004227049","41.623160 41.623259","4.380340 4.380357"],
    ["6.386358222817852 6.386358222817854","6.5506440589517 6.5506440589520",
     "4.8369147706 4.8369147710","56.120014 56.120045","8.156606 8.156615"],
]))
EXTRA = dict(zip(BASIC,[
    ["18.348705429404 18.348705429407","1.10767161628 1.10767161636",
     "15.098505896941 15.098505896943","11.092433915109 11.092433915111",
     "11.4631524 11.4631544","-.24660277 -.24660250"],
    ["41.62320917930 41.62320917944","4.380348688 4.380348717",
     "30.05050300603 30.05050300608","13.84811248678 13.84811248683",
     "28.369951 28.370014","-.824571 -.824562",
     "5.62109420835 5.62109420841","-1.100331814633 -1.100331814619",
     ".3969615 .3969628"],
    ["56.120029612315 56.120029612319","8.15660977 8.15661031",
     "38.827123848299 38.827123848302","16.065700826081 16.065700826083",
     "41.343938 41.343966","-1.673750 -1.673745"],
]))
BKEY="e m p r4 gamma".split()
EKEY="r4 gamma force iso mixed_force mixed_iso du cub mixed_cub".split()
BRANCH={"g":("ground",0),"T":("tensor",0),"E":("tensor",F(3,5)),
        "T2":("tensor",F(-2,5)),"s":("scalar",0)}


def fixed():
    data={}
    for name in BASIC:
        data[name]=dict(zip(BKEY,map(I,BASIC[name])))
        data[name].update(zip(EKEY,map(I,EXTRA[name])))
    result={}
    for tag,(name,z) in BRANCH.items():
        d=data[name].copy()
        d["U"]=(3*d["r4"]-8*d["e"]/3)/5+z*data["tensor"]["du"]
        d["A"]=F(15,4)-d["iso"]/2+z*data["tensor"]["cub"]
        d["M"]=(-d["mixed_iso"]/2+z*data["tensor"]["mixed_cub"]
                -d["mixed_force"]/6-d["U"]/6)
        d["N"]=d["M"]+4*d["e"]/9
        d["third"]=d["A"]-d["force"]/6
        result[tag]=d
    return result


ASYMPTOTIC=(I(".1505233062938386 .1505233062938387"),
            I("-.0014488846952871 -.0014488846952870")/2,
            I(".0127900860560560 .0127900860560561")/2,
            I(".60251969534691 .60251969534917")/12)


def coefficients(shape=None,L=None):
    if shape is None:
        shape=ASYMPTOTIC
    d,A,B,G=shape
    iL2=F(1,L*L) if L else 0
    data=fixed()
    result={}
    for tag in ("T","E","T2","s"):
        out={k:data[tag][k]-data["g"][k] for k in
            ("e","m","p","r4","gamma","U","third","M","N")}
        out["d1"]=out["e"]
        out["d2"]=-2*d*out["m"]
        out["d3"]=-4*d*d*out["p"]+out["third"]*iL2/4
        out["j4"]=B*out["r4"]
        out["jU"]=(2*A-B)*out["U"]
        out["jR"]=-8*d**3*out["gamma"]
        out["jM"]=d*iL2*out["N"]
        out["j"]=out["j4"]+out["jU"]+out["jR"]+out["jM"]
        out["jG"]=G*out["e"]
        out["d4"]=out["j"]+out["jG"]
        out["a"]=out["d2"]/out["e"]
        out["b"]=out["d3"]/out["e"]
        out["c"]=out["j"]/out["e"]
        result[tag]=out
    s=result["s"]
    for tag,out in result.items():
        out["r1"]=out["a"]-s["a"]
        out["r2"]=out["b"]-s["b"]-s["a"]*out["r1"]
        out["dc"]=out["c"]-s["c"]
        out["r3"]=out["dc"]-s["a"]*out["r2"]-s["b"]*out["r1"]
    return result


def show(table,fields,k):
    print(" | ".join(fields.split()))
    for tag,d in table.items():
        print(tag," | ".join(d[x].display(k) for x in fields.split()))


if __name__=="__main__":
    show(fixed(),"U A M N",11)
    c=coefficients()
    show(c,"e r4 U gamma third M N",9)
    show(c,"j4 jU jR j jG d4",10)
    show(c,"d1 d2 d3 d4",10)
    show(c,"a b dc r1 r2 r3",10)
