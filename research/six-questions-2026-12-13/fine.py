"""A conditional two-period gate by outward rational intervals, no libraries."""
from fractions import Fraction as Q
from spectrum import require, root, log_hi
from twoheight import TAU, ETA, ZETA, exponential
from collections import Counter
import json

GRID=10**56
def roundq(x,above=True):
    x=Q(x)
    return Q((x*GRID).__ceil__() if above else (x*GRID).__floor__(),GRID)

def power(x,t,above=True):
    """Directed power, 0<=x<=1 and t>=0. Monotone roots and products only."""
    require(0<=x<=1 and t>=0,"power range")
    n=12
    z=(t*(2**n)).__floor__() if above else (t*(2**n)).__ceil__()
    whole,bits=divmod(z,2**n)
    a=roundq(x,above)
    y=Q(1)
    while whole:
        if whole&1:y=roundq(y*a,above)
        whole//=2
        if whole:a=roundq(a*a,above)
    a=roundq(x,above)
    for j in range(n-1,-1,-1):
        if bits==0:break
        a=root(a,upper=above,places=56)
        if (bits>>j)&1:y=roundq(y*a,above)
    return y

def expup(x):
    return roundq(exponential(x)[1])

def cutoff(M,n,t):
    r=Q(1,M)
    return min((n*t-r)/(1-r),(1-r)/(n*t-r))

def calc(M,p,left,right,T=TAU):
    """Subinterval [left,right] of u_2 at time 1/M. Failure need not refute a gap."""
    require(type(M)==int and M>=12 and Q(1,3)<p<=Q(1,2),"start")
    require(all(type(x) in (int,Q) for x in (p,left,right)),"rational only")
    require(0<=left<=right<=1,"interval")
    q=Q(7,4)
    if (1/p-1)*power(right,M/q-1)<Q(1,55):
        return 'first'
    if left==0:return 'split'
    if p==Q(1,2):
        b=roundq((1-root(left,upper=False,places=56))**2)
    else:
        def zero(x):
            g=p*(1+x)
            return roundq((g-root(g*g+(1-p)*(p*(1+x)**2-1-x*x),False,56))/(1-p))
        if min((p*(1+w))**2+(1-p)*(p*(1+w)**2-1-w*w) for w in (left,right))<0:
            return 'split'
        b=max(zero(left),zero(right))
    if b>=1 or 2*p*(1+left+b)<=b:return 'split'
    # tail <= b for all x in this interval. Check the quadratic itself at both ends.
    for x in (left,right):
        require(p*(1+x+b)**2>=1+x*x+b*b,"mass")
    if power(right,M/q)+power(b,M/q)<Q(1,55):
        return 'first+tail'
    require(type(T)==Q and Q(1,2)<T<1,"orientation")
    ell=1/(1-T*T)
    cb=Q(200,297)*(1+ell+ell**2)
    r=Q(1,M)
    gamma=roundq(log_hi(1/p)/(1-r*r))
    c=cutoff(M,1,T)
    vlo=roundq(power(left,T*M/c,False)/expup((T*(1/c-1)+r)*gamma),False)
    vhi=Q(1)
    for point in (r,Q(1,5),Q(1,3),Q(1,2)):
        u=(T-point)/(1-point)
        vhi=min(vhi,roundq(expup(T*(1-u)*gamma*r/point)*power(right,T*u*M)))
    tails={}
    for n in (1,2,3,4,5):
        u=cutoff(M,n,T)
        require(T*M*u>=1,"tail exponent")
        tails[n]=roundq(expup(T*(1-u)*gamma)*power(b,T*M*u))
    require(0<=vlo<=vhi<=1,"root interval")
    # Reference strongest uniform route for the nearly coincident interval.
    upper=power(right,Q(M))+power(b,Q(M))
    if T==TAU and max(tails[j] for j in (1,2,3))*3<=ETA and tails[5]*3<=ZETA and upper<=Q(65,64):
        return "H4"
    if tails[1]>Q(1,100) or vhi==1 or 1-vhi*vhi<=tails[2]:
        return "split"
    D=(1-vlo**2+tails[2])/2
    h=1-vhi
    lo=(1-vhi**2-tails[2])/2
    L=1+6*vlo**2+vlo**4
    B=1+6*vhi**2+vhi**4
    wlo=4*vlo**3*h*h/B
    whi=4*vhi**3*(1-vlo)**2/L
    for i in range(26):
        eps={}
        for n in (2,3,4,5):
            xi=vhi**n+tails[1]**n+(n-1)*D
            eps[n]=roundq(min(Q(21,10),xi+xi*xi/2)*tails[n])
        # s_j errors use delta=t_1^2 and e3(a(2)); P_j of column 3 pays separately.
        eps2=max(eps[2],tails[1]**2)
        if 81*eps2+Q(201,100)**2/2>Q(21,10):return 'split'
        err4=550*eps2+11*eps[3]
        err5=1772*eps2+27*eps[3]
        w=root(Q(8,15)*(3*eps[5]+err5+Q(5,4)*(1+vhi)*(1+vhi*vhi)*err4)
               /((1+vlo)*(1+vlo*vlo)**2),places=56)/h
        w=min(w,whi+root(Q(2,3)*(3*eps[4]+err4)/L,places=56))
        if w<wlo:
            w=min(w,Q(2,3)*err4/(L*(wlo-w)))
        D=min(D,roundq(w/lo))
        if D<=Q(1,100):
            # b0 <= cb*d using the cold side of the axis at 1.
            for nu in (1,2,3):
                X=q*nu
                spare=cb*X**3*D
                if spare<1 and ((1+upper)/(1-spare)-1)**nu<Q(1,55):
                    return "single"+str(nu)
            if cb*832**3*D<1-(1+upper)*Q(8,17):
                return "pair"
    return 'split'

RULES={'first','first+tail','single1','single2','single3','pair','H4'}

ANGLES=(TAU,Q(4,5),Q(3,4),Q(7,10),Q(9,10),Q(47,50))
PAIRS=((16,'0.5'),(20,'.499999'),(26,'.49999'),(31,'.4999'),(35,'.4995'),
       (40,'.499'),(48,'.4975'),(52,'.495'),(62,'.49'),(80,'.48'),(109,'.45'),
       (185,'.4'),(261,'.375'),(464,'.35'),(766,'.34'),(1570,'.335'),(7980,'.3334'))

def grid(M,p,depth=15):
    angles=ANGLES if M==16 else (TAU,)
    stack=[(Q(0),Q(1),0)]
    hits=[]
    while stack:
        a,b,h=stack.pop()
        for tau in angles:
            step=calc(M,p,a,b,tau)
            if step in RULES:
                hits.append((a,b,tau,step))
                break
        else:
            require(h<depth,("incomplete",str(p),M,str(a),str(b)))
            c=(a+b)/2
            stack.extend([(c,b,h+1),(a,c,h+1)])
    require(hits[0][0]==0 and hits[-1][1]==1
            and all(v[1]==w[0] for v,w in zip(hits,hits[1:])),"real coverage")
    return hits

def run(rows=PAIRS,full=False):
    result=[]
    for M,p in rows:
        cells=grid(M,Q(p))
        report={"m":M,"p":str(p),"cells":len(cells),"branches":dict(Counter(z for x,y,t,z in cells))}
        if full:report['cover']=[[str(x),str(y),str(t),z] for x,y,t,z in cells]
        result.append(report)
    return result

if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--full',action='store_true',help='include every interval')
    ap.add_argument('--one',nargs=2,metavar=('M','P'),help='check one rational lower threshold and integer aspect')
    a=ap.parse_args()
    print(json.dumps(run([(int(a.one[0]),a.one[1])] if a.one else PAIRS,a.full),indent=2))
