"""Deterministic checks for NW1–28. No production samples, no original-trajectory estimates."""
import itertools
from fractions import Fraction as Q
from math import sqrt
import numpy as np

rng = np.random.default_rng(1291723)


def chk(x):
    if not x:
        raise AssertionError("inequality failed")


def close(x, y, err=1e-10):
    if np.max(np.abs(np.asarray(x) - np.asarray(y))) > err:
        raise AssertionError((x, y))


def normalize(x, axis=None):
    return x / np.sum(x, axis=axis, keepdims=True)


def posterior(p, key):
    out = np.zeros_like(p, dtype=float)
    for k in np.unique(key):
        selected = key == k
        out[selected] = normalize(p[selected].sum(axis=0))
    return out


def gram_pair(p):
    a, b = p.sum(axis=1), p.sum(axis=0)
    x = p[np.ix_(a > 0, b > 0)] / np.sqrt(np.outer(a[a > 0], b[b > 0]))
    val = np.linalg.svd(x, compute_uv=False)
    close(val[0], 1)
    return val


def top(x, n):
    return np.argsort(np.argsort(-x, axis=-1, kind="stable"), axis=-1, kind="stable") < n


def entropy(p):
    return -np.sum(p[p > 0] * np.log(p[p > 0]))


def checks_steps():
    # 8 binary slots. j keeps an increasing common prefix of old inputs,
    # and can remove the entire complementary old suffix. No independent stages.
    pos = np.arange(256)
    masks = [0b10001111, 0b10010111, 0b10100011, 0b11000001]
    new_masks = [0b11110111, 0b11101011, 0b11010101]
    truth = ((pos & masks[0]) ^ ((pos & masks[0]) >> 4)) % 11
    cnt = 0
    for t in range(48):
        mass = normalize(np.exp(rng.normal(0, 0.35 + t / 23, len(pos))))
        alphabet = np.eye(11)[truth]
        weighted = mass[:, None] * alphabet
        s = alphabet.copy()
        products = np.ones(256)
        good = np.ones(256, dtype=bool)
        for j in range(1, 4):
            key = pos & masks[j]
            old = pos & masks[j-1]
            new = pos & new_masks[j-1]
            # Old and new omit (possibly different) parts of the common record.
            # Ensure independent wing coordinate sets by removing the old exclusive coordinates.
            new &= ~(masks[j-1] & ~masks[j])
            pred = posterior(weighted, new)
            n = rng.integers(2, 12)
            sel = top(pred, n)
            g = sel.astype(float) / n
            good &= sel[pos, truth]
            a = posterior(mass[:, None]*s, key)
            b = posterior(mass[:, None]*g, key)
            h = np.sqrt(a*b)
            h[h.sum(axis=1)==0, 0] = 1
            h = normalize(h, axis=1)
            r = np.ones(256)
            for v in np.unique(key):
                ix = key == v
                q = normalize(mass[ix])
                _, l = np.unique(old[ix], return_inverse=True)
                _, rr = np.unique(new[ix], return_inverse=True)
                xy = np.zeros((l.max()+1, rr.max()+1))
                np.add.at(xy, (l, rr), q)
                yxprod = np.outer(xy.sum(axis=1), xy.sum(axis=0))
                r[ix] = (xy / yxprod)[l, rr]
                check_ent = np.zeros(xy.shape + (11,))
                np.add.at(check_ent, (l,rr,truth[ix]), q)
                check_cmi = (xy * np.log(xy/yxprod)).sum()
                chk(entropy(check_ent.sum(axis=(0,1))) <=
                    check_cmi + entropy(check_ent.sum(axis=0)) + entropy(check_ent.sum(axis=1))
                    -entropy(xy.sum(axis=0))-entropy(xy.sum(axis=1))+1e-10)
            x = s[pos,truth]*g[pos,truth]/r
            chk(np.all((x == 0) | (h[pos,truth] > 0)))
            check_t = mass @ (x / np.where(x==0, 1, h[pos,truth]))
            chk(check_t<=1+1e-11)
            products *= r*n
            s = h
            q = posterior(weighted, key)[pos, truth]
            for F, exponent in ((s[pos,truth], j), (q,j+1)):
                moment = mass[good] @ ((F[good]*products[good])**(-1/exponent))
                chk(moment<=1+1e-11)
            cnt += 1
    return cnt


def bad_geometry():
    # Old side is a constant. Let its putative decoder actually look at a right-side
    # fair bit and output that bit. Both assigned scores are point masses.
    # Product ratio in NW6 for a correctly specified left wing would average <=1.
    mean=sum(Q(1,2)*Q(1,1)/Q(1,2) for bit in range(2))
    chk(mean==2)
    # Removing the leaked bit, a legal randomized left forecast is uniform.
    legal=sum(Q(1,2)*Q(1,2)/Q(1,2) for bit in range(2))
    chk(legal==1)
    return mean,legal


def conditional_cases():
    table = 0
    groups = 0
    for l in range(2,13):
        for r in range(2,14):
            for width in (0.25, 2., 6., 10.):
                p=normalize(np.exp(rng.normal(0,width,(l,r))))
                sv=gram_pair(p)
                q=normalize(rng.uniform(0,1,(l,r,7))**8,axis=2)
                joint=p[:,:,None]*q
                px=p.sum(axis=1)
                py=p.sum(axis=0)
                marginal=joint.sum(axis=(0,1))
                el=1-np.sum(joint.sum(axis=1)**2/px[:,None])
                er=1-np.sum(joint.sum(axis=0)**2/py[:,None])
                chk((1-sv[1])*(1-np.sum(marginal**2))<=el+er+2e-12)
                u_left=normalize(joint.sum(axis=1),axis=1)
                for u in (u_left, np.eye(7)[np.arange(l)%7]):
                    pred=normalize(p.T@u,axis=1)
                    v=1-np.sum(py[:,None]*pred**2)
                    e=1-np.sum(px[:,None]*u**2)
                    chk((1-sv[1]**2)*(1-np.sum((px@u)**2))<=v+e+2*sqrt(max(e,0))+1e-10)
                for n,m in [(1,1),(1,2),(2,2),(2,3),(4,2)]:
                    A=top(joint.sum(axis=1),n).astype(float)
                    B=top(joint.sum(axis=0),m).astype(float)
                    da,db=px@A,py@B
                    N=np.sqrt(np.outer(da,db))
                    M=(A.T@p@B)/np.where(N>0,N,1)
                    d=np.diag(M)
                    for eta in (.12,.65,.95):
                        w=eta/sqrt(n*m)
                        x=w/2
                        chk((d>w).sum()*(w-x)<=sqrt(m*n)*np.maximum(0,sv-x).sum()+1e-9)
                        chk((d[d<=w]*np.sqrt(da*db)[d<=w]).sum()<=eta+1e-10)
                        groups+=1
                for gamma in (.1,.3,.65):
                    V=top(joint.sum(axis=1),1).astype(int).argmax(axis=1)
                    W=top(joint.sum(axis=0),1).astype(int).argmax(axis=1)
                    P=np.eye(7)[V].T@p@np.eye(7)[W]
                    d=(gram_pair(P)>1-gamma).sum()
                    px0=P.sum(axis=1)
                    err=1-np.trace(P)
                    chk(1-np.sort(px0)[::-1][:d].sum()<=(1/gamma+.5)*err+1e-10)
                    ee=1-np.max(joint.sum(axis=1),axis=1).sum()
                    ff=1-np.max(joint.sum(axis=0),axis=1).sum()
                    chk(1-np.sort(marginal)[::-1][:d].sum()<=ee+(1/gamma+.5)*(ee+ff)+1e-10)
                for s in (0, .05,.3,.7):
                    mi=p.sum(axis=1)
                    for n in (1,2):
                        a=top(p.T,n).T
                        for lim in (.07,.25,.5):
                            lhs=(p*a*(mi<=lim)[:,None]).sum()
                            chk(lhs<=sqrt(n)*s+sqrt(lim*n)*np.linalg.norm(np.maximum(sv-s,0))+1e-10)
                table += 1
    return table,groups


def plane(p):
    vertices=[x for x in itertools.product(range(p), repeat=3)
              if next((y for y in x if y),0)==1]
    N=np.array(vertices)
    inc=(N@N.T%p==0).astype(int)
    k=p*p+p+1
    chk(len(vertices)==k)
    chk(np.array_equal(inc@inc.T,p*np.eye(k,dtype=int)+np.ones((k,k),dtype=int)))
    chk(int(inc.sum())==k*(p+1))
    return k*(p+1)


def triples():
    # The normalized rows of each group are identical. Test all three budgets.
    cnt=0
    for u,v,w in itertools.product(range(8),repeat=3):
        n=u+2*v+8*w
        if not n: continue
        a=Q(u+2*v,n)
        b=Q(u,n)
        for i in range(1,9):
            true=Q(u+min(i,2)*v+min(i,8)*w,n)
            chk(true==b+(a-b)*min(1,Q(i,2))+(1-a)*min(1,Q(i,8)))
            if i==1:
                chk(true==Q(1,8)+Q(3,8)*a+b/2)
            if i<8:
                short=Q(u+(2*v if i>=2 else 0),n)
                chk(short==(a if i>=2 else b))
            cnt+=1
    return cnt


def geometry(d, period, width):
    # Test membership using only planar projections: any cofacial pair
    # has graph L1 separation at most two. Use all orientations explicitly.
    period=period*width
    chk(4*width<period//2)
    checked=0
    for j in (1,2,3):
        for a,b in itertools.combinations(range(d),2):
            for x in itertools.product(range(-4*width-1,4*width+2),repeat=2):
                # The other coordinates do not vary on this face.
                for mask in (0,1):
                    pts=[]
                    for w in itertools.product(range(2),repeat=2):
                        y=[0]*d
                        for val,h,i in zip(x,w,(a,b)):
                            y[i]=val+h
                        if mask:
                            for k in range(j+1):
                                if k not in (a,b):
                                    y[k]=(j+1)*width
                        pts.append(y)
                    use=[]
                    for c,e in ((0,1),(1,3),(3,2),(2,0)):
                        edge=(pts[c],pts[e])
                        inner=all(all(abs(u[l])<=(j+1)*width for l in range(j+1)) for u in edge)
                        boundary=any(pts[c][l]==pts[e][l] and abs(pts[c][l])==(j+1)*width
                                     for l in range(j+1))
                        use.append(0 if not inner else 1 if boundary else 2)
                    chk(0 not in use or 2 not in use)
                    checked+=1
    return checked


def puncture():
    # 4x4 Ising torus. Interior (0,0), four shared neighbours.
    # Exterior observables have no direct edge between them.
    side=4
    val=np.arange(1<<16,dtype=np.uint32)
    bits=((val[:, None]>>np.arange(16))&1).astype(np.int32)
    e=np.zeros(len(val),dtype=np.int32)
    for a in range(16):
        x,y=divmod(a,4)
        for b in (4*((x+1)%side)+y,4*x+(y+1)%side):
            e+=bits[:,a]==bits[:,b]
    enc=lambda ids: bits[:,ids]@(2**np.arange(len(ids)))
    wall=enc([1,3,4,12])
    left=enc([5,9])
    right=enc([7,11])
    code=wall*32+bits[:,0]*16+4*left+right
    out=np.zeros(512,dtype=np.int64)
    np.add.at(out,code,1<<e.astype(np.int64))
    out=out.reshape(16,2,4,4)
    ct=0
    for k,p in enumerate(out):
        a=p[0].astype(object)
        b=p[1].astype(object)
        chk((a*b.sum()==b*a.sum()).all())
        t=a+b
        for i,j,r,s in itertools.product(range(4),repeat=4):
            den=lambda u,v: int(t[u,:].sum()*t[:,v].sum())
            score=lambda u,v: Q(int(t[u,v]*t.sum()),den(u,v))
            cross=Q(int(t[i,j]*t[r,s]),int(t[i,s]*t[r,j]))
            chk(cross==score(i,j)*score(r,s)/score(i,s)/score(r,j))
            ct+=1
        # With the first sample fixed, the normalized correction averages to one.
        for i,j in itertools.product(range(4),repeat=2):
            ew=sum(Q(int(t[r,s]),int(t.sum()))*score(i,s)*score(r,j)/score(r,s)
                   for r,s in itertools.product(range(4),repeat=2))
            chk(ew==1)
        # The other report is the column j, or its parity, or the trivial report.
        for h in (1,2,4):
            for zero in (False,True):
                ev=Q(0)
                for i,j in itertools.product(range(4),repeat=2):
                    sub=t[:,j%h::h]
                    g=Q(int(sub[i].sum()),int(sub.sum()))
                    if zero:
                        g=(g+int(i==j))/2
                    px=Q(int(t[i].sum()),int(t.sum()))
                    ev+=Q(int(t[i,j]),int(t.sum()))*g/(px*score(i,j))
                chk(ev==1)
    return ct


if __name__=="__main__":
    print("NW6 missing wing constraint, restored",bad_geometry())
    print("NW6–9, nonindependent stages",checks_steps())
    print("NW4, NW10–17, NW21–23, joint tables and list tests",conditional_cases())
    print("NW12 plane incident pairs",sum(plane(p) for p in (2,3,5,7,11,13,17,19)))
    print("NW2 projected plaquettes",sum(geometry(4,16,d) for d in (1,2,3)))
    print("NW18, NW26, 4x4 Ising torus, conditional cross-ratios and two-copy tests",puncture())
    print("NW19–20, NW25 grouped priors",triples())
