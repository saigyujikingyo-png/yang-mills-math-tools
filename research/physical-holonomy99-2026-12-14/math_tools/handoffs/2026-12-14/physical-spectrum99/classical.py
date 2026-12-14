"""Classical projection and packing tests. Exact arithmetic throughout."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod


def collision_tests():
    # F is an average of k orthogonal-coordinate Markov projections.
    # X and Y are uniform words in [d]^k, conditional P(y|x)=d^k F_xy^2/K.
    count = 0
    sample = {}
    for k,d in ((2,2),(2,3),(2,7),(2,11),(3,2),(3,4),(4,2),(5,2)):
        states = list(product(range(d), repeat=k))
        size = len(states)
        def amp(x,y):
            return Q(sum(a==b for a,b in zip(x,y)), k*d**(k-1))
        base = states[0]
        ref = [amp(base,y) for y in states]
        assert sum(ref)==1
        K = size*sum(v*v for v in ref)
        assert K == 1+Q(d-1,k)
        # Average the amplitude over X with X_0 = 0 fixed.
        partial = [x for x in states if x[0]==0]
        mean = [sum(amp(x,y) for x in partial)/len(partial) for y in states]
        U0 = Q(size)/K * sum(v*v for v in mean)
        assert U0 == (1+Q(d-1,k*k))/K
        # The same sum, via the two independent conditional redraws.
        gram = [sum(v*amp(x,y) for v,y in zip(ref,states)) for x in partial]
        assert U0 == size*sum(gram)/(len(partial)*K)
        # Independently translated predictors which fix their one coordinate.
        v = [size*r*r/K for r in ref]
        assert sum(v) == 1
        q = [Q(int(y[0]==0), d**(k-1)) for y in states]
        overlap = sum(min(r,s) for r,s in zip(v,q))
        if k==2:
            assert U0 == Q(d+3,2*(d+1))
            assert overlap == Q(1,2)+Q(1,d*(d+1))
            sample[str(d)] = (str(K),str(U0),str(overlap))
        # C3 and C7 with B=0. Cubing eliminates fractional powers.
        assert K*max(k*U0-1,0)**3 <= (k*(k-1))**3
        assert K*max(k*overlap-1,0)**3 <= (k*(k-1)//2)**3
        count += 1
    return count,sample


def holder_tests():
    # C5, including very nonuniform marginals and nonmatching reference laws.
    count = 0
    ref = [(Q(a,5),Q(5-a,5)) for a in range(1,5)]
    for r0 in product((0,1,9),repeat=4):
        if not sum(r0):
            continue
        r = [Q(x,sum(r0)) for x in r0]
        p = [r[0]+r[1],r[2]+r[3]]
        t = [r[0]+r[2],r[1]+r[3]]
        for s,u in zip(ref,reversed(ref)):
            coeff = max(r[2*i+j]/(s[i]*u[j]) for i,j in product(range(2),repeat=2))
            for mask in range(16):
                active = [v for v in range(4) if mask>>v & 1]
                L = sum(r[v] for v in active)
                D = sum(p[v//2]*t[v%2] for v in active)
                assert L**3 <= coeff*D
                count+=1
    return count


def packing_tests():
    count = 0
    for l,g,m,extra in product((1,2,5),(2,3,7),(2,3,4),(0,1)):
        n = (l+g)*m+extra
        coords = [i*(l+g) for i in range(m)]
        boxes = list(product(coords, repeat=3))
        assert m == n//(l+g) and len(boxes) == m**3
        for a,b in combinations(boxes,2):
            i = next(i for i in range(3) if a[i]!=b[i])
            left = (a[i]-b[i])%n-l
            right = (b[i]-a[i])%n-l
            assert min(left,right)>=g and left+right+2*l==n
            count += 1
    return count


def conditional_tests():
    # Restrict the two copies of X to X_0=0, without restrictions on Y.
    # Check the full conditional spectrum by an orthogonal splitting into
    # the constant direction and individual coordinate contrasts.
    cases = 0
    for k,d in ((2,2),(2,3),(2,7),(3,2),(3,3),(4,2),(5,2)):
        states = list(product(range(d),repeat=k))
        active = [x for x in states if x[0]==0]
        def score(x,y):
            return sum(a==b for a,b in zip(x,y))
        rows = [[score(x,y) for y in states] for x in active]
        gram = [[sum(a*b for a,b in zip(v,w)) for v in rows] for w in rows]
        scale = sum(gram[i][i] for i in range(len(active)))
        K = 1+Q(d-1,k)
        first = (1+Q(d-1,k*k))/K
        other = 1/(K*k*k)
        basis = [[1]*len(active)]+[
             [int(x[i]==j)-int(x[i]==d-1) for x in active]
              for i in range(1,k) for j in range(d-1)]
        spectrum = [first]+[other]*(len(basis)-1)
        assert sum(spectrum)==1
        for v,t in zip(basis,spectrum):
            assert [sum(a*b for a,b in zip(row,v)) for row in gram] == [
                t*y*scale for y in v]
        for r in range(1,len(basis)+1):
            V = sum(spectrum[:r])
            assert K*max(k*V-1,0)**3 <= (k*(k-1))**3*r*r
            cases += 1
    return cases


def check_classical():
    return {"prediction":collision_tests(),"three_factor_holder":holder_tests(),
            "separated_cube_pairs":packing_tests(),"conditional_rank":conditional_tests()}
