"""Exact equal loss moments with diverging ordinary normalization, without a vacuum atom."""
from fractions import Fraction as Q
from math import factorial, prod


def controls(K=12):
    nodes = [Q(1,4)+Q(i,4*(K+1)) for i in range(K+2)]
    step = nodes[1]-nodes[0]
    lo = (K+1)//2
    bound = (1/step)**(K+1)/(factorial(lo)*factorial(K+1-lo))
    eps = 1/(2*(K+2)*bound)
    base = [Q(1,K+2)]*len(nodes)
    template = [sum(w*a**j for w,a in zip(base,nodes)) for j in range(-1,K+1)]
    def polynomial(x):
        return x*(Q(1,256)-Q(11,64)*x+x*x)
    def filtered(x):
        return polynomial(x)**2+polynomial(x*x)**2
    original_num = sum(w*filtered(x) for x,w in zip(nodes,base))
    result = {}
    for power in (10,36,72):
        b = 1-Q(1,10**power)
        weights = []
        for j,a in enumerate(nodes):
            lagrange = prod((b-y)/(a-y) for y in nodes if y != a)
            weights.append(base[j]-eps*a*lagrange/b)
        extended = nodes+[b]
        weights.append(eps)
        assert min(weights)>0 and max(extended)<1
        assert template == [sum(w*x**j for w,x in zip(weights,extended)) for j in range(-1,K+1)]
        w2 = sum(w*x*x/(1-x*x) for w,x in zip(weights,extended))
        norm = sum(w*filtered(x)/(1-x*x) for w,x in zip(weights,extended))
        numerator = sum(w*filtered(x) for w,x in zip(weights,extended))
        assert numerator == original_num
        result[str(power)] = dict(W2=float(w2),joint_loss_fraction=float(numerator/norm))
    assert result["72"]["joint_loss_fraction"] < 1e-45
    return dict(K=K,eps=str(eps),loss_moment_count=K+2,numerator=str(original_num),rows=result)
