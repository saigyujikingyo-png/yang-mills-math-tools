import runpy
d = runpy.run_path('math_tools/handoffs/2026-12-03/adaptive-seed/seed.py')
f, orig, I, g, odds = [d[k] for k in ('propagate', 'n', 'I', 'g', 'odds')]
assert __debug__ and f.__globals__ is d['axis'].__globals__

def early(L):
    if L >= 512:
        return orig(L)
    return 10 if L == 18 else (25*L+34)//44

f.__globals__['n'] = early
print(f(12, 512, p='.937995'))
print(f(12, 512, C='.032028'))
x0 = -I(7)/6*odds(I('.937995')).ln()
x1 = d['axis'](12, I(x0.low))
assert x1.low == I('3.8761472631').low
goal = g(I(2), x1*6/7)
cost = g(I(13)/6, -odds(I('.90')).ln())
assert ((goal-cost)/2).exp().low > I('.97725').high
assert ((goal-cost)*6).exp().low > I('.7587').high

B = odds(I('.9999'))
A = ((1+B)/I('.20')).sqrt()-1
b = I(5)/3
D = A.power(2-b)*B.power(b-1)
assert ((1+D).ln()*2/b).high < I('.001746740').low
assert g(I(6)/5, -b*odds(I('.954')).ln()).low > I('.001832584').high
f.__globals__['n'] = lambda L: orig(L) if L >= 256 else max(10, (25*L+34)//44)
print(f(12, 256, p='.954'))
