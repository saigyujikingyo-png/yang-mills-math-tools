import re,json,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
def require(ok,why):
    if not ok:
        raise ArithmeticError(why)
FIELDS = "gives next_step assumes skeptic falsifiers reproduce open".split()
QUESTIONS = dict(drop="能去掉哪个前提",widen="能推广到哪一类对象",reformulate="何时有等价表述",
                 combine="和哪项旧定理组合可消去哪一个量",counterexample="保留其他条件的反例是什么",
                 finite="无限目标能否有限化并给余项")
STATUS = {"proved", "checked", "conditional", "refuted", "open"}
NAME=re.compile(r"[a-z][a-z0-9-]{0,60}\Z")
def validate(cards):
    require(isinstance(cards,dict) and bool(cards),"empty graph")
    order=[]
    path=set()
    def visit(k):
        require(NAME.fullmatch(k) and k in cards,"missing card "+k)
        require(k not in path,"cyclic dependency at "+k)
        if k in order:return
        path.add(k)
        d=cards[k]
        for s in FIELDS+['title','kind','evidence']:
            require(bool(d.get(s)),k+' field '+s)
        for s in ['skeptic','falsifiers','reproduce','evidence']:
            require(type(d[s]) is list and all(type(z)==str and z.strip() for z in d[s]),k+' list '+s)
        for s in ['gives','next_step','assumes','open','title','kind']:
            require(type(d[s]) is str and d[s].strip(),k+' text '+s)
        for z in d['evidence']:
            require(re.fullmatch(r'[A-Za-z0-9_.-]+',z) and (HERE/z).is_file(),"missing evidence "+z)
        require(set(d['six'])==set(QUESTIONS),k+' questions')
        for name,ans in d['six'].items():
            require(type(ans)==list and len(ans)==2 and ans[0] in STATUS and
                    type(ans[1])==str and len(ans[1].strip())>=5,k+' answer '+name)
        require(type(d["uses"])==list and len(set(d["uses"]))==len(d["uses"]),"bad dependency list")
        for v in d["uses"]:visit(v)
        path.remove(k)
        order.append(k)
    for k in cards:visit(k)
    return order

def trace(cards,key):
    order=validate(cards)
    require(key in cards,"unknown card")
    take={key}
    for k in reversed(order):
        if k in take:
            take.update(cards[k]['uses'])
    return {k:cards[k] for k in order if k in take}


if __name__=='__main__':
    cards=json.loads((HERE/'cards.json').read_text())
    c=json.loads((HERE/'catalog.json').read_text())
    require(cards==c['cards'],'catalog conflict')
    for k,card in cards.items():
        require(all(t in c['sources'] for t in card['refs']),k+' sources')
    keys=validate(cards)
    if len(sys.argv)==1:out=dict(cards=keys,questions=len(keys)*6)
    else:out=trace(cards,sys.argv[1])
    print(json.dumps(out,ensure_ascii=False,indent=2))
