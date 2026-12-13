"""Read-only six-question research audit and legacy overlay. No shell dispatch or writes."""
from pathlib import Path
from argparse import ArgumentParser
import csv
import hashlib
import json
import re
from spectrum import require

HERE = Path(__file__).resolve().parent
FIELDS = "gives next_step assumes skeptic falsifiers reproduce open".split()
QUESTIONS = dict(drop="能去掉哪个前提",widen="能推广到哪一类对象",reformulate="何时有等价表述",
                 combine="和哪项旧定理组合可消去哪一个量",counterexample="保留其他条件的反例是什么",
                 finite="无限目标能否有限化并给余项")
STATUS = {"proved", "checked", "conditional", "refuted", "open"}
HASH="8482c1c6f9eb8f7da26a0573baa27e39e83df8c32e233ea48db1981b4af62571"
NAME=re.compile(r"[a-z][a-z0-9-]{0,60}\Z")
HEX=re.compile(r"[0-9a-f]{40}\Z")

def read(name):
    with (HERE/name).open() as f:
        return json.load(f)

def legacy(catalog=None,render=False):
    with (HERE/'snapshot.tsv').open() as f:
        rows=list(csv.DictReader(f,delimiter='\t'))
    sets={r['key']:set(r['fields'].split(',')) for r in rows}
    require(len(sets)==len(rows)==338 and all(s<=set(FIELDS) for s in sets.values()),"snapshot")
    orig=read("legacy-extra.json")
    add=read("new-fields.json")
    require(not (orig.keys() & add.keys()),"duplicated supplement")
    allpatch={**orig,**add}
    filled={}
    for k,d in allpatch.items():
        require(k in sets,"unknown old key")
        wanted=set(FIELDS)-sets[k]
        require(wanted and {i for i in FIELDS if d.get(i)}==wanted, k+" overwritten or missing")
        filled[k]={i:d[i] for i in FIELDS if i in wanted}
        if k in add and "reproduce" in wanted:
            require(HEX.fullmatch(d['sha']) and HEX.fullmatch(d['blob']),"bad git pointer")
            require('/blob/'+d['sha']+'/' in d['source'] and
                    d['source'].endswith('/replay-all.py') and d['entry'].endswith('/check.py'),"source")
    require(all(s|set(filled.get(k,{}))==set(FIELDS) for k,s in sets.items()),"incomplete")
    rc=sum('reproduce' in a for a in add.values())
    stats=dict(original=len(sets),original_filled=len(sets)-len(filled),prior=len(orig),
               new_next=len(add)-rc,new_replay=rc,after=len(sets))
    if catalog is None:
        require(not render, "--render needs a matching --catalog path")
        return stats
    path=Path(catalog)
    data=path.read_bytes()
    digest=hashlib.sha256(data).hexdigest()
    body=json.loads(data)
    cards=body['cards']
    stats.update(current=len(cards),snapshot_identical=digest==HASH)
    missing=sorted(sets.keys()-cards.keys())
    stats.update(absent=missing,new_cards=sorted(cards.keys()-sets.keys()))
    diff=[]
    verified=0
    for k,d in add.items():
        if 'entry' not in d:
            continue
        s=path.parent.parent/d['entry'].split('/',2)[2]
        if s.is_file():
            b=s.read_bytes()
            if hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()==d['blob']:
                verified+=1
                continue
        diff.append(k)
    stats.update(matching_entry_blobs=verified,moved_or_updated=diff)
    if not render:
        return stats
    require(digest==HASH, "source changed; do not reapply this snapshot blindly")
    for k,d in filled.items():
        for key,value in d.items():
            require(not cards[k].get(key),"overwrite")
            cards[k][key]=value
    require(all(all(d.get(i) for i in FIELDS) for d in cards.values()),"seven fields")
    return body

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

def new(key):
    require(NAME.fullmatch(key),"invalid key")
    return {key:{**{k:'' for k in ['title','kind','gives','next_step','assumes','open']},
                 **{k:[] for k in ['skeptic','falsifiers','reproduce','evidence','uses']},
                 'six':{k:['open',''] for k in QUESTIONS}}}

def cli():
    a=ArgumentParser(description=__doc__)
    a.add_argument("command",choices=["list","audit","legacy","trace","new","questions","open"])
    a.add_argument("key",nargs="?")
    a.add_argument("--cards",type=Path)
    a.add_argument("--catalog",type=Path)
    a.add_argument("--render",action="store_true",help="matching local catalog to stdout only")
    o=a.parse_args()
    if o.command=="legacy":return legacy(o.catalog,o.render)
    if o.command=="questions":return QUESTIONS
    if o.command=="new":return new(o.key or "new-lemma")
    cards=json.loads(o.cards.read_text()) if o.cards else read('cards.json')
    order=validate(cards)
    if o.command=="trace":return trace(cards,o.key)
    if o.command=="list":return {k:cards[k]['title'] for k in order}
    if o.command=="open":return {k:[cards[k]['open'],cards[k]['next_step']] for k in order}
    return dict(ordered=order,questions=6*len(order),states={
        status:sum(s[0]==status for d in cards.values() for s in d['six'].values()) for status in sorted(STATUS)},
        note="Field and dependency checks only. Does not execute an input command or prove a theorem.")

if __name__=="__main__":
    print(json.dumps(cli(),ensure_ascii=False,indent=2))
