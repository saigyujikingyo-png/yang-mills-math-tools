#!/usr/bin/env python3
"""Assemble the immutable additive ETD42 research payload and exact provenance."""
from __future__ import annotations
import hashlib,json,platform,shutil,sys
from pathlib import Path

B=Path(__file__).resolve().parents[1]
ROOT=B/'publication'/'proof_payload'
RESEARCH=ROOT/'research'/'convergence-airy-gccr-20261206'
P=RESEARCH/'etd42-thermal-boundary-coherence-20261209'
MAIN='ETD42-THERMAL-BOUNDARY-COHERENCE.md'

def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,d):p.write_text(json.dumps(d,indent=2,ensure_ascii=False,sort_keys=True)+'\n')

events=[]
excluded={'BC1':'Late ETD40-BDR R1 carrier/collective-rank overlap',
          'BC2':'Late ETD40-BDR R1/R2 rank/Rayleigh overlap; one-irrep refinement zero',
          'BC3':'Late ETD41-BCV IR1 actual phase-window/Rayleigh overlap',
          'BC4':'Late ETD41-BCV IR2 equivalent full parity-block norm overlap',
          'BD1':'Late ETD40-BDR R3 correlated cold-trial construction overlap',
          'BW1':'Late ETD40-CBDV BA3 stronger full sparse-charge compression; band obstruction is a direct consequence',
          'IR1':'Late ETD40-CBDV DV2 original connected-disk actual slab preparation overlap',
          'IR3':'Late ETD40-CBDV DV2 diameter-scale complete-deflation preparation overlap',
          'IR4':'Late ETD40-CBDV IG3 locality-obstruction overlap; explicit degree rate retained as supplement'}
sources=[('root','EVENTS.json','events'),('boundary_coherence','EVENT-LEDGER.json','returns'),
         ('boundary_dressed','EVENTS.json','events'),('infrared_dynamics','EVENTS.json','events')]
for group,name,key in sources:
    for row in json.loads((B/group/name).read_text())[key]:
        old=row['id'];short=old.replace('ETD41-','').split('-')[0]
        row=dict(row);row['historical_id']=old;row['id']='ETD42-TBC-'+short
        row['stream']=group;row['new_event_credit']=0 if short in excluded else 1
        if short in excluded:row['deduplication']=excluded[short]
        events.append(row)
assert len(events)==16 and sum(r['new_event_credit'] for r in events)==7
write(B/'EVENT-LEDGER.json',{'public_round':'ETD42-THERMAL-BOUNDARY-COHERENCE','short_id':'ETD42-TBC',
 'date':'2026-12-09','recorded_obstacle_source_return_units':16,'strict_retained_new_events':7,
 'required_minimum':20,'quota_met':False,'shortfall':13,'events':events,
 'counting_rule':'Historical source ledgers are retained; this central late-concurrent deduplication is authoritative. No parameter, direct corollary, source refresh, check, replay, review, incoming work or publication adds an event.',
 'external_model_execution':False,'lean_kernel_execution':False,'physical_mass_gap':'OPEN'})

P.mkdir(parents=True,exist_ok=True)
for group in ['root','boundary_coherence','boundary_dressed','infrared_dynamics']:
    q=P/group;q.mkdir(exist_ok=True)
    for p in (B/group).iterdir():
        if p.is_file():shutil.copyfile(p,q/p.name)
for name in ['README.md','SOURCES.md','OPEN-INPUTS.md','CONCURRENT-INTEGRATION.md','CHECK-RECORD.md','REVIEW.md','METHOD-CARD.md','EVENT-LEDGER.json']:
    shutil.copyfile(B/name,P/name)
shutil.copyfile(B/MAIN,RESEARCH/MAIN)
(P/'validation').mkdir(exist_ok=True)
for p in (B/'validation').iterdir():
    if p.is_file():shutil.copyfile(p,P/'validation'/p.name)

jobs=[]
for r in sorted((B/'replays').glob('*.json')):
    if r.name=='bc_main.json':continue
    jobs.append((r,json.loads(r.read_text())))
r=B/'replays-final'/'bc_main.json';jobs.append((r,json.loads(r.read_text())))
assert len(jobs)==12
commands=set()
rows=[]
dest=P/'validation'/'replay_logs';dest.mkdir(exist_ok=True)
for meta,row in sorted(jobs,key=lambda z:z[1]['job']):
    assert row['exit_code']==0 and row['stderr_bytes']==0
    assert all(x['byte_identical'] for x in row['outputs'])
    commands.add((row['group'],row['command'][1]))
    d=meta.parent/row['job']/row['group']
    target=dest/row['job'];target.mkdir(exist_ok=True)
    shutil.copyfile(meta,target/'record.json')
    for name in ['replay.stdout','replay.stderr']:
        shutil.copyfile(d/name,target/name)
    for o in row['outputs']:
        current=B/row['group']/o['output']
        assert digest(current)==o['replay_sha256'],(row['job'],'source output changed')
    for rel,h in row['source_copy_sha256'].items():
        if rel.endswith('.py') or Path(rel).name.startswith('trial_beta'):
            assert digest(B/rel)==h,(row['job'],'code/input changed',rel)
    rows.append({'job':row['job'],'group':row['group'],'command':row['command'],
                 'exit_code':0,'stderr_bytes':0,'outputs':row['outputs'],
                 'record':str((target/'record.json').relative_to(P))})
assert len(commands)==9
write(P/'REPLAY.json',{'status':'ALL_FINAL_FROZEN_REPLAYS_PASSED','distinct_programs':9,'command_invocations':12,
 'all_source_code_and_seed_bytes_unchanged':True,'all_output_json_byte_identical':True,'runs':rows,
 'superseded_replay':'The earlier BC replay predates the explicit complex right-marginal convention correction; only the corrected replays-final/bc_main version is accepted.',
 'scope':'Same-model isolated same-environment execution, not external proof validation'})

import numpy,scipy,sympy,mpmath
write(P/'PROVENANCE.json',{'public_round':'ETD42-THERMAL-BOUNDARY-COHERENCE','historical_work_labels':['ETD40','ETD41-TBC'],
 'date':'2026-12-09','initial_live_head':'e1a424c19cc205fcf4473c560eec08178b52f046',
 'incoming_preserved':['379d88ab860c9cfe90062f938a9e54e7a975316b','877e75fc55ec065c50e950229a10b1e5d89cb77b','d40e0478e61623c76158b1da538c68f610002103','b240c08e5058f83be01b110d23629f8db59e35bf','aa3c6a90c331fc85ab675ece0ff6a176d6e5e7ea','8da5f3ff505dde4059d4eb5ff61f67d6458363e4','f2aac2d35c8a8aa83866f0b9de1314da3a84b994'],
 'main_sha256':digest(RESEARCH/MAIN),'python':sys.version,'platform':platform.platform(),
 'versions':{'numpy':numpy.__version__,'scipy':scipy.__version__,'sympy':sympy.__version__,'mpmath':mpmath.__version__},
 'exact_acceptances':{'geometry':'continuous seven-link/two-shared-face original SU2 Wilson model','cases':3,'target':'lambda1/lambda0<1/10','all_representation_tails_paid':True},
 'analytic_status':'PROVED-DRAFT; original full-window applications CONDITIONAL on stated inherited drafts',
 'external_audit':False,'lean':False,'target4d_gibbs':False,'target4d_interval_spectrum':False,
 'mass_gap':'OPEN','source_labels_preserved':'Original frozen program metadata retain ETD41; public round renumbering does not change arithmetic bytes.'})

# Validate JSON syntax and absence of non-finite literals throughout the payload.
for p in ROOT.rglob('*.json'):
    json.loads(p.read_text(),parse_constant=lambda x:(_ for _ in ()).throw(ValueError((p,x))))
# One top-level manifest covers every payload file other than itself.
manifest=P/'SHA256SUMS'
files=[p for p in ROOT.rglob('*') if p.is_file() and p!=manifest]
manifest.write_text(''.join(f'{digest(p)}  {p.relative_to(RESEARCH)}\n' for p in sorted(files)))
for group,filename in [('boundary_coherence','SHA256SUMS.txt'),('boundary_dressed','SHA256SUMS'),('infrared_dynamics','SHA256SUMS')]:
    for line in (P/group/filename).read_text().splitlines():
        if not line.strip():continue
        h,name=line.split(None,1);name=name.lstrip('* ')
        assert digest(P/group/name)==h,(group,name)
entries=[]
for p in sorted(ROOT.rglob('*')):
    if p.is_file():
        data=p.read_bytes();content=data.decode('utf-8')
        blob=hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()
        entries.append({'path':str(p.relative_to(ROOT)),'mode':'100644','type':'blob','content':content,'expected_blob_sha':blob,'sha256':digest(p)})
write(B/'publication'/'proof_entries.json',entries)
print(json.dumps({'files':len(entries),'utf8_bytes':sum(len(e['content'].encode()) for e in entries),
 'manifest_sha256':digest(manifest),'main_sha256':digest(RESEARCH/MAIN),'retained_new_events':7,
 'replay_programs':len(commands),'replay_runs':len(rows)},indent=2))
