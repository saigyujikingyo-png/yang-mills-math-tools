"""Replay the fast sector-weight packet without modifying recorded fixtures.

Paths are resolved from this file; invoke from any working directory.
Exact integers, booleans, rational strings and decimal bound strings must
match exactly. Only JSON floating values use numerical replay tolerances.
Runtime/performance counters are identified explicitly below. This is not
an interval arithmetic certificate for any floating spectrum.
"""
from pathlib import Path
import hashlib,json,math,platform,subprocess,sys,time

HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'neon-audit-20261206'
RELATIVE_TOLERANCE=1e-11
ABSOLUTE_TOLERANCE=1e-13
IGNORED_KEYS={'elapsed_seconds','build_seconds','spectral_seconds','seconds',
              'matvec_equivalents'}

JOBS=[
    ('sector_trace_certificate_checks.py',[], 'SECTOR-TRACE-CERTIFICATE-CHECKS.json'),
    ('sector_time_controls.py',[], 'SECTOR-TIME-CHECKS.json'),
    ('electric_homology_tail.py',[], 'ELECTRIC-HOMOLOGY-TAIL.json'),
    ('finite_wilson_calibration.py',[], 'FINITE-WILSON-CALIBRATION.json'),
    ('neon3_geometry_checks.py',[], 'NEON3-GEOMETRY-CHECKS.json'),
    ('collar_check.py',[], 'COLLAR-CHECKS.json'),
    ('three_loop_haar_check.py',[], 'THREE-LOOP-HAAR-CHECKS.json'),
    ('sparse_tetrahedral.py',['--N','4','5','6','--beta','4','8',
       '--audit-source-dir',str(OLD)], 'SPARSE-K4.json'),
    ('three_loop_model.py',['--N','2','3','--beta','1','4','8','16'],
       'THREE-LOOP-SPECTRA.json'),
]

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def parse_stdout(stdout):
    """CLIs may emit JSON progress objects followed by one final JSON object."""
    decoder=json.JSONDecoder();pos=0;objects=[]
    while pos<len(stdout):
        while pos<len(stdout) and stdout[pos].isspace():pos+=1
        if pos==len(stdout):break
        value,pos=decoder.raw_decode(stdout,pos);objects.append(value)
    if not objects:raise AssertionError('No JSON result on stdout')
    return objects[-1],len(objects)-1

def compare(actual,expected,path='$',stats=None):
    if stats is None:
        stats={'exact_integer_leaves':0,'exact_boolean_leaves':0,
               'exact_string_leaves':0,'exact_null_leaves':0,'float_leaves':0,
               'ignored_paths':[],'max_float_absolute_difference':0.,
               'max_float_tolerance_fraction':0.}
    if isinstance(expected,dict):
        if not isinstance(actual,dict) or actual.keys()!=expected.keys():
            raise AssertionError(f'{path}: dictionary keys differ')
        for k,v in expected.items():
            if k in IGNORED_KEYS:
                stats['ignored_paths'].append(path+'.'+k);continue
            compare(actual[k],v,path+'.'+k,stats)
    elif isinstance(expected,list):
        if not isinstance(actual,list) or len(actual)!=len(expected):
            raise AssertionError(f'{path}: list shape differs')
        for i,(a,b) in enumerate(zip(actual,expected)):compare(a,b,f'{path}[{i}]',stats)
    elif expected is None:
        if actual is not None:raise AssertionError(f'{path}: null differs')
        stats['exact_null_leaves']+=1
    elif isinstance(expected,bool):
        if type(actual) is not bool or actual!=expected:raise AssertionError(f'{path}: boolean differs')
        stats['exact_boolean_leaves']+=1
    elif isinstance(expected,int):
        if type(actual) is not int or actual!=expected:raise AssertionError(f'{path}: exact integer differs: {actual!r} != {expected!r}')
        stats['exact_integer_leaves']+=1
    elif isinstance(expected,str):
        if type(actual) is not str or actual!=expected:raise AssertionError(f'{path}: exact string differs: {actual!r} != {expected!r}')
        stats['exact_string_leaves']+=1
    elif isinstance(expected,float):
        if type(actual) not in (int,float) or not math.isfinite(actual) or not math.isfinite(expected):
            raise AssertionError(f'{path}: nonfinite or nonnumeric floating output')
        difference=abs(actual-expected)
        allowed=max(ABSOLUTE_TOLERANCE,RELATIVE_TOLERANCE*max(abs(actual),abs(expected)))
        if difference>allowed:
            raise AssertionError(f'{path}: float outside tolerance: {actual!r} != {expected!r}; allowed {allowed}')
        stats['float_leaves']+=1
        stats['max_float_absolute_difference']=max(stats['max_float_absolute_difference'],difference)
        stats['max_float_tolerance_fraction']=max(stats['max_float_tolerance_fraction'],difference/allowed)
    else:raise TypeError(f'{path}: unsupported fixture type {type(expected)}')
    return stats

def main():
    if not __debug__:raise RuntimeError('Run without -O; child assertion gates must remain active')
    import numpy,scipy,sympy,mpmath
    started=time.perf_counter();records=[]
    for script,args,fixture in JOBS:
        target=HERE/fixture;before=sha(target)
        command=[sys.executable,'-I','-B',str(HERE/script),*args]
        one=time.perf_counter()
        result=subprocess.run(command,cwd=HERE,capture_output=True,text=True,timeout=240)
        if result.returncode:
            raise RuntimeError(f'{script} failed ({result.returncode}):\n{result.stdout}\n{result.stderr}')
        actual,progress=parse_stdout(result.stdout)
        expected=json.loads(target.read_text())
        stats=compare(actual,expected)
        if sha(target)!=before:raise AssertionError(f'Fixture modified by {script}')
        record={'script':script,'fixture':fixture,'status':'passed',
                'command':command,'source_sha256':sha(HERE/script),
                'fixture_sha256':before,'stdout_sha256':hashlib.sha256(result.stdout.encode()).hexdigest(),
                'progress_json_objects':progress,'stderr':result.stderr,
                'elapsed_seconds':time.perf_counter()-one,'comparison':stats}
        records.append(record)
        leaves=sum(stats[k] for k in ('exact_integer_leaves','exact_boolean_leaves',
                    'exact_string_leaves','exact_null_leaves','float_leaves'))
        print(json.dumps({'script':script,'status':'passed','compared_leaves':leaves,
               'max_float_absolute_difference':stats['max_float_absolute_difference']}),flush=True)
    totals={k:sum(r['comparison'][k] for r in records) for k in
            ('exact_integer_leaves','exact_boolean_leaves','exact_string_leaves','exact_null_leaves','float_leaves')}
    out={'status':'passed','replay_kind':'root integration fast replay',
         'environment':{'python':platform.python_version(),'numpy':numpy.__version__,
                        'scipy':scipy.__version__,'sympy':sympy.__version__,'mpmath':mpmath.__version__},
         'comparison_policy':{'relative_float_tolerance':RELATIVE_TOLERANCE,
                              'absolute_float_tolerance':ABSOLUTE_TOLERANCE,
                              'strict':'all integers, booleans, strings (including Fraction and outward-rounded bound strings), nulls, container keys and lengths',
                              'ignored_runtime_performance_keys':sorted(IGNORED_KEYS),
                              'matvec_counter_scope':'solver workload, not an exact mathematical assertion count'},
         'programs':records,'totals':totals,'compared_leaf_values':sum(totals.values()),
         'large_batch':{'fixture':'SPARSE-K4-LARGE.json','sha256':sha(HERE/'SPARSE-K4-LARGE.json'),
                        'previously_executed':True,'repeated_by_this_replay':False,
                        'scope':'jmax=4,5,6; beta=1,4,8,16; prior actual sparse batch, not rerun here'},
         'old_direct_source_hashes':{p:sha(OLD/p) for p in
             ('tetrahedral_fusion_audit.py','tetrahedral_full_spectrum_diagnostic.py')},
         'replay_script_sha256':sha(Path(__file__)),
         'elapsed_seconds':time.perf_counter()-started,
         'limitations':['Replay tolerance is not an interval spectral error bound.',
                       'Small compressed spectra do not include magnetic collar/electric tail errors.',
                       'The recorded seam-positivity violations in the small three-loop compression remain violations, not actual Wilson probabilities.',
                       'Finite strong-coupling Wilson calibration is not a continuum or infinite-volume mass-gap proof.']}
    # The sole written result is this replay record; all input fixtures stay untouched.
    (HERE/'ROOT-REPLAY.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'status':out['status'],'programs':len(records),'compared_leaf_values':out['compared_leaf_values'],
                      'large_batch_repeated':False,'elapsed_seconds':out['elapsed_seconds']}),flush=True)

if __name__=='__main__':main()
