"""Independent repetition using the original observation lattice and a fresh seed."""
import concurrent.futures as cf,subprocess as sp,hashlib,json,sys
from orbit import base,root,scores,features,np
def build(dest):
    cpp=root/'scalar'/'mixed_paired_spatial_information_probe.cpp'
    src=cpp.read_text()
    assert src.count('7103971025943ULL')==1 and src.count('c>=24')==1
    fix=src.replace('7103971025943ULL','83923132639077ULL').replace('c>=24','c>=32')
    (dest/'worker.cpp').write_text(fix)
    exe=dest/'worker'
    sp.run(['g++','-std=c++17','-O3','-ffp-contract=off','-I',cpp.parent,dest/'worker.cpp','-o',exe],check=True)
    sp.run([exe,'check'],check=True)
    return exe
def chain(exe,j,dest):
    p=sp.run([exe,'run','6',str(j)],capture_output=True,check=True)
    raw=np.frombuffer(p.stdout,dtype='<f4').reshape(384,2,2169)
    assert np.all(raw[:,:,2]-raw[:,:,1]==3)
    cfg=json.loads((base/'m6.json').read_text())['config']
    vals=scores(features(raw[:,:,3:].reshape(768,2,1083)),cfg)
    pay=-np.expm1((vals-vals[:,:1])/2).mean(axis=1).reshape(384,2)
    out=np.column_stack((np.full(384,j),np.arange(384),pay,vals[:,0].reshape(384,2)))
    np.savetxt(dest/f'{j:02d}.csv',out,fmt=['%d','%d']+['%.14g']*4,delimiter=',')
    print('done',j,flush=True)
    return hashlib.sha256(p.stdout).hexdigest()
def run(dest,n):
    dest.mkdir(exist_ok=True)
    exe=build(dest)
    with cf.ThreadPoolExecutor(n) as pool:
        sha=list(pool.map(lambda j:chain(exe,j,dest),range(32)))
    (dest/'chains.csv').write_bytes(b''.join((dest/f'{j:02d}.csv').read_bytes() for j in range(32)))
    (dest/'raw.sha256').write_text(''.join(f'{h}  m6-{i:02d}.f32\n' for i,h in enumerate(sha)))
if __name__=='__main__':
    from pathlib import Path
    run(Path(sys.argv[1]),int(sys.argv[2]))
