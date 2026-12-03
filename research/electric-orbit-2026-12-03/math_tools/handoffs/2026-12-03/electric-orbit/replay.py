"""Read the FIRST existing pilot frame for each of two starts per box. No new chain."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from hashlib import sha256
from tempfile import TemporaryDirectory
import subprocess
import json
import numpy as np

ROOT=Path(__file__).resolve().parents[4]
SRC=ROOT/'scalar'
HERE=Path(__file__).resolve().parent
PILOT=HERE.parent/'gradient-probe/pilot-parity.npz'
CHECK={
 'shear_gradient_probe.cpp':'6a907111546c65b08c7253aacfa5000640701a75a82d3de4cb4c875af1951c5e',
 'shear_propagated_inner.cpp':'aa6ad35f5c21d589a429f7df16794f7ec8f5d7d3bc4049b4adcefa08cc1933e9',
 'shear_r1_bridge.cpp':'3b1137b8ab05811b50cad8297c8e8a848381c4137ba63017196d106b345027ea',
 'mixed_paired_free_arc_boundary.cpp':'b87406f16e901e7202102de9a3d218458dec152c30fc329bc688fdcaf32cdd78'}


def build(folder,L):
    folder.mkdir()
    for n,h in CHECK.items():
        assert sha256((SRC/n).read_bytes()).hexdigest()==h
    base=(SRC/'shear_propagated_inner.cpp').read_text().split('\nint main(')[0]
    once='constexpr int side=4, volume=64, width=4;'
    assert base.count(once)==1
    (folder/'physical-transfer.hpp').write_text(base.replace(once,f'constexpr int side={L}, volume={L**3}, width=4;'))
    obs=(SRC/'shear_r1_bridge.cpp').read_text().split('std::array<VRow,2> read_frame(')[0]
    (folder/'score-baseline.hpp').write_text(obs.replace('class BridgeScores {','class BridgeScores { public:')+'\n}\n')
    old=(SRC/'shear_gradient_probe.cpp').read_text()
    assert old.count('if(nt==24)')==1
    # Only add frame output. The 42 original columns must still agree bit-for-bit.
    (folder/'frame.cpp').write_text(old.replace('if(nt==24)','if(nt==288)'))
    exe=folder/'frame'
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-ffp-contract=off',
                    '-fno-tree-vectorize','-I',str(folder),'-I',str(SRC),
                    str(folder/'frame.cpp'),'-o',str(exe)],check=True)
    return exe


def recover(directory):
    assert sha256(PILOT.read_bytes()).hexdigest()=='e23e3a574f8946bddebcc3faa0b856490e643a7770814dd6aee56bd3f732e21b'
    with np.load(PILOT,allow_pickle=False) as src:
        reference=src['frames']
    with TemporaryDirectory() as buildroot, ThreadPoolExecutor(4) as pool:
        exe=dict(zip((4,6),pool.map(lambda L:build(Path(buildroot)/str(L),L),(4,6))))
        def one(lab):
            i,L,j=lab
            data=subprocess.check_output([exe[L],str(j),'1','320','6','12836618500019','288'])
            row=np.frombuffer(data,dtype=np.float64)
            assert np.array_equal(row[-42:],reference[i,j,0])
            q=row[:-42].reshape(288,L,L,L,4,4)
            np.save(directory/f'pilot-{L}-{j}.npy',q,allow_pickle=False)
            return dict(side=L,tag=j,frame=0,matches=42,sha256=sha256(q.tobytes()).hexdigest())
        return list(pool.map(one,[(i,L,j) for i,L in enumerate((4,6)) for j in (0,1)]))


if __name__=='__main__':
    from orbit import read_all
    from tangent import read_all as paired
    with TemporaryDirectory() as td:
        d=Path(td)
        report=dict(replay=recover(d),observations=read_all(d),coupled=paired(d))
        print(json.dumps(report,indent=2))
