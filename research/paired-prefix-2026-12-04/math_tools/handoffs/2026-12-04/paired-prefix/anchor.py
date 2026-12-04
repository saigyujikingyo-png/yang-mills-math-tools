"""Reconstruct six complete marginal reads on eight original Round-34 frames."""
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import numpy as np
from replay import HERE,TODAY,DAY,build


def run():
    with np.load(TODAY/"prefix34-measure/plane-frames.npz",allow_pickle=False) as archive:
        ref=archive["fresh"]
    delta=0.
    with TemporaryDirectory(prefix="paired-prefix-anchor-") as target:
        folder=Path(target)
        build(folder,"cost")
        exe=folder/"original-anchor"
        includes=[folder,DAY/"z2-color-paths",DAY/"cut-balance",DAY/"arm-plaquette"]
        args=[flag for place in includes for flag in ("-I",str(place))]
        subprocess.run(["g++","-std=c++17","-O3","-ffp-contract=off","-fno-tree-vectorize",
                        *args,str(HERE/"anchor.cpp"),"-o",str(exe)],check=True)
        for i,l in enumerate((4,6)):
            for k in range(2):
                data=subprocess.check_output([str(exe),str(l),str(k)])
                got=np.frombuffer(data,dtype="<f8").reshape(2,6)
                expected=ref[i,k,:2][:,[0,10,11,14,17,27]]
                delta=max(delta,float(np.max(np.abs(got-expected))))
    assert delta<3e-13
    return dict(old_frames=8,real_entries=48,max_error=delta)

if __name__=="__main__":
    import json
    print(json.dumps(run()))
