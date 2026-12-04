"""Read back the three historical source samples and the eight-slice purity input."""
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from zipfile import ZIP_STORED, ZipFile, ZipInfo

import numpy as np
from scipy.stats import t

from replay import HERE, PRIOR


def build(prior_dir):
    primary = prior_dir / "measure44" / "frames.npz"
    confirm = prior_dir / "measure44" / "confirm-frames.npz"
    fresh = prior_dir / "oriented-wilson" / "denominator.npz"
    expected = ["ca50341e718e4d47bd16d4b063f93e0b39976cbc7029b1497c05c26d90d9de2c", PRIOR,
                "65888f21bc7490bcab4817e9c225548923e53cfaeb0c6295ba3226dc2bb6d017"]
    for path, digest in zip((primary, confirm, fresh), expected):
        assert sha256(path.read_bytes()).hexdigest() == digest
    arrays = {}
    for key, path in (("original", primary), ("confirm", confirm)):
        with np.load(path, allow_pickle=False) as z:
            rows = z["frames"]
            arrays[key] = rows[..., [62, 63, 0, 1, 2, *range(50, 57)]]
    with np.load(fresh, allow_pickle=False) as z:
        rows = z["frames"]
        arrays["replication"] = rows[..., [-2, -1, 0]]
    with (HERE/"source-inputs.npz").open("xb") as stream:
        np.savez_compressed(stream, **arrays)
    with ZipFile(HERE/"historical-purity.zip","x",compression=ZIP_STORED) as z:
        for name in ("upstream.py", "purity-design.json", "purity-ladders.zip"):
            data=(prior_dir/"measure44"/name).read_bytes()
            if name == "purity-ladders.zip":
                assert sha256(data).hexdigest() == "81efdf2700a780002d69966fa60f7164a4eecaea1859156c85fd07de7a269697"
            z.writestr(ZipInfo(name,(2026,12,4,0,0,0)),data)


def source_inputs(c, heat):
    with np.load(HERE/"source-inputs.npz", allow_pickle=False) as z:
        first,second,replica = (z[name] for name in ("original","confirm","replication"))
    assert first.shape == (32,32,12) and second.shape == (32,96,12) and replica.shape == (32,48,3)
    weights=np.array([c[i]*c[j]*(1 if i == j else 2) for i in range(3) for j in range(i,3)])
    for matrix in (first,second):
        np.testing.assert_allclose(matrix[...,5:11] @ weights, matrix[...,11], atol=2e-17,rtol=0)
    def stats(values):
        per_chain = values.mean(axis=1)
        return float(per_chain.mean()), float(per_chain.std(ddof=1) / np.sqrt(32))
    r, rse = stats(first[...,2:5] @ c)
    m, se = stats(first[...,11])
    m2, se2 = stats(second[...,11])
    mr, ser = stats(replica[...,2])
    source_pad = 1e-9 * np.abs(c).sum()**2
    signed_pad = sum(abs(v) * (192 * (heat(288-j)+heat(288)) + 1.5e-9) for j,v in enumerate(c,1))
    Z = 1+heat(288)
    rlo = r-t.ppf(.9995,31)*rse-signed_pad
    ahi = Z*(m+t.ppf(.9995,31)*se+source_pad)
    pooled = Z*(m/4+3*m2/4 + t.ppf(.975,31)*np.hypot(se/4,3*se2/4) + source_pad)
    replication = Z*(mr+t.ppf(.975,31)*ser+source_pad)
    assert rlo>3.7199e-5 and 0<ahi<5.516e-6 and 0<pooled<3.011e-7
    assert 5.1016e-6<replication<5.1017e-6
    return (first[...,:2],second[...,:2],replica[...,:2]), dict(
        original_contact_recomputed=rlo,original_A_recomputed=ahi,
        retrospective_A_recomputed=pooled,independent_A_replication_upper=replication)


def purity():
    with tempfile.TemporaryDirectory(prefix="signed47-purity-") as work:
        with ZipFile(HERE/"historical-purity.zip") as z:
            assert z.namelist()==["upstream.py","purity-design.json","purity-ladders.zip"]
            for name in z.namelist():
                (Path(work)/name).write_bytes(z.read(name))
        result=subprocess.check_output([sys.executable,"-B","-c",
                    "import json, upstream; print(json.dumps(upstream.purity()))"],cwd=work)
        return json.loads(result)


if __name__ == "__main__":
    if len(sys.argv)==3 and sys.argv[1]=="--build":
        build(Path(sys.argv[2]))
    else:
        print(json.dumps(purity(),indent=2))
