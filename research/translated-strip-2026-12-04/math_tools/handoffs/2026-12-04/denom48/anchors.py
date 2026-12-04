"""Re-extract the earlier field IDs, signed old-plane products and source-only confirmation."""
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
FILES = {
    "signed47/frames.npz": "d4bc58142b5981a9013ab94f4fe1c9dbf09886fcf1f494655c43fa671bf877a9",
    "signed47/legacy-h.npz": "87a5d0e82a258cd3030ecd2dd2fa22d2787604d08f4b739c893c1c01a47dcb2a",
    "signed47/source-inputs.npz": "fea375e4a3ac6d4de86f6abb22b4f7e5ec59f79a14097e3432f51425f91cae29",
    "oriented-wilson/denominator-arms.npz": "b1f59f6f678a498be13adba803c8f0d8599ba2ad626ae75158cdb9a485353876",
}


def extract():
    for name, digest in FILES.items():
        assert sha256((HERE.parent / name).read_bytes()).hexdigest() == digest
    arrays = {}
    with np.load(HERE.parent / "signed47/frames.npz", allow_pickle=False) as z:
        raw = z["cuts"]
        arms = raw[..., 9:].reshape(16, 16, 16, 2, 10)
        arrays["cuts"] = np.concatenate([raw[..., :3], arms[..., 6:10].reshape(16, 16, 16, 8)], axis=-1)
        arrays["wall_ids"] = z["ids"].astype("<u4")
    with np.load(HERE.parent / "signed47/legacy-h.npz", allow_pickle=False) as z:
        arrays["old_h"] = z["frames"][..., 2:]
        h_ids = z["frames"][..., :2]
    with np.load(HERE.parent / "signed47/source-inputs.npz", allow_pickle=False) as z:
        for name in ("original", "confirm", "replication"):
            arrays[name+"_ids"] = z[name][..., :2].astype("<u4")
        arrays["original_contact"] = z["original"][..., 2:5]
        assert np.array_equal(h_ids, arrays["confirm_ids"])
    with np.load(HERE.parent / "oriented-wilson/denominator-arms.npz", allow_pickle=False) as z:
        old = z["frames"]
        assert np.array_equal(old[..., -2:], arrays["replication_ids"])
        arrays["replication_gram"] = old[..., 1:7]
        arrays["replication_direct"] = old[..., 0]
    return arrays


if __name__ == "__main__":
    data = extract()
    target = HERE / "prior.npz"
    if sys.argv[1:] == ["--create"]:
        with target.open("xb") as stream:
            np.savez_compressed(stream, **data)
    else:
        with np.load(target, allow_pickle=False) as ref:
            assert set(data) == set(ref.files)
            for name in data:
                np.testing.assert_array_equal(data[name], ref[name])
        print("Earlier source, field fingerprints and both wall layouts agree with their pins.")
