"""Extract the exact columns used here from the six pinned Wilson archives."""
from hashlib import sha256
import json
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
RAW = HERE / "observations.npz"
PINS = {
    "rest-pair/final.npz": "b172f2328f3b006465d6610cb9392bc1041fa975a7d9e1589c08d59c52c24654",
    "rest-pair/prefix.npz": "ab58c91f2c342e45bc7600db642c7afd174897451bbb435f86c6392859ee8970",
    "rest-pair/joint.npz": "6d0b5aee91015cd2ada851d72fb56e5de2b02dfb9ef7d0ff833f052993e862de",
    "joint-rectangle/chains.json": "cdf5233386e0d8751670dbe8c419bab5ed2767aa624dc42bfbb1a7aa63479c2f",
    "rectangle-prefix/chains.json": "cad1196c2235bf218558bdd8473ac661cb0f4af7fad5a303f1a6142f762e8d32",
    "prefix34-measure/plane-frames.npz": "712f9d19a39d4e562e6c85bdcb91629c8efcca447b15b38cbb348c6db047ddea",
}


def extract(day):
    for name, expected in PINS.items():
        assert sha256((day / name).read_bytes()).hexdigest() == expected, name
    with np.load(day / "rest-pair/final.npz", allow_pickle=False) as source:
        frames = source["frames"]
        moments = frames[..., 45:60].reshape(2, 48, 48, 5, 3)
        anchors = frames[..., :3].copy()
    with np.load(day / "rest-pair/prefix.npz", allow_pickle=False) as source:
        strip = source["frames"]
    with np.load(day / "rest-pair/joint.npz", allow_pickle=False) as source:
        magnetic_train = source["frames"][..., [48, 51]]
    historical = json.loads((day / "joint-rectangle/chains.json").read_text())["runs"]
    local = json.loads((day / "rectangle-prefix/chains.json").read_text())[:2]
    for side, hist, rect in zip((4, 6), historical, local, strict=True):
        assert hist["side"] == rect["side"] == side and rect["batch"] == "train"
        assert [x["chain"] for x in hist["rows"]] == [x["chain"] for x in rect["rows"]] == list(range(32))
    svd_train = np.array([
        [np.array(row["matrix"]["six17"])[1:3, :2] for row in batch["rows"]]
        for batch in historical
    ])
    rect_gram = np.array([[r["frame_mean"][:3] for r in batch["rows"]] for batch in local])
    with np.load(day / "prefix34-measure/plane-frames.npz", allow_pickle=False) as source:
        cols = list(source["columns"])
        keys = ["W", "H1", "H2", "H4", "Htube"]
        plane = source["fresh"][..., [cols.index(name) for name in keys]]
    return dict(moments=moments, anchors=anchors, strip=strip, magnetic_train=magnetic_train,
                svd_train=svd_train, rect_gram=rect_gram, plane=plane)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=HERE.parent, help="parent of the six pinned files")
    parser.add_argument("--output", type=Path, help="optional new archive path")
    args = parser.parse_args()
    arrays = extract(args.source)
    if args.output is None:
        with np.load(RAW, allow_pickle=False) as original:
            assert set(arrays) == set(original.files)
            for key, arr in arrays.items():
                np.testing.assert_array_equal(arr, original[key])
        print("All seven frame/chain arrays match the six pinned original archives.")
    else:
        with args.output.open("xb") as target:
            np.savez_compressed(target, **arrays)
