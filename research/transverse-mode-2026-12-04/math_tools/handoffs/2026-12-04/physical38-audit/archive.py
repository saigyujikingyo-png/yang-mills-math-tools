"""Extract the five historical MM lags from the pinned 48-chain frames."""
from hashlib import sha256
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "rest-pair/final.npz"
PIN = "b172f2328f3b006465d6610cb9392bc1041fa975a7d9e1589c08d59c52c24654"


if __name__ == "__main__":
    assert sha256(SOURCE.read_bytes()).hexdigest() == PIN
    with np.load(SOURCE, allow_pickle=False) as source:
        frames = source["frames"][...,45:66].reshape(2,48,48,7,3)[...,2:,0]
    if len(sys.argv) == 2:
        with Path(sys.argv[1]).open("xb") as output:
            np.savez_compressed(output, frames=frames)
    else:
        with np.load(HERE / "archive.npz", allow_pickle=False) as saved:
            np.testing.assert_array_equal(frames, saved["frames"])
        print("Two 48-chain original MM frame tables agree exactly.")
