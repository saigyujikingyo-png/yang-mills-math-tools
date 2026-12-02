"""Read the frozen window and exploratory midpoint contrasts from the same outer chains."""

from fractions import Fraction as F

import numpy as np

from .ir_fifth_chains import ARCHIVE as CIRCLE_ARCHIVE, interval
from .ir_fifth_window import ARCHIVE, fifth_kernel
from .ir_two_link_window import moment_twins


def assess():
    with np.load(ARCHIVE, allow_pickle=False) as inputs:
        frames = inputs["window"]
    assert frames.shape == (16, 384, 12) and np.isfinite(frames).all()
    means = frames.mean(axis=1)
    w1, w5, w6 = means[:, 0], means[:, 10], means[:, 11]
    q = fifth_kernel(F(5, 9))
    # This is the single prespecified test. Keep a separate exploratory family below.
    frozen = interval(w5-float(q/64)*w1)
    print("registered", frozen)
    rows = {"W1": w1, "W6": w6, "W5-W6": w5-w6}
    for case in moment_twins()["thermal_measures"]:
        label = "negative L" if F(case["L_over_W1"]) < 0 else "positive L"
        rows["W6 residual, "+label] = w6-float(F(case["W_over_W1"][5]))*w1
    for label, values in rows.items():
        print(label, interval(values, len(rows)))

    c = F(5,9)
    midpoint_price = 2*c**5/(1+c**10)/64
    for path, key in ((CIRCLE_ARCHIVE,"confirm"), (CIRCLE_ARCHIVE,"target"), (ARCHIVE,"window")):
        with np.load(path, allow_pickle=False) as inputs:
            chains = inputs[key].mean(axis=1)
        print(key, "W6 minus midpoint price times W1",
              interval(chains[:,11]-float(midpoint_price)*chains[:,0],3))


if __name__ == "__main__":
    assess()
