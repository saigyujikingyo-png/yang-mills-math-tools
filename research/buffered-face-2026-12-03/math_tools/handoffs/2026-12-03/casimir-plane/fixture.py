"""Check each mode-2 stream against explicit complex 2x2 Wilson loops."""
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

sys.dont_write_bytecode = True
import generate


FRAME_SHAPE = (4, 8, 8, 8, 8, 4, 4)  # snapshot, time, z, y, x, link, quaternion
ROW_SHAPE = (5, 5, 4)  # outer/inner, time separation, spatial displacement
ATOL = 2e-14


def sources(q, modified=False):
    """Six separate half-differences, from the oriented four-edge loop."""
    v = q[..., 1:, :]
    a = v[..., 0] + 1j * v[..., 1]
    b = v[..., 2] + 1j * v[..., 3]
    u = np.stack((a, b, -b.conj(), a.conj()), axis=-1).reshape(a.shape + (2, 2))

    def adjoint(x):
        return x.conj().swapaxes(-1, -2)

    out = []
    for i, j in ((1, 2), (2, 0), (0, 1)):
        ui, uj = u[..., i, :, :], u[..., j, :, :]
        loop = (ui @ np.roll(uj, -1, axis=4-i)
                @ adjoint(np.roll(ui, -1, axis=4-j)) @ adjoint(uj))
        trace = np.trace(loop, axis1=-2, axis2=-1) / 2
        np.testing.assert_allclose(trace.imag, 0, atol=2e-15, rtol=0)
        p = trace.real
        if modified:p=(2.299188*(1-p*p)-3*p)/4
        out.append(np.stack([(p - np.roll(p, -2, axis=4-d)) / 2
                             for d in (i, j)], axis=-1))
    return np.stack(out, axis=-2)


def measure(f, offset, other=None):
    if other is None: other=f
    """Pair both orientations at each cut, averaging labels after the product."""
    # The relative times for separations 0, 1, 2, 3, 4 are explicit.
    pairs = ((0, 0), (0, 1), (-1, 1), (-1, 2), (-2, 2))
    out = []
    for lo, hi in pairs:
        left, right = zip(*[((cut + sign*lo) % len(f), (cut + sign*hi) % len(f))
                            for cut in range(offset,len(f),4) for sign in (1, -1)])
        a, b = f[list(left)], other[list(right)]
        # Shape after selecting a normal is (pair, z, y, x, difference label).
        out.append([np.mean([a[..., k, :] * np.roll(b[..., k, :], step, axis=3-k)
                             for k in range(3) for step in shifts])
                    for shifts in ((0,), (-1, 1), (-2,2),(-3,3))])
    return np.asarray(out)


def check_stream(exe, i):
    values = np.frombuffer(generate.run(exe, i, 2), dtype="=f8")
    n = int(np.prod(FRAME_SHAPE))
    if values.size != n + np.prod(ROW_SHAPE) or not np.isfinite(values).all():
        raise ValueError(f"invalid mode-2 stream {i}, {values.size} doubles")
    q = values[:n].reshape(FRAME_SHAPE)
    reported = values[n:].reshape(ROW_SHAPE)
    offset = i % 4
    norm_error = np.max(np.abs(np.sum(q * q, axis=-1) - 1))
    if norm_error > 2e-13:
        raise ValueError(f"non-unit link in stream {i}")

    # Check every inner sweep, including time links leaving the two fixed sheets.
    cuts = np.arange(FRAME_SHAPE[1]) % 4 == offset
    changed = np.any(q[1:] != q[:-1], axis=-1)
    expected_change = np.ones_like(changed)
    expected_change[:, cuts, ..., 1:] = False
    np.testing.assert_array_equal(changed, expected_change, err_msg=f"stream {i}")
    orig=sources(q)
    f = sources(q,True)
    # The two fixed sheets enter unchanged. Average the three interior sources
    # before taking correlations, independently of the C++ accumulator order.
    avg = f[0].copy()
    avg[~cuts] = f[1:, ~cuts].mean(axis=0)
    orig_avg = orig[1:].mean(axis=0)
    orig_avg[cuts]=orig[0,cuts]
    expected = np.stack((measure(f[0], offset), measure(avg, offset), measure(orig_avg,offset), measure(avg,offset,orig_avg),measure(orig_avg,offset,avg)))
    np.testing.assert_array_equal(reported[0, 0], reported[1, 0])
    np.testing.assert_allclose(reported, expected, rtol=0, atol=ATOL,
                               err_msg=f"stream {i}")
    return {
        "stream": i, "cuts": np.flatnonzero(cuts).tolist(),
        "max_abs_error": float(np.max(np.abs(reported - expected))),
        "max_norm_squared_error": float(norm_error),
        "frozen_spatial": int(np.count_nonzero(~changed[..., 1:])),
        "updated_spatial": int(np.count_nonzero(changed[..., 1:])),
        "updated_time": int(np.count_nonzero(changed[..., 0])),
        "updated_time_at_cuts": int(np.count_nonzero(changed[:, cuts, ..., 0])),
    }


def test(side):
    global FRAME_SHAPE
    FRAME_SHAPE=(4,{4:224,6:132}.get(side,8),side,side,side,4,4)
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "mirror"
        generate.build(exe,side)
        cases = [check_stream(exe, i) for i in range(4)]
    result = {
        "passed": True, "mode": 2, "streams": len(cases),
        "snapshots": len(cases) * FRAME_SHAPE[0],
        "entries": len(cases) * int(np.prod(ROW_SHAPE)), "atol": ATOL,
        "max_abs_error": max(c["max_abs_error"] for c in cases),
        "max_norm_squared_error": max(c["max_norm_squared_error"] for c in cases),
        "link_transitions": {key: sum(c[key] for c in cases) for key in
                             ("frozen_spatial", "updated_spatial", "updated_time",
                              "updated_time_at_cuts")},
        "cases": cases,
    }
    return result


if __name__ == "__main__":
    print(json.dumps([test(s) for s in (4,6)], indent=2, allow_nan=False))
