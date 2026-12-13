#!/usr/bin/env python3
"""Produce the optional one-file pricing variant of PRICE.md as text.

This reads the October tree and never alters it. The generated patch has not
been compiled. It is an alternative to extract.py, not a prerequisite.
"""
from __future__ import annotations
from argparse import ArgumentParser
from contextlib import redirect_stdout
from difflib import unified_diff
from hashlib import sha256
from math import ceil, log
from pathlib import Path
import sys
from audit import TREE, check_snapshot, need


def proposed_patch(root):
    name = "YM/Overlay/Schedule.lean"
    before = (root / name).read_text(encoding="utf-8").splitlines(keepends=True)
    body = before.copy()
    need(body[94].strip() == "(j:ℝ)⁻¹ * (s+Real.log (D.L j).val)", "line 95")
    need("inv_anti₀ hp (by simp)" in body[108], "line 109")
    need("atTop (𝓝 0)" in body[121] and "tendsto_inv_atTop_zero" in body[122],
         "lines 122-123")
    body[94] = body[94].replace("(j:ℝ)⁻¹", "((1+γ^20) * (j:ℝ)⁻¹)")
    body[108] = """  have hi : ((j:ℝ)+1)⁻¹ ≤ (j:ℝ)⁻¹ := inv_anti₀ hp (by simp)
  have hq : (j:ℝ)⁻¹ ≤ (1+γ^20)*(j:ℝ)⁻¹ := by
    simpa only [one_mul] using
      mul_le_mul_of_nonneg_right (show (1:ℝ) ≤ 1+γ^20 by
        exact le_add_of_nonneg_right (by positivity)) (inv_nonneg.mpr hp.le)
""" + body[108].replace("(inv_anti₀ hp (by simp))", "(hi.trans hq)")
    # Give the intermediate limit its original type, leaving no metavariable
    # for the ambient topological field of the inverse.
    body[121] = body[121].replace("have ht :", "have ht₀ :")
    body[122] += """  have ht : Tendsto (fun i : ℕ => (1+B.value^20) * (a.clock.J (i+1):ℝ)⁻¹) atTop (𝓝 0) := by
    simpa only [mul_zero] using ht₀.const_mul (1+B.value^20)
"""
    return "".join(unified_diff(before, "".join(body).splitlines(keepends=True),
                                fromfile="a/"+name, tofile="b/"+name, n=2))


def bounds():
    # Check the concrete multiplier, with fictitious amounts for paths,
    # direct and matrix rank. The estimate is uniform in these prices.
    n = 0
    for beta in (1.00001, 2., 100.):
        for c in (.003, 1., 3.5):
            for u in (10., 1.e4, 1.e8):
                for shift in (0., .1, 20., 1.e4):
                    gamma = beta + c*shift + u
                    q = 1+gamma**20
                    l = log(1+u)
                    bound = (3+2*l*l)**8*(1+l)*(1+shift/log(3))
                    for s in (0., .13, 5., 1.e6):
                        for block in (3, 7, 12345678901):
                            for path in (.3, 7., 1.e5):
                                x = beta + c*(shift+s)
                                rate = lambda t: 2*(1+(4*path+1))+1 + 6*(.1+path*path) + 16*(log(16)+log(t)/2)
                                cover = lambda t: ceil(log(t)**2)
                                fee = lambda t: block**4*cover(t)**8*rate(t+c*log(block))
                                ratio = fee(x+u)/fee(x)*(1+shift/(s+log(block)))
                                need(ratio <= bound and bound <= q, "shift bound")
                                n += 1
    return n


def run():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("root", nargs="?", type=Path,
                        default=Path("/tmp/ym-column-october-audit") / TREE)
    parser.add_argument("--diff", action="store_true", help="print optional one-file diff")
    args = parser.parse_args()
    root = args.root.resolve()
    with redirect_stdout(sys.stderr if args.diff else sys.stdout):
        check_snapshot(root)
        patch = proposed_patch(root)
        print(f"verified {bounds()} finite price ratios, including shifted scale entries")
        print("candidate one-file diff sha256", sha256(patch.encode("utf-8")).hexdigest())
        print("PASS  Patch neither applied nor typechecked.")
    if args.diff:
        sys.stdout.buffer.write(patch.encode("utf-8"))


if __name__ == "__main__":
    run()
