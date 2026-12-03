# 四钉预算的两种径向选择

[证明和适用条件](../../../../scalar/shear_radial_cap.md)承接 50ab41f5 的勘误。原径向试词可直接用 370，改选系数可用 369。两档旧多仿射表保留原值。连续区间由单调性、配方和凸函数端点证明。

    python3 -B math_tools/handoffs/2026-12-03/radial-cap/check.py --lean

仅需 Python 标准库，--lean 另需 Lean 4.32.0。九条标量算术与 801 个回归点均不代替原测度的证明。对照文件 [report.json](report.json) 的 scaled_previous 指保持原径向系数并改进单面期望下界，scaled_updated 指新径向系数。二者都不是原多仿射的成本。没有使用新链或合并任何统计事件。
