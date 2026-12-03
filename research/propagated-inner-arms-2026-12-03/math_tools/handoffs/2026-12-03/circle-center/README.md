# 同圆热项投影

[推导](../../../../scalar/shear_circle_center.md) · [目标卡](card.json) · [精确读数](shear_circle_center.json) · [原两端推导](../finite-circle-wall/PROOF.md) · [原始 20 项包](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/finite-circle-wall-2026-12-03)

从解压根目录运行 `python3 -B -m scalar.shear_circle_center`。只需 Python 3.10 以上标准库，输出与本目录 JSON 比较。逐项核查 208 个二态圆和两个分母共 416 个有符号修正，平方根向上取到小数点后 18 位。式 (1) 针对实际条件均值或指定截断预测器，坏段代价分别计入。换成新 Wilson 测量前，应先确认两种范数的归一和四阶输入。

固定上游 93274e1f 由主控重新下载，核对原稿、附件、散列及 13 条 Lean 算术。上游示例和本次新证书各自运行，本包只为新增有理程序配齐输入。12 月 3 日沿用同轮来源扫描，本次投影仅用内积与核 Cauchy。尚未将新推导形式化。
