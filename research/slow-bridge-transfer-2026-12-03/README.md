# 慢谱余项、完整物理桥与相邻格距检验

固定物理时间 h，把转移损失分给五个时间配对和给定两张完整端片的条件方差。给出保留字典、传播泄漏和遗漏方向的联合充分条件。原 32 梯中性双圆数据覆盖名义同体积下的一个粗细格对。细格已有自己的纯度输入，未知细格的低能估计仍待证明。

[原场取样和数值](math_tools/handoffs/2026-12-03/slow-bridge-transfer/README.md) · [推导与反例](math_tools/handoffs/2026-12-03/slow-bridge-transfer/PROOF.md) · [工具卡](math_tools/handoffs/2026-12-03/slow-bridge-transfer/card.json)

解压后在包根目录执行

~~~sh
sha256sum -c SHA256SUMS
p=math_tools/handoffs/2026-12-03/slow-bridge-transfer
python3 -B "$p/check.py" verify
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" full --lean
python3 -B "$p/lift.py" --input "$p/example.json"
~~~

快速复算只需 Python 标准库。完整重放使用 NumPy 和 SciPy，另可用 Lean 4.36.0 和 Std 核对 11 条算术引理。主要原始输入为 32 梯 98,304 行中性缝合实验。独立单圆十四项和普通纯度两盒仅带先前报告，各自单列。按随附 MIT 许可开放。
