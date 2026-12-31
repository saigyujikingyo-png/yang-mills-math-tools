# 第 271 轮输入与复算

2026-12-29，接[第 270 轮](../physical-marquetry270/README.md)和[固定原件](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/85253bf77d6d3e2c9aa9d60f494f19b707ff9f4b/research/physical-marquetry270-2026-12-15)。原提取、S1 全尾有界、正峰和 BU28 假设如[主文](README.md)。

* [LPT1–22](Point.md) 接 MJF6、12 和 ALV 的行乘子。重核按一次、固定多次和先稠密后缩框的次序，检查理想标签的二次矩。
* LNR1–14 接 [RFL8–11](../physical-glide264/README.md) 的保长二分和正回程。用[斜带程序](slant_check.py) 核 7364 锚点、5488 组带符号镜像与 2304 条标量截断。真移缝配对逐理想核实，计算中不丢平移。
* [LNC1–13](Capacity.md) 接 MQR7 和 LPT17。[差商程序](slope_check.py) 核 512 个有限网和 9 档周期对照。例中显式控制正弦余弦截尾，浮点数仅作校验。
* 在本目录运行 `OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean`。[入口](check.py) 另核 973 组投影损失，自动调两程序及 [Lean 4.32](Audit.lean) 核 41 条标量与有限和引理的公理来源。投影极限和 Wilson 构造属纸面推导。未开生产链，未改三座底库，未给四维低温上端或质量隙。

复查十一组登记源、[六条公开反馈线](../physical-incidence258/INPUT.md)和 [OpenAI 数学历史](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/history.md)，无新外部定理输入。
