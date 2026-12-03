# 来源、版本和核查范围

2026 年 12 月 3 日。主控 [phase-rank 固定稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/1d3375c0e60a611ac39aa34f1ba852b9cb6288a1/research/phase-rank-2026-12-03/math_tools/handoffs/2026-12-03/phase-rank/README.md) 和[68 项原包](https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/1d3375c0e60a611ac39aa34f1ba852b9cb6288a1/research/phase-rank-2026-12-03/wilson-phase-rank-2026-12-03.zip) 的 SHA256 为 `ac1e9553dd026c982478ba5dc49989c94fcbc3f83b7b1b696094d3a3ff0a1c4c`。逐项与工作区匹配。独立解包重跑三份附录、平台检验和 12 条 Lean 标量。GitHub 核读 TOPOLOGY 的 blob `1b0ff8e2a2987c4d49b363d80a6098b54f0ffd68`。[换站和通量](AUDIT.md) 另核了主控正在整合的单中性版本，未在本轮重印其稿件。

* 资料侧 [rank-arms 原发行](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/rank-arms-2026-12-03) 固定 `f1f4130af902ae939cd38fa6a0d712574773bedb`，SHA256 `ec1f884e43bbf25b1b18e5ba00a077e627c0ab16d0c35ca483ee5a56339fea35`。沿用普通圆的两个带源半圆、输出费用和直方图条件，去掉旧左端热倍率，以标量能差滤波支付方向选择。
* 工具侧 [rank-residual 的原文](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/4de13983827417492877779248ea5873d1f1e771/research/rank-residual-2026-12-03/math_tools/handoffs/2026-12-03/rank-residual/OUTPUT.md) 固定 blob `99db7ab877fc980e68d8ba75d338654dac9710d3`。其 (6) 先以原 F 对偶，$F\Gamma^{-1/4}$ 的四范数配 $D\Gamma^{1/4}$ 的 $4/3$ 范数。其 (7) 用核乘法分解，第一因子平方为 U，第二因子四次方由对径两片的完整交乘 S 给出，标签非对角项不能漏。原未截二项尾取偶次差以保负差正号。本轮对负能差直接截平，计算逆向修正，实测允许奇次差。其 [ODD (8)](../rank-residual/ODD.md) 展开四项后由周期反射两两相等，交叉为 $C_{m+r-s}$，$r>0$ 只要分离成立也适用。另核读其同几何的 64 链固定原表及三份关联文件，仅作独立事后检查。
* [输入散列](inputs.sha256) 含上两轮归档内相同路径去重所得的 308 份项目输入，另加工具侧固定版的 5 份文件。原 265 阶段的工作上端按上游复出约 20.911742 倍，不转入这里的普通 6⁴ 圆。

## 研究来源

项目 `python3 -B math_tools/tool.py feeds` 本轮输出 SHA256 仍为 `b71e20bdfda07edd564dabe5806dc7616fb2344bcc40a232b0d765f577ab7413`。GitHub、INSPIRE 与 arXiv 候选在同一 48 小时复用期。另定向检索并核了下列原文。

* [Neuwirth 与 Ricard，Transfer of Fourier Multipliers into Schur Multipliers and Sumsets in a Discrete Group，命题 6.3](https://doi.org/10.4153/CJM-2011-053-9)。在 $S_4$ 上三角投影及其完全范数为 $\sqrt2$。[FILTER (1)](FILTER.md) 给重复列、矩形阈值和单调混合的短证。这个经典投影常数归原作者。新用途是把同一四词上端接到真实原热圆的单向窗和共同选行。
* [von Smekal 与 de Forcrand，Electric and Magnetic Fluxes in SU(2) Yang-Mills Theory](https://arxiv.org/abs/hep-lat/0209149)。开头的电通量与时间扭曲有限 Fourier 关系用于检查投影归一。文中对温度相变的数值研究没有给出本项目的逐相测度正性，后一步靠站点反射、相内聚类和原序列的支配条件。
* OpenAI、Anthropic 的公开数学方法和版本沿用[同日清单](../cycle-entropy/SOURCES.md)。本次迁移的是原模型有限盒输入单独编号、反例先行和形式化分层。未把未公开的推理过程当作证据。21 条新 Lean 检查限于标量恒等式与次序。三角投影、共同选择器、逐相覆盖、热圆传递及原场识别均属纸面研究，未由这些算术声明形式化。
