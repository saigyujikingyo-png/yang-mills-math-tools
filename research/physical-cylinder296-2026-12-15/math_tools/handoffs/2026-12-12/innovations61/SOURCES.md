# 斜片和编码的来源与复核

采用[第 60 轮核过的十月七份原件](../innovations60/SOURCES.md)及[固定提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)。[Law.lean 第 22–87 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L22-L87)中的积 Haar、真实面价和规范不变性允许逐面加入式 (1) 的条件高斯。[Scale.lean 第 26–83 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L26-L83)只保证物理周期四整除和原整数分母。式 (2) 不预设 \(s\) 整除 \(R\)。

* [原斜环的实特征拆分](../innovations59/DIAGONAL.md)、[普通双片比较](../dual-innovation60/SHIFT.md)、[投影费用](../innovations60/LABEL.md)给出本稿所用的有限切口工具。这里给跨镜特征一个正高斯版本，便于逐切片取条件律。在式 (9) 比较两方向时仍用普通时间配对。
* [第 60 轮相对热迹](../dual-innovation60/PRESSURE.md)给普通三片条件熵的参照推导。[同一普通矩形的后验差及四字符，提交 787772e1](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/787772e158853e8844ff168459b9160ea890a83b/research/replica-shift-2026-12-12/math_tools/handoffs/2026-12-12/replica-shift/PRESSURE.md)逐项列出两次换轴对 Perron 项的影响。此处改在固定法向长度上插值切向周期，原扭转边缘用于全部带观测。对照[同一提交的有限热核例子](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/787772e158853e8844ff168459b9160ea890a83b/research/replica-shift-2026-12-12/math_tools/handoffs/2026-12-12/replica-shift/BRIDGE60.md)，不能仅凭能谱和四个字符推同源形状增长率。
* [普通轴的整数空隙复制](../variance60/CROSSNOTE.md)式 (55) 给出固定长度、无取整热迹损失的辅助估计。这里仅在一条切向行上沿普通空间方向用它，余下两维的重数并未在式 (15) 中消除。
* [Polyanskiy 与 Wu 的 MIT 6.441 第 2 章](https://ocw.mit.edu/courses/6-441-information-theory-spring-2016/184197ca5d5418da2415d37e929860b9_MIT6_441S16_chapter_2.pdf#page=2)可核对条件相对熵的链式法则。镜线极限中只靠总相关次可加性会丢失条件线熵。[Fröhlich、Israel、Lieb 与 Simon 的反射正性论文](https://www.math.caltech.edu/SimonPapers/93.pdf)提供普通轴棋盘不等式的背景。本文编码给出另一个局部作用，需单独检查其对角镜面。新公式均为纸面推导，未在原 Lean 工程增添证明。

## 离线核验

从项目根执行

    python3 -B math_tools/handoffs/2026-12-12/innovations61/check.py

脚本只需 Python 3.10 或更新版本标准库，不读外部数据、不联网、不写文件。SHA-256 为 fa6c874be827e2e2cba3de569ab3ed0440ed56af6f01e62d8939d748783086e0。

1. 在二维铁磁 Ising 小环的普通、斜向两种整数转移之间逐项检验 (2)。27 组法向长度不能整除切向周期，含切向插值的整数幂不等式。另取两个小环直接按全部自旋枚举，回绕时给 \(x\) 坐标补切向平移。
2. 在四状态、16 步、半周期对合的真实闭合律上检查所有正空距的 (5) 与 (6) 前的有限格误差。示例为 \(g_4\simeq0.0513716818\)、Hellinger 平方和约 0.078281307、条件信息和约 0.102045768。对数和根号核验为浮点，绝对容差 \(10^{-13}\)。
3. 在 12 点循环状态空间，取含小正背景的严格正定懒惰游走，六步后按对跖平移闭合。相邻真边缘归一核的奇偶特征值约为 \(-0.970855738\)，与 \(-9/10\) 的比较以有理数核验。它说明即使空传递严格正定，闭合后的相邻片边缘仍需重新检查。
4. 对三组二位点坐标枚举全部 255 个非空子集的一位矩，以有理数核对 (17)、(19) 的乘数，在两组线长和位数下核对 (18) 的二阶矩。

这些检查只验证几何、符号和有限信息量。没有从有限状态模型估计十月原盒的长弧或短圆热迹。
