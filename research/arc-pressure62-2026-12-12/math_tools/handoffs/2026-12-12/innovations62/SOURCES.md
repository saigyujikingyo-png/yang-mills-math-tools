# 原件、方法来源与离线检验

## 1　固定原件

2026-12-12 再以本地原件和[十月提交的散列清单](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/SOURCES.sha256)核对以下七份文件，全部匹配。此次没有重新编译原 Lean 工程，也没有改动原件。

* [PublicWilson.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L19-L90)、[Law.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L22-L87) 和 [MatrixGroup.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L104-L141) 指定积 Haar 上的真实 Wilson 作用与矩阵群。当前的空隙只切开普通轴，保留整个 Gauss 投影。
* [Scale.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L28-L100)、[RawAxis.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Pert/Asymptotics/RawAxis.lean#L13-L44) 和 [Continuum.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L25-L43) 约定周期、物理单位与细化顺序。邻近热圆仍用原作用和原格距，只有 \(R\) 圆使用支撑相低窗。
* [KernelLocal.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/GRID_APPROXIMATION/KernelLocal.lean#L119-L166) 与[固定粗层的回拉](../uv53/README.md)用于 [第 60 轮的固定带源 (29)–(31)](../innovations60/README.md)。各副本是在同一真实场上平移后的函数，不额外赋予任何条件独立性。

## 2　推导接口

[第 61 轮普通轴热压力](../relative-pressure61/PRESSURE.md)及[子集反例](../variance61/EXCESS.md)说明了绝对热熵和共同简并的区别。[ARC 的实格点交换费用](../arc-pressure62/ARC.md)在本轮给出 (F4)。[SLIT](../relative-pressure61/SLIT.md) 和 [MIRROR](../relative-pressure61/MIRROR.md) 只为 (D10) 提供一个空间方差的充分条件。

[David Pollard 关于得分与条件期望的讲义](https://www.stat.yale.edu/~pollard/Manuscripts%2BNotes/Beijing2010/Utah2007.pdf#page=1)给出统计量降维时 Fisher 信息的经典投影观点。这里用有限格步差商的有界版本，(F7) 直接由完整热弧积分得到。单端量 \(A_l\) 未减均值，两端作差后才是均值为零的得分。[Ghisi、Gobbino 关于 Glaeser 不等式和实函数根的论文](https://arxiv.org/abs/1107.2694)提供实变量背景。这里核只在整数格步保证非负，(F8)–(F10) 给出本设定所需的带取整余量的论证。两文均不涉及本轮的 Wilson 三圆比较。

## 3　复算

从项目根执行

    python3 -B math_tools/handoffs/2026-12-12/innovations62/check.py

脚本仅用 Python 3.10 或新版本的标准库，不联网、不读外部数据、不写文件。SHA-256 为 f4e8a5a5a4e58f01a0364a886da649d3233730e8235885ae280bad931361e24b。

1. 真实闭合概率取两个不同偏置的二态正可逆核的张量积。以显式四本征值和本征向量生成全部切片。取 \(R=64,\ t=2,\ s=3,\ b=4,\ H=22\)，对 \(\sigma=1/4,1/8,1/16\) 取 \(a=\sigma^3\)。逐一核对两边缘、正桥投影和二阶矩下降、三片交换、配对中的长臂符号、倒数求和。末组 \(H^2\) 和约 0.0322643588，\(A_b-V_\sigma\) 约 0.0103072532，(F12) 的最大格步误差约 \(1.49\times10^{-7}\)。
2. 按八个时间位置的真实核乘积求迹，读出三份有相同内部空距的副本。只退后正带，按 (D1)–(D4) 核对三种闭合律。末组得分差平方均值约 0.0108510747，(D2) 两边约为 \(-0.0351351051\)。浮点恒等式的容差 \(2\times10^{-11}\) 乘以一和两边绝对值的最大值。数值例子的同时缩放仅用于检查公式，纸面证明按固定盒、固定物理 \(\sigma\) 后细化的次序。
3. 对 \(k=2,d=6\) 用有理数枚举 \(15^4\) 组四片状态，核查共同标签保留律的逐项支配及其总质量。对四组增长中的 \(N\) 用有理数核查 (S2) 前的配分比，取 \(n=N/2\) 输出 \(N\rho/J_N(n)\) 的浮点值。这些例子不提供真实作用的压力数值或极限。
