# 第 84 轮　原 Wilson 热熵的体积上界和长时判据

本稿讨论[十月构造的固定版本](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)及其中每个满足原假设的矩阵群。先按原物理方体 \(R^4\) 及细化层 \(N\) 选好全部参数，之后即使改变四个周期也保留这一次的裸作用。本文给出新的纸面估计，依赖[第 83 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/23298b4fcc064bab4033843230c6a04c2b120d12/research/physical-cone83-2026-12-12)的局部换带证明。原上游没有形式化本稿的热熵、压力或质量结论。**低温指数上端和正质量隙仍未证明。**

## 1　主结果

设 \(T\) 为含 Gauss 投影的真实转移，\(a=d_N^{-1}\)，\(\mathcal H=-a^{-1}\log(T/\|T\|)\) 在正谱上定义。空间物理周期 \(L_i\) 为原格步的整数倍，\(V=\prod_iL_i\)。\(S_{\bf L}(t)=\log\operatorname{Tr}e^{-t\mathcal H}\)，\(H_{\bf L}(t)\) 为这一热谱归一后的熵。

* **任意长宽比**。对每个固定 \(l_0>0\)，所有 \(L_i\ge l_0\)，全部 \(t>0\)，常数可依赖原群、同一构造和 \(l_0\)，有
\[
 0\le S_{\bf L}(t)\le H_{\bf L}(t)
       \le C V(1+t^{-1})^3[1+\log(1+t^{-1})]^K .
\]
  \(C,K\) 与 \(R,N,\mathbf L,t\) 无关。见[主证明 (11)–(17)](math_tools/handoffs/2026-12-12/physical-density84/RECTANGLE.md)及[另一条四轴证明](math_tools/handoffs/2026-12-12/physical-axis84/RECTANGLE.md)。[高能计数 (8)–(10)](math_tools/handoffs/2026-12-12/physical-density84/COUNT.md)给固定物理横截面上能量不超过 \(E\) 的多重数的对数上端 \(O_{\mathbf L}((1+E)^{3/4}(1+\log(1+E))^{K/4})\)，包括电通量扇区。
* **同一裸作用的压力差**。用 \(p_\infty(t)\) 表示固定时间周期、其它三个周期各自趋于无限的普通配分对数除物理四体积，\(p_\infty\) 再放开时间。\(e_{R,N}(t)=t[p_\infty(t)-p_\infty]\)。对原周期上整格 \(t\ge\tau>0\)，有
\[
 \left| V^{-1} S_{\bf L}(t)-e_{R,N}(t)\right|
                 \le C_\tau\,t\sum_i L_i^{-1}.
\]
  这里下标 \(R,N\) 仍确定裸参数。比较没有减去其它裸格的真空能。见[无限空间热压](math_tools/handoffs/2026-12-12/physical-axis84/PRESSURE.md)。
* **实际支撑相**。沿十月指定提取，先在固定 \(R\) 令 \(N\) 趋于无限，再令 \(R\) 趋于无限。原 \(R^3\) 空间有
\[
 J_R(t)=S_R(t)+S_R(2R-t)-2S_R(R),\qquad
 j_*(t)=\liminf_R\liminf_N R^{-3}J_R(t).
\]
  对每个支撑相的正能谱下边缘，有
\[
 \Delta_\xi\ \ge\ \limsup_{t\to\infty}\frac1t\log\frac1{j_*(t)} .
\]
  [两尺度公式 (A48)–(A50)](math_tools/handoffs/2026-12-12/physical-audit84/SCALES.md)把 \(j_*(t)\) 写成配对聚点上 \(e_P(t)-a_Q\) 的最小值。对任意一对，\(a_Q\) 是同序列上 \(R^{-3}[2S_R(R)-S_R(2R)]\) 的极限。也可只用 \(\liminf_R\liminf_N e_{R,N}(t)\) 作为较弱的充分检验。把 \(e\) 与 \(a\) 各自择优再相减会破坏证明。
* **消去与时距无关的部分**。在原方体，取两张完整片间的互信息 \(I_s\)，\(s\) 是物理时距。若某一相在 \((0,g)\) 有谱，原提取中 \(3\le s\le R/4+2\) 的整数时距满足 \(I_s-I_{s+1}\ge c_gR^3 e^{-2gs}\)。见[同圆下降量 (A34)–(A35)](math_tools/handoffs/2026-12-12/physical-audit84/DROP.md)。其归一化下极限可和。这里指数中的 2 需保留。

## 2　核查次序

1. [上游契约](math_tools/handoffs/2026-12-12/physical-rg83/INPUT.md)、[局部换带审计](math_tools/handoffs/2026-12-12/physical-audit84/AUDIT.md)和[原相覆盖](math_tools/handoffs/2026-12-12/physical-audit84/WINDOW.md)分别核对同一历史、条件分母、稠密词与相的满支撑。空间宽度可依赖低窗见证。没有把单个剪切源的谱上界推广到所有局域词。
2. [弧延拓](math_tools/handoffs/2026-12-12/physical-axis84/BRIDGE.md)通过带插入迹的插值和相对熵对偶，使一份改变后的原长圆在许多短弧上同时呈现短圆的完整边缘。只控制一条弧会在吸收热熵时丢掉所需因子。[逐层递推](math_tools/handoffs/2026-12-12/physical-axis84/RECURSION.md)缩短读取弧，同时保留共同边缘与两边护带。
3. [面积估计](math_tools/handoffs/2026-12-12/physical-axis84/AREA.md)、[失配输送](math_tools/handoffs/2026-12-12/physical-axis84/TOPOLOGY.md)、[有限记录](math_tools/handoffs/2026-12-12/physical-axis84/MARKED.md)处理中心商、分支及大体积中的大量局部例外。另有[直接的单连通估算](math_tools/handoffs/2026-12-12/physical-density84/EXTENSIVE.md)和[按原方体停止](math_tools/handoffs/2026-12-12/physical-codim84/THEOREM.md)的推导。
4. [联合条件熵](math_tools/handoffs/2026-12-12/physical-audit84/TILT.md)、[短时计数](math_tools/handoffs/2026-12-12/physical-audit84/SHORT.md)、[全部群](math_tools/handoffs/2026-12-12/physical-audit84/ALL.md)核查逐轴延拓中的条件化和极限。[形状紧性](math_tools/handoffs/2026-12-12/physical-audit84/PROFILE.md)保留同一条子列上的全部有限矩形。实时间允许谱幂，涉及概率测度的几何步骤用整格周期。
5. [谱行列式](math_tools/handoffs/2026-12-12/physical-audit84/DET.md)控制形状紧集上的全部有序能级。[单边预测](math_tools/handoffs/2026-12-12/physical-audit84/PREDICT.md)用随机公开顺序把同圆下降量的指数改写成一把固定函数的条件方差改善。其条件仍含整条带。
6. [普通弧判据](math_tools/handoffs/2026-12-12/physical-axis84/ONCUBE.md)把剩余量写成原作用在真端片上的桥密度矩。[双副本条件估计](math_tools/handoffs/2026-12-12/physical-codim84/PAIR.md)、[尾信息率](math_tools/handoffs/2026-12-12/physical-codim84/TAIL.md)和[直柱公式](math_tools/handoffs/2026-12-12/physical-codim84/CYLINDER.md)区分给定完整隔层与无条件的远距记忆。两者的费用可能不同。
7. [四轴对照](math_tools/handoffs/2026-12-12/physical-density84/FOUR.md)有单真空、对每个轴严格正的可逆转移、完全相同的四周期配分，甚至满足 \(H_{\bf L}(t)\le CV/t^3\)。扩盒极限中仍有一把有界读数按 \(t^{-3}\) 衰减。[单段二阶反例](math_tools/handoffs/2026-12-12/physical-density84/REVERSAL.md)与[带噪反例](math_tools/handoffs/2026-12-12/physical-codim84/OBSERVED.md)分别检验另外两种逆用。均不具有全部指定 Wilson 条件。

## 3　复算与范围

从发行目录根运行以下命令。环境需 Python 3 和 NumPy，离线测试不调用网络。

```bash
OPENBLAS_NUM_THREADS=1 python3 -B replay-all.py
```

四份 check.py 可分别运行。[审阅清单](math_tools/handoffs/2026-12-12/physical-density84/AUDIT.md)列出可重放的算例和未独立验证的部分。可另用十月完整源码目录核对固定散列。没有新增生产链，也没有把低阶统计验收、有限群对照或源码散列检验当成四维连续正隙证明。
