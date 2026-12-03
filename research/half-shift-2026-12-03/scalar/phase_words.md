# 阶段二十六　已有逐相 \(t^{-2}\) 界的常数，以及稠密场词的选相

继续沿原始代码追踪，发现已有两项可以直接使用的结果。对每个由紧支撑测试场词组成的有限线性组合 \(w\)，原构造已经给出对所有相一致的低能估计。更一般的固定场词的热半群二次型也随相连续。这里的热参数就是物理欧氏时间，谱乘子为 \(e^{-t p^0}\)。因此阶段十九对两点迹场作的传递论证，可以升级到一族足以决定完整物理谱的场词。[低能测度的原定理](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Light.lean#L221) · [热核的物理能量表示](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Projection.lean#L94) · [相连续性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Decay.lean#L113)

## 原证明已经排除了多大的低能权重

记 \(P_\xi\) 为能量谱投影，\(v_{\xi,w}\) 为场词作用于真空的向量，\(\Omega_\xi\) 为相内真空。原证明给出
\[
 \forall w\quad \exists B_w,M_w<\infty\quad \forall\xi:\quad
 \|P_\xi((0,u])v_{\xi,w}\|^2\le B_w u^2\quad(0<u\le1),
\]
\[
 0\le\langle v_{\xi,w},e^{-tH_\xi}v_{\xi,w}\rangle-
 |\langle\Omega_\xi,v_{\xi,w}\rangle|^2\le M_w/t^2\quad(t\ge1).
\]
测试的“紧支撑”指每个时空场测试函数有紧支撑。常数对相统一，对不同场词可以增长。固定 \(w\) 时，积分分部还给 \(0<r<2\) 的逆能矩界 \(\int_{(0,1]}E^{-r}d\nu_{\xi,w}\le2B_w/(2-r)\)。上限 \(r=2\) 一般不能从这个估计推出。在无质量自由标量中，若 \(\widehat f(0)\ne0\)，直接积分正光锥测度 \(d^3p/[2|\mathbf p|(2\pi)^3]\)，即得 \(\nu_{\phi(f)}((0,u])\sim|\widehat f(0)|^2u^2/(8\pi^2)\)。相同幂次可以与无隙谱共存。[原证明逐相的真空扣除和衰减](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Vacuum.lean#L48)

如果在稠密的中心化向量上，能把它提升到 \(\|P_\xi((0,u])v\|^2\le B u^2\|v\|^2\)，且 \(B\) 对这族向量一致，那么任取 \(0<u<\min(1,B^{-1/2})\)，谱投影的算子范数就严格小于 1。非零正交投影的范数为 1，故这段谱必空。用时间形式同样可见此事。若有 \(M/t^2\) 的单位向量一致界，在一个 \(t_1>\max(1,\sqrt M)\) 已得到 \(e^{-t_1H}\) 的激发子空间范数至多 \(q=M/t_1^2<1\)，随后每 \(t_1\) 就可迭代一次。因而有机会攻的部分是原证明的常数及其在归一化慢态上如何增长。把 \(\forall w\,\exists B_w\) 改成一个共同常数本身是新的动力学要求。

## 原证明中常数实际从哪里来

在固定相中用局域场词和 \(A\) 作用于真空。设 \(A\) 已按该相中心化，且 \(A\)、伴随场词都能作用于公共域中的真空。对 \(|t|\le1\)，当空间位移超过 \(R\) 后，它们的交换子期望由类空局域性消失。原证明的壳层命题适用于一对实际正谱测度，以其总质量之和取为 \(\|A\Omega\|^2+\|A^\dagger\Omega\|^2\) 即可。每个能量壳 \((u/2,u]\) 的上界是 \(c_R u^2\) 乘这两个范数平方之和。沿二等分能窗保留精确几何级数 \(\sum4^{-j}=4/3\)，得到
\[
 \|P((0,u])A\Omega\|^2\le K_R u^2
       \big(\|A\Omega\|^2+\|A^\dagger\Omega\|^2\big),\qquad K_R=4c_R/3 .
\]
在原代码的参考时间单位下，其 \(c_R=\mathrm{vol}(B_R)\,8\,\mathrm{vol}(B_1)\,(2\pi)/\mathrm{pref}_3\)。\(R\) 可选得足够大以覆盖给定时空支撑。这一固定相写法直接使用壳层引理；原定理为同时处理全部相取了两个词范数的相上一致上界，并将二等分和估为 2。[壳层命题和显式空间代价](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Light.lean#L35) · [类空交换子与原低能定理](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Light.lean#L207)

这有一个定量后果。若 \(\psi\) 是 \((0,u]\) 中的单位向量，而同一固定区域的词给出 \(\|A\Omega-\psi\|\le\eta<1\)，则
\[
 \|A^\dagger\Omega\|^2\ge\frac{(1-\eta)^2}{K_Ru^2}-(1+\eta)^2.
\]
对自伴词，两个范数相同，因而一个支撑大小固定的自伴词在归一化以后可有的低能权重仍为 \(O_R(u^2)\)。任意复杂的局域词可逼近指定态，并不自动给伴随词的定量范数控制。例如在二分系统取 \(\Omega=\sum_{j\ge0}2^{-(j+1)/2}|j,j\rangle\)，所有有限秩左乘算子作用在 \(\Omega\) 上张成稠密空间。但 \(A_j=|0\rangle\langle j|\otimes I\) 满足 \(\|A_j^\dagger\Omega\|^2/\|A_j\Omega\|^2=2^j\)。这是关于伴随与稠密性的代数对照，未对它赋予相对论谱。若假设实际理论出现一系列任意软的标量态，与其盲目扩张整个算子空间，可直接研究制备这些软态所需的支撑或伴随范数能否由非线性 Wilson 动力学限制。[局域态制备与伴随的数学背景](https://arxiv.org/abs/1803.04993)

## 精确混合谱窗到完整指定相的两条已知桥

1. 在正半时空任选有限、点彼此不同的场词 \(b\)。反射词与向未来平移 \(t\) 的词合起来仍逐点分离。合成词的相内期望就是相内 Gram 二次型 \(\langle v_b,e^{-tH}v_b\rangle\)。与工作组对物理迹的处理一样，字符对该确定词的评价连续，其积分是混合表中的同一个词。应用阶段十九的连续滤波证明，若混合差分测度无正能窗 \((0,m)\)，在每个相中 \(P_\xi((0,m))v_b=0\)。
2. 此处的所有正时间点词的线性组合在欧氏 Gram 完备化中稠密。各相从物理希尔伯特空间到该空间的映射等距、满射且交织正时间演化。原构造的指定特征点对应的物理空间正是该见证的空间。因此若对**每个此类词**有**同一个** \(m>0\)，相内谱投影在稠密集上为零，遂在全部物理态上为零。另可从实时间的紧支撑平滑场词出发，原有的正时间二次型本身已对相连续；取紧支撑近似的场词在物理 Hilbert 范数中稠密。两条路径均可避免凭几乎处处推断指定相。[Gram 空间的稠密性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Hilbert/Kolmogorov.lean#L97) · [正时间点词与半群](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OS/Dynamics.lean#L56) · [相内满射](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Projection.lean#L20) · [所选点的物理空间识别](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Pack.lean#L123)

格点输出通常只保证分离测试的矩收敛。对每个固定有限组时间与点词，可以用光滑函数分别逼近各插入点，在两次规定的提取极限之后，靠混合表在互不相撞的点上的光滑性移去逼近。证明同一 \(m\) 的任务仍要求对所有这些固定测试给出相应矩序界；归一化会随截断变化时，误差也须在实际场方向上趋零。对固定词消去真空用正时间差分即可。这个归约说明从完整混合谱窗到指定纯相完整质量间隙所需的结构已经具备，迄今实测的几个标量仍只覆盖其循环子空间。[格点极限接口](positive_time.md) · [工作组验收条款](https://github.com/yang-mills-group/YM/blob/319ecd5274241200b27bb5b143a59133fd670ea6/submissions/openai-20261028/checks/AcceptanceSpec.lean#L63)
