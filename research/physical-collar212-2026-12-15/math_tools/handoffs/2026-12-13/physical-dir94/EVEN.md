# 从相邻两个桥到所有奇片与所有偶片

本页给 [FOUR](FOUR.md) 的另一推导。优点是传播前因子不随时间网格变细而增大。在原作用上可以进行一项有限格检验，允许时间步趋零。此时第 3 节列出的假设比固定步的 (D9) 强。

## 1　不丢常数的两次整层重抽

取偶数 \(N_R\ge6\)。先在 (D12) 已经成立的固定盒极限，或在下述不等式精确成立的有限格上工作。对相邻 \(i,j\)，令 \({\cal C}=\operatorname{ran}Q_i\cap\operatorname{ran}Q_j\)。(D12) 即
\[
      \|Q_j v\|\le\rho\|v\|\quad
                 (v\in\operatorname{ran}Q_i\ominus{\cal C}).
\]
理由见 (D13) 的证明。取两个去公共部分的正交投影之积的伴随，反向也成立。置 \(\delta_i(u)=\|Q_i u\|\)。则
\[
        \delta_i(E_j u)\le \delta_i(u)+\rho\,\delta_j(u)
                                     \quad(i\sim j).                \tag{D45}
\]
确有
\[
 \delta_i(E_j u)^2=\Re\langle Q_i E_j u,Q_i u-Q_j u\rangle .
\]
\(Q_i E_j u\) 正交于公共部分，第二项用前述不等式后即得。非相邻的不同下标用交换性，\(\delta_i(E_j u)\le\delta_i(u)\)，且 \(\delta_i(E_i u)=0\)。

令 \(P_b=\prod_{i\equiv b\ (2)}E_i\)，即给定另一种奇偶片和每段的标记，一次重抽同一奇偶全部双段。若 \(u=P_1 u\)，从零的奇点费用起步，逐个施加偶点更新。每个待更新偶点的费用在轮到它之前均不增。于是
\[
 \delta_i(P_0 u)\le\rho(\delta_{i-1}(u)+\delta_{i+1}(u))
                      \quad(i\text{ 为奇}),\qquad
 \sum_i\delta_i(P_0u)^2\le4\rho^2\sum_i\delta_i(u)^2 .
\]
交换奇偶也成立。对一次来回 \(C=P_1P_0P_1\)，它是正半定自伴收缩。若 \(u=P_1u\)，则
\(\langle u,(1-C)u\rangle=\|(1-P_0)u\|^2\le\sum_i\delta_i(u)^2\)，因为偶点投影对易。故
\[
 \langle C^k u,(1-C)C^k u\rangle
        \le(4\rho^2)^{2k}\sum_i\delta_i(u)^2 .
\]
按谱定理，若在 \((4\rho^2,1)\) 有质量，某个紧子窗会违背这个上端。又 \(C=0\) 在 \(\ker P_1\) 上，故
\[
        \operatorname{spec} C\subset [0,4\rho^2]\cup\{1\},\qquad
        \ker(1-C)=\bigcap_i\ker Q_i .                             \tag{D46}
\]
第二式由两个投影的范数取等给出。全轴两种奇偶片的非静态最大相关因此至多 \(2\rho\)。

## 2　有界传播前因子

记 \(d_{\max}\) 为最宽的单段。两读数 \(f,g\) 的时间支架圆距大于
\((2k+2)d_{\max}\)，边支架计入两个端点。则
\[
              \langle g,C^j f\rangle=\langle g,f\rangle
                                 \quad(0\le j\le k).
\]
把相邻的相同投影合并，\(C^j\) 至多用 \(2j+1\) 个奇偶层。第一层只需保留碰到当前支架的双段，至多扩展 \(2d_{\max}\)。以后每次错开一格，已选整段的包络至多再外扩 \(d_{\max}\)。保标记时该标记位于整段内，仍可用这份包络。每次用实际碰到的段作条件期望，因未碰到 \(g\)，配对保持。这个论证也适用于不连通支架。

设 \(m=\operatorname{arcosh}(1/(2\rho))\)。取 Chebyshev 多项式
\[
    p_k(y)=\frac{T_k(2y/(4\rho^2)-1)}{T_k(2/(4\rho^2)-1)} .
\]
有 \(p_k(1)=1\)，在低端区间的幅界为
\(\operatorname{sech}(2km)\)。若 \(f\) 在 (D46) 的本征值 1 的子空间上投影为零，则
\[
                      |\langle g,f\rangle|\le
                        \|g\|\|f\|\operatorname{sech}(2km).          \tag{D47}
\]
固定物理网格时，(D15) 说明对真实时间差源这个条件自动满足。取固定 \(t\) 后在大盒内选 \(2k\ge t/\ell-O(1)\)，仍得 (D10)。这时网点数按最接近的偶数调整，可为固定 \(t\) 留一个额外网步的空隙。投影多项式在 [第 67 轮的传播](../../2026-12-12/bulk-seven67/RUN.md) 已有相近用途，这里从四张片直接给出整层谱上端。

## 3　允许微观网格的精确检验

无标记，原格有限。若对全部邻接四片的 (D7) 取 \(E_b\sup_{|h|\le1}\mathcal D_{\rho_a}(h;b)=0\)，则 (D12) 在完整有限格 Hilbert 空间精确成立。原 Wilson 密度严格正，\(\bigcap_i\ker Q_i\) 只有常数。因为各零空间要求对双段内部可测地无关，可换到等价的全体独立 Haar，逐个删去覆盖全场的双段即可。于是 (D47) 对任意中心化输入严格成立。所有端片的条件最大相关上端 \(\rho_a<1/2\) 是这种精确检验的充分条件。

令网格沿细化变密，\(d_{\max}\to0\)，若
\[
         \liminf_a \frac{\operatorname{arcosh}(1/(2\rho_a))}
                              {d_{\max}}\ge\lambda>0
\]
在各所用原盒上成立，则 (D47) 给固定物理距离 \(t\) 上的极限幅界
\(\operatorname{sech}(\lambda t)\|g\|_2\|f\|_2\)（二范数乘积取上极限）。故 (D17) 给 \(\inf_\xi\Delta_\xi\ge\lambda\)。例如网格恰用每张原片时，只需核对三个相邻原时间步、两端给定的两内片，目标为
\[
           \rho_a\le\frac1{2\cosh(\lambda a)}
                =\tfrac12-\tfrac14\lambda^2 a^2+O(a^4).
\]
目前无此真实裸格上端，且 [EXAMPLES](EXAMPLES.md) 给一个三值退化空间例说明严格正转移本身不保证 \(1/2\)。不能把固定物理步上 (D9) 的任意趋零速度带到本节。这里没有给快速增长的投影次数和多项式系数一次未经估计的极限交换。
