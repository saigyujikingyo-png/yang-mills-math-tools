# 在原来一对传播源上检验尺度响应的差异

本节把 [ORTHOGONAL](ORTHOGONAL.md) 的正平方接到[第一批可数稠密低窗读数](../seam-order/DENSITY.md)。适用于固定紧连通矩阵群的既定 Wilson 构造和同一提取的支撑相。所有上端、下端必须使用同一个原周期、同一个源、同一个规范群。每一轮取固定整数 \(l=1,2,4,\ldots\) 中的一项。

## 1　实际要比较的矩阵

取同一真内臂原表 \({\bf U}\)，两对完整片的预测为 \(F,G\)，其 Gram 分别为 \(C,D\)。设在固定 \(r\) 维子空间上 \(C\succeq D\succ0\)。由反向鞅，
\(F^*G=D\)。令
\[
 V=D^{-1/2},\quad K=(V^* C V)^{-1/2},\quad
       X=F V K,\qquad Y=G V.
\]
于是 \(X^*X=Y^*Y=I,\ X^*Y=K,\ 0<K\le I\)。内积始终包含原场期望。换到下一块时允许重新计算 \(V,K\)，但子空间和源表必须共用。不要求 \(C,D\) 对易。直接有
\[
 {\cal L}=\log\det C-\log\det D=-2\operatorname{tr}\log K
      \ \ge\ \|X-Y\|_{\rm HS}^2=2\operatorname{tr}(I-K).              \tag{13}
\]

取下列任一套响应。每个分组是一对取值于同一 Hilbert 空间的矩阵 \((U_j,V_j)\)。两侧各有一项单独的残余，分别取
\[
 ((I-P_0)X,0),\qquad(0,(I-P_0)Y).
\]
其余的项取：

* 离散版。按 \(Z_j\) 分开，用 \((Z_j X,Z_jY)\)，并在最后带上 \((P_JX,P_JY)\)。可以细分每个投影。
* 连续版。按时间、粗边和可观测事件将 [ORTHOGONAL (11)](ORTHOGONAL.md) 的梯度分成互不重叠的组。每组用 \((\nabla_e m_t^X,\nabla_e m_t^Y)\) 限制在该组上，内积按 \(dt\,\nu_t(dy)\) 求和。截断时间时把剩余两份条件预测作为共同尾项，或只在下面的下界中舍去尾项。

完整分组满足 \(\sum U_j^*U_j=\sum V_j^*V_j=I\)。每块只要求其本身两端有统一上确界 \(M\)，即每个单位系数组合的上确界至多 \(M\)。\(M\) 在固定 \(R,A\) 下与截止、块无关即可。由 (7)，
\[
 \left|2\operatorname{tr}(I-K)-\sum_j\|U_j-V_j\|_{\rm HS}^2\right|
                \le rM^2 o_R(a^p) .                                \tag{14}
\]
右端对同一允许窗宽和几何取一致小量。两份残余要分开放，正是因为该交叉已由 (7) 支付。

在固定组定义 \(A_j=U_j^*U_j,\ B_j=V_j^*V_j\)。可依次取三个下端
\[
 \begin{split}
 \Lambda_1&=\frac1r\sum_j\|U_j-V_j\|_{\rm HS}^2,\\
 \Lambda_2&=\frac1r\sum_j\left[
  \operatorname{tr}(A_j+B_j)-2\operatorname{tr}
                \sqrt{A_j^{1/2}B_j A_j^{1/2}}\right],\\
 \Lambda_3&=\sum_j\left(\sqrt{\operatorname{tr}A_j/r}
                                 -\sqrt{\operatorname{tr}B_j/r}\right)^2 .
                                                                    \tag{15}
 \end{split}
\]
由极分解和迹范数对偶，
\(\operatorname{Re}\operatorname{tr}U_j^*V_j\le\|B_j^{1/2}A_j^{1/2}\|_1
 \le\sqrt{\operatorname{tr}A_j\operatorname{tr}B_j}\)。
所以 \(\Lambda_1\ge\Lambda_2\ge\Lambda_3\ge0\)。无须广义逆，奇异项也成立。对完整分组，任意预设有界实权重 \(|w_j|\le1\) 另给
\[
       \Lambda_3\ge\frac14
             \left(\sum_j w_j\operatorname{tr}(A_j-B_j)/r\right)^2 .
                                                                    \tag{16}
\]
证明只需对两个平方根的差与和用 Cauchy，和的平方总计至多 4。对矩阵项或所选方向的正负组合均可用 (12) 给 \(\Lambda_1\) 下端。若把同一阶在两个读法中重复加入则不能再用 (14)。

## 2　覆盖范围和顺序

给定 \(A,R\)，两对片从第 57 轮的初始位置向外移动 \(A\) 个物理单位，取宽 \(b=\lceil\beta^4\rceil\) 的不交完整块。最末不足 \(b\) 步的部分不计。令 \(\Lambda\) 为上面三个下端之一，也允许用其任一更小的可证非负量。下述假设给出正隙。

对于所有充分大的固定 \(A\)，允许先选 \(c_A>0\) 及 \(M_{A,R}<\infty\)。需要覆盖的表为[第 57 轮 DENSITY (4)](../coherent-tube/DENSITY.md) 中同一位置的低窗候选原表及其共用子空间，实或复维数至少 \(c_A R^{3l}\)，各块两端归一化读数上确界至多 \(M_{A,R}\)。量词是每个可能的低窗构造都可选上述常数，并在该构造上有下列共同下界，不能为排除某一个表而事后提高 \(c_A\) 或降低 \(M_{A,R}\)。也可直接要求对每个有限 \(M_{A,R}\) 和每个 \(c_A>0\) 成立。若
\[
 \limsup_{A\to\infty}\limsup_{R\to\infty}\limsup_{a\to0}
      {1\over A}\sum_{\rm 块}\Lambda\ \ge 2\ell,
                   \qquad \ell>0 ,                               \tag{17}
\]
则每个支撑相有 \(\boxed{\Delta_\xi\ge\ell/l}\)。相同原表上的任何无界子列即可，极限次序和相必须固定。若只用 \(\Lambda_3\)，在比例 \(\theta\) 的块上给两个响应概率表的总变差下界 \(c\sqrt{ab}\)，已足够得到 \(\ell=\theta c^2/2\)。这只需要检测很小的分配差，仍是原动力学目标。

**证明。** 反设某相在 \((0,g)\) 有正谱，\(g<\ell/l\)。逐相稠密和混合谱支撑、同一个有界代理、多簇及低窗分别按 [DENSITY §2](../coherent-tube/DENSITY.md)。得到原格上的共用 \(r\) 维空间，
\(r\ge c_A R^{3l}\)，起端 Gram 不超过 \(C'I\)，末端 Gram 至少 \(c'e^{-2lgA}I\)，其中 \(C',c'>0\) 独立于 \(A,R,a\)。原表每列上确界有统一上端，给定 \(R,A\) 时，所有归一化方向上确界至多原上端乘 \(\sqrt{N/c'}e^{lgA}\)，\(N\) 是原列数。故 (14) 可逐块使用，不需要逐方向积分时再支付网格维数。

对完整块求和，取 \(p>1\)，由 (13)–(14) 得
\[
      \sum_{\rm 块}\Lambda
       \le r^{-1}\log{\det C_{\rm 初}\over\det C_{\rm 末}}
                              +o_{R,A}(1)
       \le 2lg A+\log(C'/c')+o_{R,A}(1).
\]
因 \(ab\to0\)，\(A/(ab)\) 项余量的总和在固定 \(R,A\) 时趋零。删去末尾步数只会降低左边，原行列式比仍用全部真实步骤。最后两极限与 (17) 矛盾。

## 3　真正缺少的估计

(17) 若拿 \(\Lambda_1\) 整份验收，接近于重新测量原两端的预测损失。它提供严格的分组、截断和正下端。后两式允许只测不同响应的自配对，不用全部有符号交叉。两张响应分布完全相同也可能有正的第一项。例如在同一组中放两个正交单位向量。反过来，取两个相同单位向量则三项全部为零。若要从更小型的一组局域物理计算推进，必须下控分组的实际分离，或在真实先验上控制沿热时间的条件灵敏度。**目前未证明 (17)**。
