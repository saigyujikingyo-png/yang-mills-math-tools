# 固定支撑原环的两个时间读数

严格沿用 [CUBE](CUBE.md) 的条件。在空间原点取一枚正向基本面半迹 \(O_{\rm E}\)，法向为 \(i\)。再用该点的两面 \(i\ne j\) 及其反射，取
\[
 W=(e_ie_j^\top+e_j e_i^\top)/\sqrt2,\qquad
 O_{\mathrm T_2}=\tfrac18\sum_{\sigma\in\{\pm1\}^3}
                      \sigma_i\sigma_j\,\sigma O_W.
\]
\(\sigma\) 是各轴在共同顶点的独立翻转，\(O_W\) 由 [PLAQUETTE](../spatial-shape72/PLAQUETTE.md) 定义。支撑均不离开该点周围的单位立方邻域。在一张原始空间片上取真空去均值、归一后的 \(f_\gamma=f(O_\gamma)\)，定义
\[
   C_\gamma(n)=
        \langle f_\gamma,(T_\beta/\lambda_{0,1})^n f_\gamma\rangle .
\]
这些观测只读规范不变中心中性真空。

## 1　谁能看到哪条谱

对 \(O_{\rm E}\)，关于**通过该面中心**的三张互相垂直的坐标镜面反射，半迹都不变。格上的反射若通过半整数坐标，仅比顶点反射多一个整数平移。首个真实五维簇恰为零空间动量。为证明这点，先在 [第 71 轮](../spatial-well71/FAST.md) 中取根图的所有常值慢向量乘快基态。将空间原点平移后，格坐标是 \(y\) 的线性置换，横向不变且 \(q\) 不动。若所选根随平移改变，切片上的同时共轭不变函数仍取相同值。精确的根图密度与选根无关，可由真实群积分沿全部顶点的共同左或右乘换元，也可由 [ZERO (C4)](../small-coulomb72/ZERO.md) 的零均值表示看出。中性中心投影把不同缝位置归为同一个规范轨道。故这些嵌入向量均平移不变。真谱投影与平移对易，限制到五维真簇又满秩，遂得结论。真空由正性也严格平移不变。

因此 \(\mathrm T_2\) 的三个独立变号方向在单面词上均无贡献。反过来，\(O_{\mathrm T_2}\) 按非平凡符号 \(\sigma_i\sigma_j\) 变换，不读 \(\mathrm E\)。其快方差不大于 \(O_W\) 的快方差，因为对称投影与真空相容。它在首簇的非归一投影保留了 \(O_W\) 的全部**首阶**。确实 \((B_1,B_2,B_3)\) 在慢空间为赝向量，\(Q_W\) 按 \(\sigma_i\sigma_j\) 变号，故在 [第 72 轮 (23)](../spatial-shape72/PLAQUETTE.md) 的未平方矩阵元里作该投影不改主项。由此也知分母非零。

令 \(P_\gamma\) 是各自真实投影，\(p_\gamma=\|P_\gamma f_\gamma\|^2\)。由上述对称性、第 72 轮 (25) 和 [CUBE (15)](CUBE.md)，对充分大 \(\beta\)，
\[
 \begin{array}{rl}
 p_{\rm E}>0.127\,\kappa^2/V^2,&
                  p_{\mathrm T_2}>0.19\,\kappa^2/V^2,\\
 p_\gamma e^{-n\delta_\gamma}\le C_\gamma(n)
                         \le e^{-n\delta_\gamma},& n=0,1,2,\ldots .
 \end{array}                                                       \tag{17}
\]
单个基本方环的精确长时衰减率就是原格**中性第一隙**。两相邻面经反射所给的精确衰减率是第二种张量隙。这里没有通过改变原谱测度舍弃比目标更慢但权重极小的方向，相关禁戒由真格对称性给出。

## 2　提取至任意固定阶

由 [MOMENTS](../small-numeric72/MOMENTS.md)，五维簇上一个能级到它的能量差除以 \(\kappa\) 趋于
\(2^{2/3}(e_{0'}-e_T)>1/2\)。所以对全部 \(n\ge0\) 有
\[
 0\le C_\gamma(n)e^{n\delta_\gamma}-p_\gamma\le
                         (1-p_\gamma)e^{-n\kappa/2}.
\]
因而定义
\[
       n_\beta=\lceil (1+\log\beta)^2/\kappa\rceil,\qquad
       R_\gamma(n)=\log\frac{C_\gamma(n)}{C_\gamma(n+1)} .
\]
对任意固定 \(M>0\)，
\[
   0\le R_\gamma(n)-\delta_\gamma\le
           \frac{V^2}{0.127\,\kappa^2}e^{-n\kappa/2}
                                =o_M(\beta^{-M})\quad(n\ge n_\beta).  \tag{18}
\]
第一步用去掉目标项后仍是单调下降的非负指数和，第二步用 \(\log(1+x)\le x\)。\(n_\beta\) 中的一份 \(\log\beta\) 可换成依赖既定目标阶的常数。

于是可只取两个相邻格步的相关之比，
\[
 \frac{R_{\rm T_2}(n_\beta)-R_{\rm E}(n_\beta)}{\kappa^3}
             \longrightarrow A_{\mathrm T_2}-A_{\mathrm E}
                         \in(1.100327,1.100337).                    \tag{19}
\]
这是理论真空读数。此时相关本身可以很小，(18) 对真实期望成立，不给有限链的相对误差保证。实际物理单位的时间 \(n_\beta a\) 沿指定对数裸轨迹仍趋于零。
