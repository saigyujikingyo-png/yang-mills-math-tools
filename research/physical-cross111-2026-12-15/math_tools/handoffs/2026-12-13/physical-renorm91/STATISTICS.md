# 两种谱计数极限

采用 [THERMODYNAMICS (T1)–(T3)](THERMODYNAMICS.md) 的纸面结论。所有谱按原普通热表的重数计算。这里只对能量计数，不给实际格态标动量或颜色。

## 1　整个空间盒共同缩小

设 \(\mathbf a\in(0,\infty)^3\) 固定，空间周期 \(X\mathbf a\)，\(V_s=\prod_i a_i\)，\(X\downarrow0\)。令 \(N_{X\mathbf a}(E)\) 是不大于能量 \(E\) 的态数。用 \(j\in\mathbb Z^3\setminus\{0\}\) 和 \(\sigma=1,\ldots,2D\) 标记一组形式振子，对非负整数且有限支撑的占数列 \(\nu=(\nu_{j,\sigma})\) 写
\[
            E_\nu^*=2\pi\sum_{j,\sigma}|j/\mathbf a|\,\nu_{j,\sigma}.
\]
则对每个 \(u\ge0\)，
\[
 \boxed{\displaystyle
       e^{-L(X)} N_{X\mathbf a}(u/X)
          \ \longrightarrow\,
       \frac{V_s^{D/2}}{\Gamma(1+3D/2)}
                       \sum_{\nu}(u-E_\nu^*)_+^{3D/2}.
       }                                                            \tag{N1}
\]
该和在每个有界能量窗内仅有有限个非零项。\(u\) 及 \(\mathbf a\) 在紧集上可同时变化，后者需保持正下端。

证明。把真实谱移到 \(u=XE\) 坐标，计数测度乘 \(e^{-L(X)}\)。由 (T1)，正时 Laplace 变换局部一致趋于
\[
    V_s^{D/2}r^{-3D/2}
       \prod_{j\ne0}(1-e^{-2\pi r|j/\mathbf a|})^{-2D}.
\]
逐模几何级数和 Gamma 积分给 (N1) 的候选测度。将两测度都乘 \(e^{-u}\) 后推到 \(e^{-u}\in[0,1]\)，全部非负整数矩收敛。由多项式逼近得弱收敛，候选在任何有限端点无原子，便可去掉有界窗内的指数权。对收敛的形状序列同理，连续极限给紧集上一致性。

特别是真空和 \(XE\to0\) 的低态总重数相对于 \(e^{L(X)}\) 趋零，但这允许有限或更慢增长的重数。若取任一 \(0<u<2\pi/\max_i a_i\)，(N1) 的右端严格正而只有全零占数贡献。计数系数由三组每色谐动能在 Gauss 约束后的整体测度给出，未宣称算子有精确振子直积分解。

## 2　固定空间的高能极限

记 \(A=D\pi^2/45\)。空间周期 \(\mathbf L\) 固定有限正数，\(V=\prod_i L_i\)。则
\[
 \boxed{\displaystyle
              \log N_{\mathbf L}(E)
                  \sim 4(AV/27)^{1/4} E^{3/4},
                               \qquad E\to\infty .}               \tag{N2}
\]
更一般地，允许空间盒与 \(E\) 一同变化，只需令 \(t=(3AV/E)^{1/4}\)，有
\[
 t\to0,\qquad \min_i L_i/t\to\infty,\qquad t^3 L(t)/V\to0.
\]
这里 \(L(t)\) 是 (T1) 中的标量函数，区别于空间边长。由 [SHORT (I16)](SHORT.md)，对固定 \(s>0\)，
\(S(st;\mathbf L)=(1+o(1))AV/(st)^3\)。
其证明只需 (T3) 及 (U7)，这两者也已由 THERMODYNAMICS 得到。由 \(N(E)\le e^{tE+S(t)}\) 及 \(tE=3AV/t^3\)，立得上端 \(4AV/t^3+o(V/t^3)\)。

为取下端，固定 \(s>1\)，在时长 \(st\) 的热概率下写实际能量为 \(Y\)。对 \(|z|<s\)，有
\[
      \frac{t^3}{AV}\log\mathbb E e^{ztY}
                           \to (s-z)^{-3}-s^{-3}.
\]
在零点的斜率为 \(3/s^4\)，用充分小的正负 \(z\) 作 Chernoff 界，得 \(Y/E\) 在 \(s^{-4}\) 的任意固定小邻域内概率趋一。这里 \(V/t^3\to\infty\)。取 \(0<\delta<\min(s^{-4},1-s^{-4})\)，其中每个态热质量至多
\(e^{-st E (s^{-4}-\delta)-S(st)}\)，且这些态的能量低于 \(E\)。故
\[
       \liminf \frac{t^3}{AV}\log N(E)\ge s^{-3}+3s(s^{-4}-\delta).
\]
依次令 \(\delta\downarrow0,s\downarrow1\) 得 (N2)。同一推导也给高温下能量相对热均值的集中。

(N1) 先缩空间，(N2) 可固定空间。两式都未证明固定空间第一个正能量的数值、空间无限体积极限的单独质量或指数衰减率。

