# 同圆热修正可以先扣除一个已知方向

沿用资料侧 [93274e1f 同圆推导](../math_tools/handoffs/2026-12-03/finite-circle-wall/PROOF.md) 的原普通 \(2n\) 圆，端点外推 \(s\)，\(0<2s<n\)。以下都是有限格同一圆的比较。带宽移动以夹住完整热谱的[邻圆论证](shear_wall_cycles.md)另计。这里不移动圆周，不作真空替代。

记 \(K,J,L\) 分别是 \(P^n,P^{n+2s},P^{n-2s}\) 的密度核，\(R=P^s\otimes P^s\)，\(Z=\operatorname{Tr}P^{2n}\)。所有函数内积取 \(d\pi\,d\pi/Z\)，故 \(\|K\|^2=\langle J,L\rangle=1\)，\(\|J\|^2=Z_{2n+4s}/Z\le1\)。记
\[
 \Psi=KF,\quad\Phi=R\Psi,\quad H=\|\Psi\|^2,\quad t=\|\Phi\|^2,
 \quad M_4=E_\circ|F|^4,\quad D=J-L,\quad\Delta=\|D\|.
\]
这里只讨论 \(M_4<\infty\) 的改进。一般平方可积输入仍可用资料侧原式 (4)、(5)。

## 两种预测器

对 \(Q=J\) 或逐点 \(Q=\max(J,L)\) 置 \(A=|\Phi|^2/Q\)。将实际条件均值 \(\Phi/J\) 或截断预测器 \(\Phi/Q\) 代入同圆平方误差，都得
\[
 H-t+\langle D,A\rangle .
\]
故全背景好窗时 \(cB_\circ\le H-t+\langle D,A\rangle\)，首选 \(Q=J\)。若以坏段算子范数控制例外，则取第二种 \(Q\)，右侧另加 \(4p_{\rm op}H\)。前一种预测器也可按原式 (4) 另付 \(cE[1_{\rm 坏}|F|^2]\)。这些代价不能混用。

置 \(a_Q=\|Q\|^2,\ b_Q=\langle D,Q\rangle\)。两种 \(Q\) 都有
\[
 \langle A,Q\rangle=t,\qquad
 \|A\|^2\le M_4,\qquad b_Q\le \|J\|^2-1\le0 .
\]
第二项因 \(RK=J\)，核 Cauchy 给 \(A\le R(K|F|^2)\)，再用 \(R\) 的收缩性。最后一项在 \(Q=J\) 时为等式，截断时在 \(D<0\) 上只会使内积更小。

把 \(D,A\) 各自投影到 \(Q^\perp\)，保留投影出去的配对符号，得到
\[
 \boxed{\quad\langle D,A\rangle\le
 \frac{b_Qt}{a_Q}
 +\sqrt{\left(\Delta^2-\frac{b_Q^2}{a_Q}\right)
             \left(M_4-\frac{t^2}{a_Q}\right)} .\quad}                 \tag{1}
\]
对于全背景取 \(Q=J\)，这只增加同一组迹中的比 \(Z_{2n+4s}/Z\)。更简的上端不另需这个比值。分别利用 \(\|J\|\le1\) 和 \(\|\max(J,L)\|\le1+\Delta\) 得
\[
 \begin{aligned}
 Q=J:\quad&\langle D,A\rangle\le\Delta\sqrt{M_4-t^2},\\
 Q=\max(J,L):\quad&\langle D,A\rangle\le\Delta\sqrt{M_4-t^2/(1+\Delta)^2}.
 \end{aligned}                                                        \tag{2}
\]
两式都至多为原上端 \(\Delta\sqrt{M_4}\)。可把 (2) 中的 \(t\) 向下取、\(M_4,\Delta\) 向上取。原圆实际测得的是 \(E|G|^2\)，并不等于 \(t\)。若 \(\Psi=R_d\Xi\)，\(R_d=P^d\otimes P^d\)，则
\[
 H-t\le [s/(ed)]\|\Xi\|^2 .
\]
所以同一归一的 \(\|\Xi\|^2\) 上端也能给出 \(t\) 的下端。这里用 \(x^{2d}(1-x^{2s})\le-2s x^{2d}\log x\)。

## 什么时候能省掉重标后的热误差

记 \(e_0=(H-t)/H,\ v_0=\operatorname{Var}_\circ(|F|^2)/H^2\)，\(H>0\)。全背景时式 (2) 给
\[
 \frac{cB_\circ}{H}\le e_0+\Delta\sqrt{v_0+2e_0-e_0^2}.
\]
若 \(|F|\) 恒定，右侧可用 \(e_0+\Delta\sqrt{2e_0}\)。从而
\[
 e_0\ge\left(\sqrt{\Delta^2/2+cB_\circ/H}-\Delta/\sqrt2\right)^2 .
\]
当 \(\Delta=O(s/d),\ s/d\to0,\ e_0=O(s/d)\) 且 \(v_0=o(1)\)，即使乘上 \(2d/s\)，(2) 两式中的热误差仍趋零。截断情形另需 \(p_{\rm op}=o(s/d)\) 才能一同消掉坏段代价。对于一般剪切波函数，不能假设 \(v_0=o(1)\)。取相位会改变传播和正半边支撑。固定格上的四阶中心矩和传播损失必须针对同一个 \(F\)。

## 复核

[有理程序](shear_circle_center.py)在上游 208 个带旗或无旗二态圆上独立用 Walsh 基重建两端传播，与原条件抽样枚举逐项比对。416 个热项均通过投影及简式界。以 \(n=4,s=1,q=3/4,F=1/K\) 为例，\(e_0=0\) 但 \(|F|\) 不恒定。真实外移热修正约 \(0.06424368\)，原上端约 \(0.40739337\)，式 (2) 约 \(0.23434287\)，式 (1) 约 \(0.15438696\)。反例仍排除删除热项。没有新增 Wilson 波函数或第四矩观测，尚无统一质量下界。
