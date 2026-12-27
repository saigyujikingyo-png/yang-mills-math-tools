# 三圆判据的两个尺度与热压常项

[PROFILE](PROFILE.md) 在固定原盒 \(R\) 上只需长宽比受限的矩形上端。本页另外采用 [四轴任意周期 (Q1)](../physical-axis84/RECTANGLE.md) 及其 [空间极限 (Q13)](../physical-axis84/PRESSURE.md)。它们也给同一裸参数的固定物理盒与随 \(R\) 增大的盒之间的比较。这里把 \(J_R\) 在这两种尺度上的贡献分别保留。

## 1　成对抽取

在每个原裸格上减去它自己的四维无限体积压强，写
\[
 \Psi_{R,N}(\mathbf u)=p_N(\mathbf u)-p_{\infty,R,N},
 \qquad \Xi_{R,N}(\mathbf u)=R\Psi_{R,N}(R\mathbf u).
\]
在格点间作多重线性插值，超出首个格点的更小正长度暂取首点值。只关心最终网格充分细时的正紧集。由 (Q1) 和 [A27](PROFILE.md)，对 \(u_i\ge\tau>0\)
\[
   0\le \Psi_{R,N},\ \Xi_{R,N}\le C_\tau\sum_i u_i^{-1},\qquad
   |\partial_i\Psi_{R,N}|,\ |\partial_i\Xi_{R,N}|
             \le C_\tau/u_i^2                                    \tag{A44}
\]
在各插值室内成立。对 \(\Xi\) 用 \(R u_i\ge\tau\) 和 \(R^2/(R u_i)^2=u_i^{-2}\)。导数估计可逐轴积分，含跨室情形。可把任意几个实周期送到 \(+\infty\)，误差在该轴上至多 \(C_\tau/u_i\)。因而等度连续和局部一致紧性也包括无穷端点，例如取坐标 \(1/u_i\)。

只沿原提取。先对每个 \(R\) 取 \(N\to\infty\) 时成对函数的一切局部一致聚点，记为 \({\cal K}_R\)。再把 \(R\to\infty\) 的所有这样的聚点对的极限记为 \({\cal K}\)。用上面的界及 \([1/k,\infty]^4\) 穷尽可知两级集合都非空紧。若 \(F\) 是局部一致拓扑下的连续实泛函，则
\[
    \liminf_R\liminf_N F(\Psi_{R,N},\Xi_{R,N})
             =\min_{(P,Q)\in{\cal K}}F(P,Q).                       \tag{A45}
\]
事实上内层取 \({\cal K}_R\) 上的最小值，外层对实现下极限的对再取聚点即可。不能独立选择两个尺度各自最优的子列。

对任一 \((P,Q)\in{\cal K}\)，\(P\) 在严格正的有限形状上仍有 [A33](PROFILE.md) 的四个方向同一离散谱表示及实解析性。证明中把 (A13) 换为 (Q1)，所有正紧形状上的热迹界一致于 \(R\)。用对角列在每个 \(R\) 中取足够细的网格，逼近指定聚点对，就可逐字使用 PROFILE §2–3。\(Q\) 的对应配分函数取了随 \(R\) 变化的幂，这里只断言它连续。

## 2　相同子列上的三种标量

在同一极限对上记
\[
 \begin{split}
 e_P(t)&=tP(t,\infty,\infty,\infty),\qquad
              \rho_P=\lim_{t\to\infty}e_P(t),\\
 f_Q(\theta)&=\theta[Q(\theta,1,1,1)-Q(\infty,1,1,1)],\\
 a_Q&=2f_Q(1)-f_Q(2)=2[Q(1,1,1,1)-Q(2,1,1,1)].
 \end{split}                                                       \tag{A46}
\]
\(e_P(t)\) 是先把空间送到无限大的热压密度，\(f_Q(\theta)\) 是同列 \(S_R(\theta R)/R^3\) 的极限，\(a_Q\) 是同列 \(S_{2,R}(R)/R^3\) 的极限。这里 \(S_{2,R}(R)=2S_R(R)-S_R(2R)\)。对实时间，按 (A27) 可把谱幂与线性插值相差控制到趋零。\(e_P\) 的单调与凸性也可先由有限横截面热迹取 \(P\) 的极限，再以 (Q13) 把三个空间周期送到无穷。\(f_Q\) 由原格热迹直接过限。两者均非负、递减、凸。又有
\[
           0\le f_Q(1)\le a_Q\le f_Q(0+)\le \rho_P.                \tag{A47}
\]
对固定 \(\theta,t>0\)，充分大 \(R\) 有 \(S_R(\theta R)\le S_R(t)\)。除以 \(R^3\)，右边因 (Q13) 或 (A44) 趋于 \(e_P(t)\)。取 \(\theta\downarrow0\) 和 \(t\uparrow\infty\)，给末项及有限性。中间的不等式是 \(0,1,2\) 上的凸性，左边用单调性。故单对上 \(a_Q=\rho_P\) 恰在 \(f_Q(0+)=\rho_P\) 且 \(f_Q\) 在 \([0,2]\) 仿射时成立，零端点取右极限。

## 3　精确扣掉一项的压强测试

对 \(\tau\le t\le R/2\) 的原格时距，有
\[
 \left|R^{-3}J_R(t)-\left[e_{R,N}(t)-R^{-3}S_{2,R}(R)\right]\right|
                           \le C_\tau\, t/R.                       \tag{A48}
\]
短项 \(R^{-3}S_R(t)\) 用 (Q13)。其余只须比较 \(S_R(2R-t)\) 与 \(S_R(2R)\)。两者之差非负且
\[
  S_R(2R-t)-S_R(2R)
       \le t[-S'_R(2R-t)]\le\frac{t H_R(2R-t)}{2R-t}
       \le C t R^2.
\]
逐盒内层取细化极限时，实数时距可先按 \(a\) 取整，固定正紧区间内误差由 (Q1) 及 \(-S'(u)\le H(u)/u\) 控制。故令
\(j_*(t)=\liminf_R\liminf_N R^{-3}J_R(t)\)，有
\[
 \boxed{\quad j_*(t)=\min_{(P,Q)\in{\cal K}}[e_P(t)-a_Q],\qquad
       \lim_{t\to\infty}j_*(t)=\inf_{(P,Q)\in{\cal K}}[\rho_P-a_Q].
       \quad}                                                       \tag{A49}
\]
首式为 (A45) 应用于连续的有限时间泛函。次式是交换两个下确界，右边不要求取到。这里只有单调极限，没有把 \(t\to\infty\) 和热力学极限任意交换。

因此 [CONE (7)](WINDOW.md) 直接给每支撑相
\[
  \Delta_\xi\ge
   \limsup_{t\to\infty}\frac{-1}{t}
    \log\min_{(P,Q)\in{\cal K}}[e_P(t)-a_Q].                        \tag{A50}
\]
它至少给出 [Q16](../physical-axis84/PRESSURE.md) 的上端测试，因为 \(a_Q\ge0\)。若存在某一对满足 \(a_Q=\rho_P\)，可在 (A50) 用该对的 \(e_P(t)-\rho_P\) 作充分测试，即使常项 \(\rho_P\) 为正也不影响。没有证明必有此对，也没有证明其差有正衰减指数。[原圆降幅](DROP.md) 的可和性则无需这两种压力常项相同。
