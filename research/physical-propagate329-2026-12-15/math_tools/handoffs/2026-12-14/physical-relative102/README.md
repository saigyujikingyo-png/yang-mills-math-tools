# 第 102 轮　同一时间缝两次重抽的首项

取基本 \(SU(2)\) 的四维各向同性普通周期 Wilson 律，
面权 \(\exp(\beta\,\operatorname{Re} U_p)\)，\(\operatorname{Re}\) 为四元数实部即半迹。
给定相邻两张完整空间片 \(X,Y\)，独立抽 \(q,q'\)，各自按
\[
 d\nu(q)\ \propto\ \exp\{\beta\sum_{e=uv}\operatorname{Re}
     (q_uY_e q_v^{-1}X_e^{-1})\}\prod_x dq_x .
\]
每根正向空间边计一次。可在完整真圆上只重抽一次该缝，其余边保留。
记 \(r_x=q'_xq_x^{-1}=s_x+v_x\)，\(v_x\in\mathbb R^3\) 为虚部，\(\epsilon=\beta^{-1/2}\)。

## 1　结论与限制

令 \(L,L_+\) 分别为空间周期最小和最大值。取 \(\beta\to\infty\)，时间周期 \(n\to\infty\)，
\(L/\beta^{1/3}\to\infty\)。允许各盒先取时间真空。写
\[
 g(z)=\int_{[-\pi,\pi]^3}\frac{\cos(k\cdot z)}
 {2\sum_{j=1}^3(1-\cos k_j)}\frac{dk}{(2\pi)^3},\qquad
 g_3=g(0)=0.252731\ldots .
\]
给空间片的条件期望记为 \(E_*\)，外层对普通 Wilson 律取期望。

若仅求阶数，[ORDER (38)–(39)](ORDER.md) 不用固定模板高斯极限。
对任意时间周期 \(n\ge3\)、空间长宽比至多 \(A\)，有
\[
       \frac{1}{2\beta+1}\le 1-E s_xs_y
            \le C_A(\beta^{-1}+L^{-3})\quad(\beta\ge1,\ L\ge4).
\]
下列首项按前述增长条件。

* [三维格林核](GREEN.md) 与 [空间边分部积分](SCORE.md) 给出
  \(\sup_x E\big|\beta E_*(|v_x|^2)-6g_3\big|\to0\)，且
  \(\sup_x\beta E|v_x|^4\to0\)。
  [低频](LOW.md) 中需要在半径远大于 \(\beta^{1/3}\) 内读足够多的磁面。
* 再设 \(\log L_+=o(\beta^{1/8} L)\)，包括固定长宽比。由 [符号](SIGN.md) 得
\[
 \boxed{\quad
 \sup_{x,y} E\big|\beta(1-E_*s_xs_y)-6g_3\big|\ \longrightarrow\ 0 .
 \quad}                                                            \tag{1}
\]
  故题中的上确界为 \((6g_3+o(1))/\beta\)，系数约 \(1.516386\)。
  这里上确界在期望外。任意给定两片上的一致结论不成立，任意细长盒也有反例。
* [静荷](CHARGE.md) 给出单步条件静荷核的四个奇异值平方的首项。
  两点格距趋无穷时，给全空间片历史，时间方向连续 \(\ell\) 步的双线条件均值，
  其归一 Hilbert–Schmidt 范数平方在 \(\ell/\beta\to\tau<\infty\) 时
  \(L^1\) 收敛到 \(\exp(-6g_3\tau)\)。所选各步须不同。
  固定格距的四个多步奇异值见 [LINES (37)](LINES.md)。
  这项信息损失发生在十月裸轨道的物理时距 \(O(a\beta)\to0\)。
* [真空静荷首根](STATIC.md) 和 [真 Wilson 矩形](LINES.md) 有独立结论。
  只要求 \(\beta\)、三空间周期趋无穷且空间位移 \(z\) 固定。
  \(V_\beta\) 是两静荷相对普通真空的格步能量，先取时间真空。
  \(W_\ell\) 是沿固定空间路与两根时间柱的归一环期望，
  时间长 \(\ell\to\infty\)，圆周 \(n\ge\ell\) 或时间真空。两者满足
\[
       \beta V_\beta\longrightarrow 3[g_3-g(z)],\qquad
       -\frac{\beta}{\ell}\log W_\ell\longrightarrow 3[g_3-g(z)] .
\]
  最近邻系数为 \(1/2\)。格距发散时两者下极限至少 \(3g_3\)，
  还没有匹配上端。这些量包含裸静荷自能。
* [多点时间柱的条件极限](DIFFUSION.md) 按 (1) 的几何条件给出。
  令两套条件独立的时间柱各自按序相乘，再逐点取两积的相对群元。
  当 \(1\le\ell\le n,\ \ell/\beta\to\tau<\infty\) 时，任意预选有限点的联合律
  是时间 \(\tau\) 的相关群扩散极限，所有点再同乘一个公平中心符号。
  同簇各点先沿初片固定短路搬回簇根，扩散协方差率为每色 \(2g(x-y)\)，
  相距趋无穷的簇之间为零。当 \(\ell/\beta\to\infty\) 时相异点联合趋独立 Haar。
  收敛指给全空间片历史的条件连续测试均值在外层 \(L^1\) 收敛，
  正时长还可用密度的 \(C^r\) 范数。[任意片历史 (44)](DIFFUSION.md)
  对 \(\ell\ge\beta\) 给一份柱积或两份相对积的密度误差
  \(C_{k,r}e^{-c\ell/\beta}\)，点数 \(k\) 固定。

* [未投影转移 (45)](GAUSS.md) 在 \(\beta,L\to\infty\) 时，
  局部非零规范荷的最低格步能量为 \((1/2+o(1))/\beta\)。
  最近邻基本荷对以外的其它非零荷型有 \(\liminf\beta E\ge19/36\)。
  [开带逐核上端 (47)](GAUSS.md) 可同时读整层时间柱。

全局中心电通量可留在 Gauss 投影内。普通 Gauss 热迹的冷端上界及指定真空的正质量隙仍待证明。

## 2　证明顺序与输入

[GREEN](GREEN.md) 先在相对伴随旋转的梯度上取条件得分，分出所有高频。
[小块](BLOCK.md) 用真磁面给低频定向提供三个方向，兼证 [SIGN](SIGN.md) 所需的联合概率。
[SCORE](SCORE.md) 在尺度 \(\sqrt t\) 直接对空间边求导。
[LOW](LOW.md) 证明剩余低频的均方比 \(1/\beta\) 小一阶，完成 (1) 所需的矩估计。
[STATIC](STATIC.md) 由条件分部积分和有限电流得到带静荷首根上下端。
[LINES](LINES.md) 以对数凸性控制任意增长时长。
[DIFFUSION](DIFFUSION.md) 用真矩形读数验证近点累积旋转的对齐。

使用下列上游原格输入、[第 99 轮带静荷转移](../physical-holonomy99/FRAME.md)、
[第 97 轮 Bessel 比](../../2026-12-13/physical-positive97/LOCK.md)
和 [第 89 轮局部荷型迹](../../2026-12-13/physical-real89/CHARGE.md)。
其余为本卷纸面推导。
[第 69 轮 TRANSFER (3)](../../2026-12-12/variance69/TRANSFER.md)
给任意一批不同基本面的联合指数矩，对一次重抽后的整份原场也成立。
[同轮 CASIMIR §1](../../2026-12-12/variance69/CASIMIR.md)
给固定盒内按短路搬到同根的 \(\epsilon^{-1}\operatorname{Im} U_p\) 的联合高斯与矩极限，
并给相距趋无穷的有限模板独立极限。只对固定模板使用后者。
从有限圆到时间真空可逐盒选足够长的圆逼近所列有界观测量，保留 \(n\to\infty\)。

复算在项目根运行

~~~sh
python3 -B math_tools/handoffs/2026-12-14/physical-relative102/check.py
~~~

只用标准库，离线只读。[复算结果](CHECKS.txt) 核对代数、三维自由核、平面连通及反向样例，
不计算生产 Wilson 样本或验证所有渐近误差。没有作形式化证明。
