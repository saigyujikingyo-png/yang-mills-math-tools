# 任意两片的改进区间

沿用 [CYLINDER](CYLINDER.md) 以及第 66 轮 [INFORMATION](../spatial-maxwell66/INFORMATION.md)、[FAR](../spatial-maxwell66/FAR.md) 的 \(I_N(w),S_2(N),J(N),\mathcal I(N,w)\)。各轴长度按格步计。\(L\ge r=\lfloor\sqrt\beta\rfloor,\ V=L^3,\ \tau=\beta^{-1/2}\)。取
\[
                  b=\lfloor\tau^{-1/4}\rfloor,\qquad
                  E_N=\tau\min(N,b).
\]
则 \(4\le N\le r\) 时无须假定偶数便有
\[
                     |S_2(N)/V-J(N)|\le C N\tau.                   \tag{G1}
\]
任意 \(N\ge4,\ 1\le w\le N/2\)，包括 \(N=\infty\) 的同一有限空间时间真空，满足
\[
 \boxed{\quad |I_N(w)/V-\mathcal I(N,w)|
                    \le C(E_N+\sqrt{E_N/w^3}).\quad}                \tag{G2}
\]
因此 \(w\to\infty,\ w=o(\beta^{1/8})\) 时 \(w^3I_\infty(w)/V\to d\pi^2/720\)。若偶数 \(N\to\infty,\ N=o(\beta^{1/8})\)，则 \(N^3S_2(N)/V,\ N^3 I_N(N/2)/V\) 均趋于 \(d\pi^2/24\)。本页改进适用的格步长度，要求空间盒边长至少达到 \(\sqrt\beta\) 的量级。沿裸参数对数增长的轨迹，这个时间区间的物理长度仍趋于零。

## 1　保留常数和低纵模

在 \(2F_N^*-F_{2N}^*\) 中全部线性项精确消去，余下是
\(d\sum_{B,k} m_k\log\coth(N\omega(k)/2)\)。
由 (C1) 即得 (G1)，其中 Riemann 误差为 \(O(1/r)\)。详细地，这里及任意两臂 \(w,N-w\) 的未扭转项作为 \(p\) 的函数，在原点外有上端 \(C(1+\log_+(1/|p|))\) 且梯度有上端 \(C/|p|\)。每个开盒频率网格在第一卦限的宽度 \(O(1/r)\)。原点附近固定几个小格对密度贡献 \(O(\log(2r)/r^3)\)，其余按梯度积分给 \(O(1/r)\)。坐标平面上正确的重数低于二，按平面格点壳 \(|k|\asymp j\) 逐个整数半径计，所需总修正至多
\(C\sum_{j=1}^{Cr} j(1+\log_+(r/j))\le C' r^2\)
每盒，再除盒体积即得。不能在全部平面点上统一收 \(\log r\)。

令 \(\widetilde X_t=(Z_t,u_t,\text{标记}_t,K'_t,W_t)\) 为真实空间片扩大的坐标。由 [CHART](CHART.md)，从 \(\widetilde X_t\) 逐片恢复 \(X_t\)。从 \(X_t\) 反向只增加独立的局部辅助随机性，包括好片上的小球旋转和坏片补充的 Gaussian。于是两片的互信息与用 \(\widetilde X\) 相同。对独立辅助量扩大的边界片作条件化也不改变其余片的条件互信息。根时间表 \(U=(H_{B,t})\) 保留物理原坐标。

给定 \(U\) 后，\(Q\) 中除 \(Z_t\) 之外的空间坐标在不同片间独立，且独立于所有 \(Z\)。这些量可以按 [INFORMATION (23)](../spatial-maxwell66/INFORMATION.md) 以联合相对熵为误差一次舍去。该链式恒等式只需被舍去的两端在比较律下为给定分布的乘积且独立于保留量，允许同一片的缝边有 (C3) 的树相关。给一段长 \(j\) 的根时间表造成的互信息变化至多 \(C j V h/r^3\)，允许已给两端真实空间片。确实，在原 Haar 坐标下每根时间键只入固定个面，后验对每个根参数的对数 Lipschitz 上端为 \(C\beta\)。对其余变量的正积分和逐片独立辅助随机化均保持此界。逐键在密度最大点附近积分半径 \(c/\beta\) 的球，得到对独立 Haar 的相对熵上端。用链式法则，给根表前后的互信息差绝对值至多两片整体对根表的条件互信息，故得所述费用。

## 2　整圈及局部桥

当 \(N\le2b\)，对 (C1) 给定全部根表。由 (C2) 和 [FAR §1](../spatial-maxwell66/FAR.md) 的两臂 Schur 补，\(Q\) 条件互信息与平凡扭转值之差为 \(-\sum_B\Delta_B\)。此差的真平均已在 (C1) 内。对任意非退化 Gaussian 对，若比较互信息为 \(I_Q\)，相对熵为 \(D\)，则 [INFORMATION (26)](../spatial-maxwell66/INFORMATION.md) 给
\[
                    |I_P-I_Q|\le2D+2\sqrt{D I_Q}.
\]
在根表上平均，用 (C1)、Jensen 和平凡扭转项 \(O(V/w^3)\) 得 (G2)。最后的离散项上端也可先用积分和 \(O(V/r)\) 误差，因为 \(w\le b\)。

当 \(N>2b\)，由 [FAR (30)–(31)](../spatial-maxwell66/FAR.md) 和 (G1) 有
\[
 I_N(w)\le CVb^{-3}\quad(w\ge b/2),\qquad
 |I_N(w)-I_P(X_0;X_w\mid X_{-b},X_b)|\le CV b^{-3}\quad(w<b/2).
\]
这里用正谱给 \(\log\mathcal Z(j)\le S_2(j)\)，在 \(j\asymp b\) 的时段 (G1) 给 \(O(V b^{-3})\)。前一情形已足够。后一情形把圆分成 \(\lfloor N/(2b)\rfloor\) 个开段，边界空间片和段外全部坐标、根表固定。每段同时收入两侧紧贴端片的非根时间键 \(B'\)。在 \(P,Q\) 下段内条件律分别独立，只需该段的端片与局部根表。对 \(P\) 可由原相邻片因子化验证，\(f_t\) 逐片确定，平移 \(B'_t\) 只用这一步的两端。对 \(Q\) 归一行列式只依赖根表，故在条件化后不耦合各段。由时间平移不变性及 (C1) 的相对熵链式法则，每段条件相对熵真平均至多 \(C bV\tau\)。这里使用的是相同真实端值下的 \(Q\) 桥，无须在比较律上先取指数再作最近点投影。

对 \(Q\) 的 \(Z\) 桥去掉逐步正交输运后，各横向模为两端 Dirichlet 标量链。在 \(0,w\) 处的典型相关平方为
\(\sinh((b-w)\omega)/\sinh((b+w)\omega)\)，均值可依端点。每一模的互信息为
\[
 -\tfrac12\log(1-e^{-2w\omega})
       +\tfrac12\log\frac{1-e^{-2(b+w)\omega}}{1+e^{-2b\omega}} .
\]
修正项非正，绝对值至多 \(-\log(1-e^{-2b\omega})\)，按整数频率壳相加至多 \(CV b^{-3}\)。首项读出 \(\mathcal I(\infty,w)\) 加 \(O(1/r)\) 的密度误差，和 \(\mathcal I(N,w)\) 再差 \(O(b^{-3})\)。条件 Gaussian 比较、舍去辅助坐标及根表按前节处理。由于 \(b^{-3}\asymp b\tau\)，得到 (G2)。

固定 \(L,\beta\) 时，原连续正核有简单正首值，除以首值后的幂在补空间上算子范数趋零。两侧各留一步，以有界的核行二范数得一致核收敛，故固定 \(w\) 时两片密度与互信息收敛到时间真空值。最后才令裸参数和空间边长变化，按 [FAR (29)](../spatial-maxwell66/FAR.md) 及 [INFORMATION (27)](../spatial-maxwell66/INFORMATION.md) 的积分缩放得到上述常数。
