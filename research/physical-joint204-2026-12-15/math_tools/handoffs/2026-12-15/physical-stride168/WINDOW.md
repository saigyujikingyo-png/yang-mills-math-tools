# 正窗的整表读数与空间距离

使用 [共同输入](INPUT.md)、[原历史](../../2026-12-12/physical-rg83/INPUT.md)、[CF1–3](../physical-clock160/README.md) 和 [SU13–29](../physical-screen165/README.md)。四边 \(L\) 同长且 \(8\mid L\)，原单面基本表示。先固定物理前缀及精度，再取同史充分晚外盒、各自充分细格，最后沿普通 S1 无界支增大物理前缀。特别地 \(X\to\infty,\ \beta^A/L\to0\) 对每个固定 \(A\) 按这个次序成立。只用平移多数的版本，补零在全部谱投影前做。

## 1　(54)–(56) 及 (60) 的常数

令 \(E_0=Z_*H_0,\ E=Z_*H_1,\ Q=\mathbf1_{[0,X]}(E_0)\Pi_{\mathscr G}\)，算子 \(\mathcal U\) 的列是 \(u_{e_j}\)，\(P=\mathbf1_{[a,b]}(E_0)\Pi_{\mathscr G}\)。SU29、SU21 给
\[
 \|\mathsf A-F\|_{\rm HS}^2=O(1),\qquad
 \|\sqrt{E_0} F\|_{\rm HS}^2\le CX,\qquad
 \Pi_{\mathscr G}F=F .
 \tag{ST1}
\]
凡 \(H_0\ge\Lambda\) 的部分先付 \(2\|\mathsf A-F\|_{\rm HS}^2\)，再付 \(2C/(\Lambda L^2)\) 即得 (54)。用 \(\Lambda=L^{-2}\) 知 \(\|(1-Q)\mathsf A\|_{\rm HS}^2=O(1)\)。在 \(Q\) 内 \(\|\sqrt{E_0}Q(\mathsf A-F)\|_{\rm HS}^2\le CX\)。半周期给 \(\mathsf A'\) 的同一估计。这证得 (55)，在合并的非负误差 Gram 上按迹删根即得 (56)。要严格中心化只须删去质量平方根一维。

取 \(\mathcal Y=1-e^{-E_0}\)。平稳真扩散给
\[
 p_*=\operatorname{tr}\operatorname{diag}(p_j)\,\mathsf A^*\mathcal Y\mathsf A .
 \tag{ST2}
\]
在 \(P\) 上 \(x/(1-e^{-x})\le b/(1-e^{-b})\)，故
\(M^{-1}\operatorname{tr}G_{a,b}\le 4bp_*/[3(1-e^{-b})]\)。反之 \(\mathcal Y\le I\)，在 \(E_0<a\) 上至多 \(a\)，在 \(E_0>b\) 上的归一化费用至多 \(C/b+O(1/M)\)，由 ST1。非不变方向至多 \(O(1/M)\)。因此
\[
 M^{-1}\|\mathcal U\|_{\rm HS}^2\ \ge\
 M^{-1}\|P\mathsf A\|_{\rm HS}^2\min(a,1)
 \quad\text{且}\quad
 M^{-1}\|\mathcal U\|_{\rm HS}^2\ge 4p_*/5-a-C/b-O(1/M).
 \tag{ST3}
\]
第二式在窗内直接用 \(x\ge1-e^{-x}\)，没有损失 \(a\) 的乘因子。

在 SU21 选的**同一档** \(t\) 上记 \(D=\sqrt{Z_*}\mathcal D e^{-tH_0} F\)。则 \(\|D\|_{\rm HS}^2\le CX\)，\(\|(1-\chi)^{1/2}D\|_{\rm HS}^2=o(X)\)。由交织，\(\mathbf1_{[a,b]}(E)D\) 与 \(\mathcal U\) 的 HS 范差至多 \(O(\sqrt b)+O(bt/Z_*)\|\mathcal U\|_{\rm HS}\)。精确性和点规平移不变性在两处都保留。于是
\[
 \|\mathcal U\|_{\rm HS}^2
  =\langle \mathcal U,D\rangle_{\rm HS}+o(X)
  \le\sqrt{\operatorname{tr}G_{a,b}}\,\sqrt{CX}+o(X).
 \tag{ST4}
\]
这证明 (60)。不需要把 SU21 的截去质量逐列传给任意谱窗。

若 \(p_*\ge\delta>0\)，先固定足够小的 \(a\)、足够大的 \(b\)。因 \(0\preceq G_{a,b}\preceq b I\)，至少 \(c_\delta X\) 个根超过 \(c_\delta>0\)，再与 (56) 的好子空间相交可保留此量级。若全部固定窗的该迹除以 \(M\) 趋零，则 \(p_*\to0\)。取 \(\eta\downarrow0\) 使 \(p_*/\eta\to0\)。ST2 在 \([\eta,\infty)\) 给归一化迹 \(O(p_*/\eta)\)，再次按迹删根，余下 \(X-o(X)\) 个方向的高谱质量一致为 \(o(1)\)。这给出第 36 手的二分。前者仍须另证强带的秩上端，后者仍须控制真两片读数在更小窗内的集中。

## 2　用中点相位估计起点矩

令 \(v\) 为任一 \(E\le b\) 中的点规等变、平移不变精确梯度，\(w=\chi v\)，
\[
 N=\|v\|^2,\quad G=\langle v,\chi v\rangle,\quad
 \mathcal M(w)={1\over\beta}E_\rho\sum_{e,g}
             {\rm dist}_2(x_e,x_g)^2|\nabla_g w_e|^2 .
\]
下式在整窗一致，矩阵版本取任意列组合即可。
\[
 \boxed{\quad
 \mathcal M(w)\le
       3\pi^2 N-{3\pi^2\over2}G+o(N).
 \quad} \tag{ST5}
\]
这里 \(x_e\) 是正边起点，距离取整个周期上的最短欧氏距离。先证中点，再付回原点的代价。

令 \(m_e\) 是正边的中点，\(h_j(e)=e^{2\pi i m_{e,j}/L}\)，
\(\delta=2\sin(\pi/L),\ \xi=1/(2\cos^2(\pi/(2L)))\)。归一化的相位差平方 \(\sum_j|h_j(e)-h_j(g)|^2/\delta^2\) 于一张面的两对对边为一，四对邻边为 \(\xi\)。用 [EX1](../physical-einstein168/SLICE.md)，保留外微分而丢掉非负的四个散度平方，得到
\[
 {1\over\beta}\sum_{e<g,j} |h_j(e)-h_j(g)|^2 E_\rho|\nabla_g v_e|^2
 \le {4b\over Z_*}N+\delta^2 E_\rho\sum_p D_p.
 \tag{ST6}
\]
\(D_p\) 是该面六对 Hessian 非对角块的负二次配对，乘以上述权，每对一次。由 WF21，按原面顺序搬来的四向量 \(z_i\) 的块为 \(c_p I\) 加或减与 \(\operatorname{Im}P_p\) 叉乘的矩阵，故算子范数至多一。记 \(N_p=\sum|z_i|^2\)，不加条件时
\(D_p\le(1/2+\xi)N_p\)。

若面上任一 \(\chi_e>0\)，SU13 在此面给 \(|1-P_p|\le C\beta^{-1/6}\log\beta=:s_\beta\)。因此在 \(D_p\) 中用单位块替换的绝对误差至多 \(C s_\beta N_p\)。令 \(S=z_1+z_3,\ T=z_2+z_4\)，则替换后的值为
\[
 \tfrac12 N_p-\tfrac12(1-\xi)(|S|^2+|T|^2)
                -\tfrac12\xi|S+T|^2\le\tfrac12 N_p .
\]
按活跃与否合并，并用 \(0\le\chi_e\le1\)，得
\[
 E_\rho\sum_p D_p\le (3+6\xi)N-6\xi G+O(s_\beta)N.
 \tag{ST7}
\]
每边入六张面，式中没有假定原未截向量在坏场的质量趋零。圆上每轴相位差至少 \(4\,{\rm dist}/L\)，有序和是两倍，故 ST6 右端乘 \(L^2/8\) 控制中点的未截矩。

**起点换回。** [SU13、20a](../physical-screen165/README.md)、[EX3 后](../physical-einstein168/SLICE.md) 给
\[
 \|\,(d\chi)v\|^2\le C\beta^{-1/4}\log^2\beta\,N,\qquad
 \mathcal M_{\rm mid}((d\chi)v)\le C\beta^{-1/24}\log^2\beta\,N .
 \tag{ST8}
\]
第二个记号表示把该二阶张量代入矩的被积项代替 \(\nabla w\)。又由 [SV7](../physical-survival164/README.md) 的乘子恒等式，场导数误差用 ST8，同面平方差用 \(C/R^2\)，
\[
 \mathfrak h(w)\le C\big(b/Z_*+\beta^{-5/4}\log^2\beta+R^{-2}\big)N .
\]
在所有 \(w\) 非零的面上 \(c_p=1+O(s_\beta)\)，有序括号代价绝对值至多 \(Cs_\beta\sum_{e\in p}|w_e|^2\)。由 WF21 及 Ricci 项为正，
\[
 \beta^{-1}\|\nabla w\|^2+ E_\rho\sum_p |C_p(w)|^2=o(N).
 \tag{ST9}
\]
于是 \(\sqrt{\mathcal M_{\rm mid}(w)}\) 不超过未截中点矩的平方根加 \(o(\sqrt N)\)。两种距离之差至多一，换回正边起点只在平方根上加 \(\beta^{-1/2}\|\nabla w\|\)。这证明 ST5。直接把未截矩的起点和中点等同没有此依据。

## 3　同一平移乘子的两片费用

保留 [EX5–6a](../physical-einstein168/SLICE.md) 的 \(\varphi,d,J_L,\mu_L\)；同一 \(S\) 时间片，\(v=u_z,\ f=f_z\)，另记
\(G_t=E_\rho\sum_{e\parallel0}\chi_e |v_e|^2\)。
则有
\[
 \boxed{
 X\|(1-\Pi_{\mathcal S})f\|^2
 \left[\tfrac32N-\tfrac12G-G_t-\tfrac12\mu_L\mathcal M_0(w)
                              +o(N)\right]\ge J_L N^2 .}
 \tag{ST10}
\]
\(\mathcal M_0\) 只取时间方向。ST9 也允许把此项换成正边起点时间矩。

每张时间面按空间边、时间边交替记 \(z_i\)，令 \(N_s=|z_1|^2+|z_3|^2,\ N_t=|z_2|^2+|z_4|^2\)。平移平均后除以 \(d\) 的三类权为 \(1,1/4,0\)，分别在空间对边、邻边、时间对边。故无条件上端为 \(3N_s/4+N_t/4\)。取 \(\omega_p=\max_{e\in p}\chi_e\)，在其正支上改用平坦估计
\[
 \tfrac12 N_s-\tfrac12 |S|^2-\tfrac14 S\cdot T
 =\tfrac12 N_s-\tfrac14|S+(S+T)/2|^2+\tfrac1{16}|C_p(v)|^2.
\]
替换仍有 \(O(s_\beta)N_p\) 的误差。按比例 \(\omega_p\) 与无条件上端凸合并。需注意 ST9 仅给 \(C_p(w)\) 的平方控制。为控制 \(\omega_p|C_p(v)|^2\)，可以在 \(\omega_p\ge\eta\) 上由 SU13 付
\[
 \omega_p|C_p(v)|^2\le 2\eta^{-1}|C_p(w)|^2+
                    C(\eta R^2)^{-1}N_p .
\]
在另一个区域直接付 \(4\eta N_p\)。先固定任意 \(\eta>0\)，随后送零即得 \(o(N)\)。空间边各入两张时间面，时间边各入六张，故总数为 \(3N/2-G/2-G_t+o(N)\)。EX6a 再把外微分中已经支付的时间矩保留，右端配对仍用原 \(f\)，即得 ST10。
