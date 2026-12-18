# 第 149 轮 P2　原热压强、六面力差与中心扭缝的面积界

2026-12-16，式号 DA。独立审查 [DF](../physical-difference148/README.md)，沿用 [F](../physical-force146/README.md)、[U](../physical-uniform147/README.md) 的原积分、谱计数与截面。下列为待交叉审查的解析证明。第 2 节可独立作为 DF 的审查意见。第 3–8 节证明压强，第 9–10 节才用真实边缘的两次分部。第 11–12 节给空间中心号与反向奇根，第 13 节给长圆及加细，第 14 节作反测。第 15–18 节给扭缝面积界、硬选中心、扇区力差及绕时场的复零点。第 19–20 节独立给出固定短圆的双侧面积界，第 21 节列复算。

## 1　传出的量

取四维各向同性基本表示 \(SU(2)\) Wilson 积分，正边为概率 Haar，\(\operatorname{Re}\) 为基本半迹，反向读逆。三空间周期 \(N_i\ge2\lceil(2\beta)^3\rceil\)，\(V=\prod_i N_i\)，时间任意整数 \(R\ge2\)，两格时正边仍按起点分开。令 \(s\in[\beta/2,3\beta]\) 为裸耦合，\(S=\sum_p(1-\operatorname{Re}U_p)\)。用 F1–2 的 \(p_0,H_R,K(R)\)，F18、F67 的 \(c_{\rm vac}\)，DF57 的 \(F_{\rm src}\) 和绕时角 \(\phi_x\)。置
\[
\begin{split}
 \Psi&=R^{-3}\sum_x F_{\rm src}(\phi_x),\qquad
 p_R[F_{\rm src}]=(RV)^{-1}\log\int e^{-sS+\Psi}\,dU,\qquad
 A_{R,F}=-\partial_s p_R[F_{\rm src}],\\
 P_*&=p_0+c_{\rm vac}/s,\qquad A_*=9/(2s)+c_{\rm vac}/s^2,\\
 P_R^F&=P_*+R^{-4}\max_{0\le\phi\le\pi}
                     \{R^3 H_R(\phi)+F_{\rm src}(\phi)\}.
\end{split}
\]
求导固定格数及源。无源时略去源下标，\(P_R^0=P_*+H_R(0)/R\)。\(\infty\) 是同一空间普通转移首根的真空，极限 \(1/R=0\)。记 \(L_s=1+\log s\)。

**无源结论。** 对充分大 \(\beta\)，所有这些参数以及真空同时满足，某个固定 \(C<\infty\) 有
\[
 \boxed{\quad
 |p_R-P_R^0|+s|A_R-A_*|
       \le C L_s^C\big(s^{-2}+s^{-1}R^{-2}\big).
 \quad}                                                        \tag{DA1}
\]
四轴热力学压强及其两侧负斜率有真空档。**角源结论。** 若 \(\|F_{\rm src}\|_\infty+\operatorname{Lip} F_{\rm src}\le B\) 固定，则各有限圆有
\[
 \boxed{\quad
 |p_R[F_{\rm src}]-P_R^F|+s|A_{R,F}-A_*|
      \le C_B L_s^C\big(s^{-2}+s^{-1/2}R^{-3}\big).
 \quad}                                                        \tag{DA2}
\]
这两式也分别给两圆比较。无源时可把 \(A_*\) 换成任意 \(A_{R'}\)，\(R'\ge R\)，常数可变。含源时可用另一只等长或更长的圆、另一份允许的源，亦可用同空间无源真空。特别
\[
 \sup_{\substack{\beta/2\le s\le 3\beta\\
       2\le R\le\sqrt{\beta}/(1+\log\beta)^{C'}\\R'\ge R}}
 \left[sR^4|A_{R,F}-A_{R',F'}|+
       R^4|p_R[F_{\rm src}]-P_R^F|\right]=o(1)                   \tag{DA3}
\]
对一个充分大的固定 \(C'\) 成立，含所有固定 \(\gamma<1/2\) 的 \(R\le\beta^\gamma\)。在此无源窗口中 \(R\to\infty\) 时，\(R^3\log K(R)/V\to\pi^2/15\)，其固定几何对 \(\log s\) 的偏导趋零。与 DF2 的 \(3/8\) 相比，扩大了格步范围。若 \(s\asymp\log k\)，上端仍是相对每物理单位 \(k\) 格的紫外窗口。

**另两条可分开审查的结论。** 设 \(Z_{\rm tw}\) 是把同一条时间缝和第一空间切口共跨的 \(N_2N_3\) 张面的基本半迹翻号所得的原 Wilson 积分，\(Z\) 为普通原积分。\(N_i\asymp k,\ s\asymp\log k\) 时有如下读法。

* 固定短圆 \(R\ge2\)，每横截面积的扭缝代价 \(-\log(Z_{\rm tw}/Z)/(N_2N_3)\) 在 \(c_R\sqrt s\) 和 \(C s^{3/4}\) 之间。下端见第 19 节 DA79，只用 F3、F41 和 DA53 的正转移证明。上端见第 20 节 DA85，只用单面二阶矩。采用第 8.3 节无源标架后，上端进一步为 \(C_R L_s^C s^{2/3}\)。DA80、DA84 给相距任意物理空间距离的两点处于共同中心邻域的失败概率 \(O_R(k^{-\delta'_R})\)。DA74 给短圆上原**空间**转移奇偶扇区的逐点力差，保留面积指数。
* 固定正物理宽 \(R\asymp k\)，在固定格数、长度至少一的裸区间，DA90 给 \(s(A_{\rm tw}-A_R)\) 的均方根上端 \(C(1+\log\log k)^C/[k(\log k)^{1/4}]\)。这里只变一份中心扭缝。原时间圆伸长的指定裸点力差仍不在此界内。


**证明 DA1–3 的三个关键环节。**

1. 局部定标前保留实际中心的一阶面矩阵和点规矩阵。用 Schur 补的正平方去压缩，以整块同时共轭消去平坦处的所有一次变化。四维每条逆在两次微分后合计至多四个一阶逆。这里要用两根协方差同时变化的估计。
2. 熵和径向分部的余项都保留第一份奇多项式，取其高斯均值为零后再估计差。这样把 \(\epsilon^3\) 降到 \(\epsilon^4 J^3\)，其中 \(\epsilon=s^{-1/2}\)。
3. 第二次分部不需要令完整逆在最大范数下一致有界。在 \(y\) 坐标中对方向作一份凸极小化，边速度在每个样本上有上端。用同一份极小化的一阶方程同时控制径向配对和散度。特别无需把 DF15 移进固定读数，也不用把 DF24 的矩阵当成正阵。

## 2　对第 148 轮的独立审查

此节保留 DF 的原尺度，后文换尺度时会另外说明。

### 2.1　反射和规变

**DF6。** 奇空间长度 \(2n+1\) 的反射用 \(\operatorname{Tr}(K_1 T K_2^*)\)，这里 \(K_i\) 各含 \(n\) 步，\(T\succeq0\) 是余下的一步。内积可取两份 \(K_i T^{1/2}\) 的 HS 内积。布事件一半的平方产生镜像，另一半的平方给原分母，偶数长度取 \(T=I\)。把新插入贴着新的镜面再倍增，每轴在占比 \([1/4,1/2]\) 内停止。块端的面由闭块读取，镜面上重复的指标平方仍是它自己。固定所得空间长方体 \(B\)，时间插入核 \(A\) 只在 \(B\) 读事件，但积分仍在整个原空间。对 \(m=2\lfloor R/(2D)\rfloor\) 及无源时间一步 \(T_0\)，
\[
 \frac{|\operatorname{Tr}A T_0^{R-D}|}{Z_R}
 \le\frac{(\operatorname{Tr} A^m)^{1/m}
         (\operatorname{Tr}T_0^{(R-D)m/(m-1)})^{1-1/m}}{Z_R}
 \le(\operatorname{Tr} A^m/Z_R^{mD/R})^{1/m}.
\]
只用 \(A=A^*\)、偶数 \(m\) 及 \((R-D)m/(m-1)\ge R\)。开空间壁的费用在括号内支付。若 \(D>R/2\)，直接取 \(m=1\)，补区不改时间。DF7 后补区的边长是 \(\gtrsim L\)，周期开合或复制固定份数足够。若在作时间比较前开壁，壁费会多出 \(m\) 倍。后文用 DA 的压强估计重做补区，见第 8 节。

**DF8。** 含整时间圆的局部平坦场由 \(g(R,x)=H g(0,x)\) 在原格下放。交片上不需让各 \(H\) 一致。按边起点取凸组合并单位化，反向只取逆。将一张面上四个起点的权换为同一点的权，差的和为零，逐边付 \(O(h/u)\)。统一权下平均模长偏差 \(O(h^2)\)，四元数乘法的二次余项 \(O(h^2)\)，反向共轭为实线性。于是 \(\|B_0D_0\|\lesssim h/u+h^2\lesssim h/u\)。此改进在后面去压缩时也用到。

**DF14。** 写 \(B(a)=W(a)^{-1}D_{U(a)}\)。令 \(X\) 同时沿原边速度 \(v\) 和点群速度 \(z g\) 运动，令 \(Y_\xi\) 是点群速度 \(\xi g\)，\(\xi\) 固定。DF13 在截面邻域给 \(X(H^*a)=0\)，故
\[
 X(Y_\xi H^*a)=[X,Y_\xi]H^*a
       =-H^*B(a)(\partial_g z+\operatorname{ad}_z)\xi .
\]
右不变场的括号给负号。取 \(\xi=P e_i\)，迹与散度合并给 DF14。投影
\(J_-=I-PN_a^{-1}H^*B(a)\) 满足 \(H^*B(a)J_-=0\)。分解到 \(P,P^\perp\) 后有 \(\|J_-\|\lesssim1\)，\(\|B(a)J_-\|\lesssim u^{-1}\)。后一式利用高列上 \(\|D_0 P y\|=\|H^*D_0 P y\|\)，低列上 \(\|D_0 P^\perp\|\le2/u\)。在 \(J_-\xi\) 上微分固定点方程，\(\partial_g B(a)\) 只读边对数变化 \(B(a)J_-\xi\)，补回 \(\|z\|_\infty\) 中的一份 \(u\)。于是低维迹至多 \(C p u b^3\|v\|_\infty\)。导截断用原场上对所有图同时作 Hölder。DF12 是逐场式，DF15 是总平均式。

### 2.2　短逆、三次项及 DF67

**DF21–24。** 对 \(B_*W_*T\) 的 Gram 阵加低列 \(\tau^2\)，用 Schur 补得完整协方差与高块逆的差为正、秩至多低列数。硬点投影与平滑点投影都给
\[
 \|K T^*P_0 v\|\lesssim\|B_0v\|+
          (\|B_0D_0\|u+d+\tau)\|v\|.
\]
代 \(v=(G_0+\sigma^2)^{-1/2}w\) 使 \(B_s\) 有算子界。DF23 最大范数另用 \(h\ll\sigma^2\) 和 F8。F27 的三因子指数 \(4,4,2\) 控制一次迹范数。DF24 按 \(C,C_a,C_g,C_p,C_s\) 拆四段是必要的。第一段和第三段取正向，则
\(\|L_1\mathcal B(X)\|_{\rm HS}^2\le\|\mathcal B(X)\|\operatorname{Tr}X\)。
第二段平方费用是
\(CM(d/\sigma+\tau^2/\sigma^2)^2\)，DF4 的 \(u\asymp\epsilon^{-3/4}b^{-300}\) 给 \(O_b(M\epsilon)\)。末段按秩付 \(C q u^2\)。直接由 \(\|L_1WL_1^*\|_1\) 推平方费用的推断不成立，DF 第 11.1 节的非对角例已足够。

**DF28、32、42–44。** 令 \(z_3=B(g)\)，\(t_i=(t_{ijk})_{jk}\)，\(A_{ij}=\operatorname{Tr}t_it_j\)。对有界对称 \(D\)，两种插入 \(B'(g)Dz_3,B'(Dg)z_3\) 的线性 Wick 系数均为 \(4\sum_i t_i D t_i\)。后一项的三次系数是在一根外腿乘 \(D\)，前一项的平方和除常数是 \(\operatorname{Tr}(ADAD)\)。故二者都由 \(C\operatorname{Tr}A^2\) 控制，允许 \(A,D\) 不对易。DF32 中双偏差项先用
\(2z_3^*D t(v,v)=v^*B'(Dz_3)v\)，无须 \(L_1Dv\) 的最大范数。
对称 \(W\) 给
\[
\begin{split}
 E\|\nabla(g^*WB(g))-E\nabla(g^*WB(g))\|^2
    &\le20\operatorname{Tr}(W^2 A),\\
 E\langle\nabla(g^*WB(g)),z_3\rangle
    &=2\operatorname{Tr}(WA)+4\operatorname{Tr}(WA).
\end{split}
\]
第一式对 \(B'(g)Wg\) 的每个分量先把二次型对称化再扣均值。第二式用 \(E g_i g_j (z_3)_k=2t_{kij}\)。耦合中逐条件有 \(E_c(Y-g+\epsilon z_3)=0\)，故扣梯度均值精确。DF43 的二次余项只要求 \(L_1(Y-g')\) 有界。三次项的奇偶性仅在整高斯律使用。因 \(W\) 可有负根，这里不能用半正定序直接扔掉余项。

**DF67。** 首段 \(0\preceq W\preceq I\) 后
\(\operatorname{Tr}(WA)\) 是 \(C-C_a,C,C\) 的正张量积二次型。F75 对首根的逐带计数在 \(\sigma R\ge1\) 下仍得 \(O(M\sigma^2\log s)\)。对另两带中的最大频 \(w\ge\sigma\)，先由 \(w^{-2}I\) 使两端张量共享一根边。余下邻项有 \(O(w^2+w/R)\)。两带都低时放大首根再分带，最大频 \(v\) 即使来自首根，其余 \(v_i\le\min(v,\sigma)\)，故
\(v^{-2}\prod_i(v_i^2+v_i/R)\le C\sigma^2\)。不能在放大正张量积之前截去其中一端的空间位置。第二段回中心的费用为 \(C(d/\sigma)^2\operatorname{Tr}A\)，其余低秩段为 \(CqJu^2\)。第三段由 F27、DF8 取 \(C M J^2 h/u\)，DF65 的 \(J^2/u^2\lesssim m\) 和 \(hu=o(1)\) 足够。复核这些步骤后未发现 DF 需撤回的结论。新证明避开了将 DF23 的最大范数估计硬推到 \(\sigma^2\ll\epsilon\) 的困难。


## 3　工作尺度和可变的对数损失

下文 \(\lesssim_b\) 隐去 \(C_B b^C\)，幂 \(C\) 固定。只在筛选坏块时需要区分不同的 \(b\) 幂，届时保留它们。取
\[
 \epsilon=s^{-1/2},\quad b=L_s^4,\quad K_0=10^4,\quad
 h=\epsilon b^{30},\quad d=\epsilon b^{42},\qquad
 L=\lceil s^3/16\rceil .
\]
\([a]_2^\downarrow=2^{\lfloor\log_2 a\rfloor}\)。\(i=0\) 用于无源，\(i=1\) 用于允许源的比较，记
\[
\begin{array}{c|cc}
 i & t_0 & u\\ \hline
 0 &[s^{0.24} b^{-K_0}]_2^\downarrow
      &[b^{-K_0}\min(\epsilon^{-1},(R/\epsilon^2)^{1/3})]_2^\downarrow\\
 1 &[b^{-K_0}\min(s^{0.24},(R^2/\epsilon)^{1/4})]_2^\downarrow
      &[b^{-K_0}\min(\epsilon^{-1},(R^2/\epsilon)^{1/3})]_2^\downarrow .
\end{array}                                                       \tag{DA4}
\]
其中 \(t_0\) 是 F6 的起始长度，\(u=u(R,i)\) 是终点。\(u/t_0\gtrsim s^{1/24}\)，按 F6 分级，比在 \([b,b^3]\) 内。\(t\in[t_0,u]\) 是当前工作长度。空间按 \([L,3L]\) 的顶点数分段，\(R<2L\) 时保留时间圆，否则在处理边缘时也开时间。工作盒顶点、正边数记为 \(M,E\)，有 \(M\le C s^{12}\)。记
\[
\begin{split}
 v_R(t)&=t^3\min(t,R),\quad
 J=1+\log s+t/R,\quad q=M/v_R(t)+M/L,\quad \tau=1/t,\\
 m_t&=t^{-2}+R^{-2},\quad
 e_t=\epsilon^4 J^3+\epsilon^2 m_t+i\,\epsilon/R^3,\qquad
 e_R^{\,i}=\epsilon^4+\epsilon^2/R^2+i\,\epsilon/R^3 .
\end{split}                                                       \tag{DA5}
\]
四开轴也用原来的 \(R\) 作上端。筛选在 \(D\le R/2\) 时会用 \(T'\in[R/2,R]\)，此时 \(t\le D/(32b)\)，上式换 \(T'\) 只改绝对常数。直接代入有
\[
\begin{split}
 \epsilon t &\le b^{-K_0},\qquad
 \epsilon^2t^2 J\lesssim b^{-2K_0+1},\qquad
 v_R(t)e_t\lesssim b^{-K_0+3},\\
 1/v_R(u)&\lesssim b^{4K_0} e_R^{\,i},\qquad
 u^2\sqrt{e_R^{\,i}}\lesssim\sqrt{1+u/R},\qquad
 e_u\lesssim_b e_R^{\,i}.
\end{split}                                                       \tag{DA6}
\]
例如 \(t>R\) 时 \(\epsilon^2t^3/R\le b^{-3K_0}\)，若 \(i=1\) 还有 \(\epsilon t^3/R^2\le b^{-3K_0}\)，故
\(R t^3\epsilon^4 J^3\lesssim b^3(\epsilon^2t^3/R)^2\)。
\(t\le R\) 时 \(J\lesssim b\) 且 \(v_R(t)=t^4\)。最后三式可按 \(R\le\epsilon^{-1}\) 与其反面分开，注意对数缩短后可能 \(u<R<\epsilon^{-1}\)。若 \(R\le\epsilon^{-1}\)，则 \(u^{-1}\lesssim b^{K_0}/R\)，并且 \(u^{-4}\le C b^{4K_0}(\epsilon^2/R^2+i\epsilon/R^3)\)。若 \(R\ge\epsilon^{-1}\)，则 \(u\asymp\epsilon^{-1}b^{-K_0}\)。这些式子说明按 \(1/v_R(u)\) 付一次代价是够用的。

### 3.1　把 F8 的固定小幂换成对数

这里补出 F8 唯一用到任意阶截尾的地方。取 \(\eta(x)=e^{-1/x}\) 于 \(x>0\)，其余为零，\(\chi_0\) 取 \(\eta(x-1)\eta(4-x)\) 从负无穷到 \(x\) 的积分并归一。它在 \([0,1]\) 为零，\([4,\infty)\) 为一，导数上端为 \(C^{j+1}(j!)^2\)。确实在正 \(x\) 上用半径 \(x/2\) 的 Cauchy 估计，再取 \(x^{-j}e^{-c/x}\) 最大值。乘积及与紧支撑附近解析函数相乘保持这一上端。按 F8 把乘子拆成
\[
 a^2 g(a^2\lambda),\qquad
 g(z)=\{\chi_0(z)-\chi_0(z/4)\}/z,\qquad a=t,t/2,\ldots .
\]
最短剩余段同理。对 \(\lambda=8(1-\cos y)\)，非零弧长 \(O(1/a)\)。在每个支撑点沿 \(y\) 取半径 \(c/a\)，\(a^2\lambda\) 在该圆上有固定上端。按链式公式，先固定外层次数 \(k\le j\)，内层增量的 \(k\) 次方的 \(j\) 阶 Taylor 系数至多 \(C^k(Ca)^j\)。外层系数至多 \(C^{k+1}k!\)，故 \(j\) 阶导的 \(L^1\) 上端为 \(C^{j+1}(j!)^2a^{j+1}\)。截到 \(ba\) 的余弦尾按 \(j=\lfloor c\sqrt b\rfloor\) 次分部至多 \(C a^2 e^{-c'\sqrt b}\)。因 \(\sqrt b=L_s^2\)，在多项式大小的工作盒上仍比任意固定负幂小，下文记为 \({\rm negl}\)。

F8 的其余论证只付传播半径多出的 \(b^2\)、梯度对数和频带数。两份对数的积 \(\lesssim b\)，于是
\[
 \mathcal L=\chi_0(\Delta_0/\tau^2)\Delta_0^+D_0^*,\qquad
 t^{-1}\|\mathcal L\|_{\infty\to\infty}
          +\|D_0\mathcal L\|_{\infty\to\infty}\le C b^3.            \tag{DA7}
\]
一维懒核在均匀指派坐标后取 \(1/4,1/2,1/4\) 三点步，如 U 第 19.1 节。后续图的 \(b^6 t h=o(1)\)，\(td=o(1)\)，初始图的 \(b^6\epsilon t_0^2 b^5=o(1)\)，故 F8 的收缩及 F9 的截面体积可用。体积证明的 \(s^{-40}\) 小球允许 \(O(s^{12})\) 维。固定点逆在 DF13 所需的扰动 \(C b^3 td\) 也趋零。F29 另有指数尾，无需用本段截尾。分级数 \(O(\log s/\log b)\) 可增长，每层只在单盒对多项式个子块取并，总因子 \(\exp(O((\log s)^2))\) 可由 \(e^{-c b^{10}}\) 吸收。各层图重新选中心，不连乘估计常数。

### 3.2　截面与行列式

后续图采用 DF8 的平滑中心，标架提升及整圆接缝按 DF 第 2.2 节，\(t\le R\) 用提升，\(t>R\) 用 F51。初始图用 F 第 2.1 节和 F52，面限 \(\epsilon b^5\)，边限 \(d_0'=\epsilon t_0 b^{14}\)，不必平滑。下列各节如未特指，均处理后续图。

沿用 F7–18 的记号，\(U(a)=\exp(a)U^0\)，\(F\) 是两条正对角路之差，\(S_Q=\|F\|^2/2\)。\(D=D_0\) 是中心点规生成元，\(\Delta=D^*D\)，\(P,H,\mathcal S,T_1,T_2\) 分别为高点列、高点的归一边列、正交补、高低截面边列。\(B_0\) 是中心面导数。取图内指定 \(a_*\)，记
\[
 \mathcal B=B_*W_*,\qquad \mathcal V=W_*^{-1}D_*,\qquad
 Z_*=P(P^*D^*\mathcal V P)^{-1}P^*D^* .
\]
这里 \(Z_*=PN_{a_*}^{-1}H^*\)。记 F12 的纯高协方差为 \(C_{\rm hi}\)。亦用 DF21 的完整协方差 \(C\)，其逆在截面上是
\(\mathcal B^*\mathcal B+\tau^2 T_2 T_2^*\) 的压缩。对两者统一把拉回记为 \(L_1\)，即协方差为 \(L_1 L_1^*\)。每次均在相应的 \(y\) 维数求期望。因 \(\|\mathcal B-B_0\|+\|\mathcal V-D\|\le Cd=o(\tau)\)，F10–12、DF21 与 DF27 的证明保留，
\[
 C_{\rm hi}\preceq C\preceq C_0 R_\tau,\qquad
 R_a=(\mathcal A_0+a^2)^{-1},\quad
 \operatorname{Tr} C^2\lesssim MJ,\quad
 \max_j C_{jj}\lesssim1,\quad \|L_1\|\lesssim t .                 \tag{DA8}
\]
F16 的边界法向求差包含真开壁。若有四开轴，F10 的同向边采用开端零延拓，异向按自由端点，F35 在距任一真壁 \(t^2+2\) 内付同一费用。其余起点到 \(t^2\) 步看不到周期绕行。

行列式保留 F 第 11.1 节的添行法。U53–55 只需 \(d=o(\tau)\) 和实际点协变 Laplace 的懒游走支配，给 F14 中 \(\|X\|_{\rm HS}\lesssim\sqrt J\|F_*\|\)。因此 F13、DF22 里除 \(O(q\log s)\) 与曲率费用外的额外项为
\[
               CM\epsilon^2 d^2 J+O(Ms^{-9}).
\]
\(J\log s=o(s)\) 足够吸收其余曲率平方。完整协方差时再用低块的 Gram 行列式下端 \(\tau^{\dim T_2}\)。这里若继续使用 \(M\epsilon^2 d^4 t^4\) 会损失所需阶数。


## 4　高斯常数的定标，先保留两份实际矩阵

本节和下节证明，对 DA8 任一协方差，
\[
 \boxed{\quad |c_Q-c_{\rm vac}|\lesssim b^{200}m_t,\qquad
     M^{-1}|E_\gamma Q_F|\lesssim b^{100}\sqrt{m_t}\,f,\qquad
       f=\|F_*\|/\sqrt M .\quad}                                  \tag{DA9}
\]
符号 \(c_Q,Q_F,J_3,J_4,B(y)\) 用 DF25。以下用 \(\|\cdot\|_p\) 表示 Schatten 范数，\(p=2\) 即 HS，向量仍用欧氏范数，算子范数不带下标。若 \(R<b^{50}\)，F 第 10.2.3 节和 DF31 后的极小极大论证给
\(E_\gamma\|B(g)\|^2\lesssim M\log s\)，因
\(\|B'(g)\|_2^2\lesssim\|L_1 g\|_\infty^2\operatorname{Tr}C\)。
局部条目和 F15 给其余项的粗上端，故 DA9 成立。下文设 \(R\ge b^{50}\)，并取
\[
 \begin{split}
 \sigma&=b^{10}\max(t^{-1},R^{-1}),\qquad \sigma R\ge b^{10},
       \qquad d/\sigma=o(1),\\
 G&=\mathcal B^*\mathcal B+DD^*,\quad Q=(G+\sigma^2)^{-1},
 \quad Z_D=(\Delta+\sigma^2)^{-1}D^*,\qquad \Pi=I-D Z_D,\\
 C_m&=\Pi Q\Pi,\qquad
 Z_m=(D^*\mathcal V+\sigma^2)^{-1}D^*
             =[I+Z_D(\mathcal V-D)]^{-1}Z_D .
 \end{split}                                                       \tag{DA10}
\]
这里不能预设 \(\sigma^2\gg d\)。本节的 \(G\) 包含 \(\mathcal B\)，\(Z_m\) 包含 \(\mathcal V\)。把它们一开始换回中心会带来 \(O(d)\) 的误差。

### 4.1　协方差去掉截面压缩

先在纯高或完整协方差的截面逆上加 \(\sigma^2 I\)，所得记 \(C_a\)。DA8 与 F73 的极小极大计数给
\[
 0\preceq C-C_a\preceq C_0R_\tau,\qquad
 \operatorname{Tr}(C-C_a)\lesssim M\sigma^2 L_s .
\]
这里及本节 \(C\) 也可代表 \(C_{\rm hi}\)。逐根差为
\(\sigma^2/[\lambda(\lambda+\sigma^2)]\)，每个二进频段 \(w\ge\tau\) 根数至多 \(CM(w^4+w^3/R)\)，用 \(\sigma R\ge1\)。在 F32 中这一步的费用至多 \(CM\sigma^2 L_s^4\)。理由是第 2.2 节 DF67 的正张量积计数，对每次剩余两根用 \(C_0 R_\tau\) 放大。局部四次项及 F31 在固定 \(Z_*\) 下只付常数乘迹，见 F15。对于 \(Q_F\)，邻项绝对值之和至多 \(C\|C-C_a\|_1\)，各条目有常数上端，故邻项平方和也受同一上端控制。

记 \(P_s=I-HH^*\) 为截面正交投影，\(C_g\) 为 \(G+\sigma^2\) 压缩到 \(\mathcal S\) 后的逆，补零。\(C_a\to C_g\) 先恢复低边列或去掉低块 \(\tau^2\)，再加 \(DD^*\) 的截面压缩。低块维数及新增秩均 \(O(q)\)，各逆范数至多 \(\sigma^{-2}\)，故迹范数总费 \(O(q/\sigma^2)\lesssim M\sigma^2\)。这时
\[
 C_a,C_g,Q,P_s QP_s,C_m\preceq C_0 R_\sigma .
\]
前三份用 F10 的能量比较、\(d\ll\tau\)、截面压缩的 \(\|D^*P_s\|\le2\tau\) 及逆变分式。后两份按对偶只需验证 \(P_s,\Pi\) 在 \(G_0+\sigma^2\) 的能量范数中有界。\(D^*\) 项直接由点谱，面项用
\(\|B_0D\|\lesssim h/t\)，两种点逆的范数至多 \(t\)，代价 \(\lesssim h\|v\|\le C\sigma\|v\|\)。

令 \(C_p=P_s QP_s\)。按 \(\mathcal S\oplus\operatorname{im}H\) 在 \(G+\sigma^2\) 中作 Schur 补。因 \(DD^*\) 与 \(P_s\) 对易，得
\[
 \begin{split}
 C_p-C_g&=C_g\mathcal B^*(\mathcal B H)
           (H^*QH)(\mathcal B H)^*\mathcal B C_g\succeq0,\\
 \|C_p-C_g\|_1
   &\le \|C_g\mathcal B^*\|_4^2\,\|\mathcal B H\|^2
                        \|H^*QH\|_2\lesssim M L_s d^2 .
 \end{split}                                                       \tag{DA11}
\]
第一因子用 \(C_g\mathcal B^*\mathcal B C_g\preceq C_g\)。F73 与 \(\sigma R\ge1\) 使 \(\operatorname{Tr}R_\sigma^2\lesssim ML_s\)。中间因子
\(\|\mathcal B H\|\le Cd+\|B_0D\|t\lesssim d\)
依赖 DF8。此处把整个非对角块平方了。最终
\(\|\Pi-P_s\|_2^2\lesssim q+M\sigma^4 L_s\)
由 F73 的低段和高段 \(\sigma^4/\lambda^2\) 求和，乘 \(\|Q\|_2\) 得
\(\|C_p-C_m\|_1\lesssim M\sigma^2 L_s\)。从 \(C_a\) 起，F32 的同面二边压缩常数是 \(C L_s\)，因两根都受 \(C_0 R_\sigma\) 支配且 \(\max_j(R_\sigma^2)_{jj}\lesssim L_s\)。故 DA11 及其前后各段在 F32 的总费至多 \(CM(\sigma^2+d^2)L_s^4\)。其余压强系数及 \(Q_F\) 用刚才的迹范数和邻项平方和即可。

### 4.2　点逆沿质量积分

给 F31 补充一种配对。若 \(C'\succeq0\) 且对角有界，按任意两组指标取
\(\mathcal H(X)_{ij}=C'_{\alpha(i),\beta(j)}X_{ij}\)，则
\[
                   \|\mathcal H(X)\|_4\lesssim\|X\|_4 .             \tag{DA12}
\]
令 \(C'_{ab}=\langle v_a,v_b\rangle\)，可先令各 \(\|v_a\|\le1\)。写成
\(\mathcal H(X)=A^*(X\otimes I)B\)，其中 \(Ae_i=e_i\otimes v_{\alpha(i)}\)，\(Be_j=e_j\otimes v_{\beta(j)}\)。这二者为收缩。平方再平方的迹至多
\(\operatorname{Tr}B^*((X^*X)^2\otimes I)B\le\|X\|_4^4\)，用 \(BB^*\preceq I\) 即可。F31 的 \(V'[x]\) 每个指标只读本边的颜色和两端点。先展开成有界个固定邻接方向，再把边、点的限制或复制写成有界稀疏矩阵，DA12 给
\[
 \|E_{C_m}\{\mathcal V'[x]Z\mathcal V'[x]\}\|_4\lesssim \|Z\|_4,
 \qquad \|E_{C_m}\mathcal V''[x,x]\|_4\lesssim M^{1/4}.             \tag{DA13}
\]
局部系数可各自在相应一端作为有界对角因子。这个估计无需 \(C_m\) 每行二范有统一上端。

现在固定 \(C_m\)，沿
\[
 Z(r)=P[P^*D^*\mathcal V P+rI]^{-1}P^*D^*,\qquad
       0\le r\le\sigma^2,\qquad J_r=L_s+1/(R\max(\tau,\sqrt r))
\]
改点逆。对 \(T_r=(P^*(\Delta+r)P)^{-1/2}\)，有
\(\|T_r\|_4^4\lesssim MJ_r\)，由 F73。压缩点阵的逆为 \(T_r(I+E_r)^{-1}T_r\)，\(\|E_r\|\le Ctd=o(1)\)，而 \(\|T_r P^*D^*\|\le1\)。一阶逆微分给
\[
       \|Z(r)\|_4\lesssim(MJ_r)^{1/4},\qquad
       \|\partial_r Z(r)\|_{4/3}\lesssim(MJ_r)^{3/4}.
\]
因此 F31 的改动由 DA13 上控到
\[
          CM\int_0^{\sigma^2}J_r\,dr
                  \lesssim M(\sigma^2 L_s+\sigma/R)
                  \lesssim M\sigma^2 L_s.                        \tag{DA14}
\]
在 \(\sigma^2\) 恢复全部低点列。两份点逆之差的像在
\((D^*\mathcal V+\sigma^2)^{-1}\operatorname{im}P^\perp\)
中，因为两份方程投到 \(P\) 相同。故秩 \(O(q)\)，算子范数 \(O(\sigma^{-1})\)。两端 \(\|\cdot\|_4\lesssim(ML_s)^{1/4}\)，全点阵用同一夹心分解。按 DA13，新费
\(O(q^{3/4}\sigma^{-1}(ML_s)^{1/4})\lesssim M\sigma^2 L_s\)。若把零质量处的 \(J\) 一直保留到积分终点，就未取得此处的短圆精度。


## 5　局部定标的二次变化

### 5.1　有限传播和局部周期盒

取 \(n=\lceil b/\sigma\rceil\)。用 F29 把 DA10 中 \(Q\)、\((\Delta+\sigma^2)^{-1}\) 替换为次数 \(n\) 的多项式，算子误差 \(O(\sigma^{-2} e^{-cb})={\rm negl}\)。\(G\) 为非负局部阵，无须把非自伴点阵直接代进 F29。对 \(Z_m\) 先用 DA10 右式，Neumann 级数截到 \(\lceil b\rceil\) 阶，因 \(d/\sigma=o(1)\)，误差仍为 \({\rm negl}\)。各个核的传播距离至多
\[
             a=C_1\lceil b n\rceil=o(\min(t,R)),
\]
取固定 \(C_1\) 足够大。工作盒维数、各逆范数及有限次数收缩只为多项式，故此类误差可在总收缩中使用。

按 F 第 5.2 节把距壁 \(100a\) 以外的首位置分入边长至多 \(a\) 的小组，按整数取整，每组补到边长 \(80a\) 的周期四盒。首位置按原边或原面取完整颜色组。局部标架下 \(U^0_e=\exp w_e\)，\(|w_e|\le C h\)。为保留小曲率，在周期小盒上取标量帽 \(\eta=1\) 于复制的 \(10a\) 邻域，\(20a\) 外为零，边差 \(\lesssim1/a\)。沿 \(0\le r\le1\) 取
\[
       U^0_e(r)=\exp(r\eta_e w_e),\qquad a_{*,e}(r)=r\eta_e a_{*,e}.
                                                                    \tag{DA15}
\]
\(\eta_e\) 按边起点，局部点规已同时共轭 \(a_*\)。在 \(r=1\) 的复制区，所有多项式核和局部收缩精确相同。再换回周期盒上的带质量逆，只损失 \({\rm negl}\)。小盒外无须使 \(a_*(r)\) 仍满足原图的截面约束，DA10 已没有硬截面。真壁组连同邻层占比 \(O(a/L)\)。当地 DA10 的行列范数至多 \(C/\sigma\) 用于 \(Z_m\)，\(C_m\) 对角有界且 \((C_m^2)_{jj}\lesssim \sigma^{-2}\)。F31–32 每首位置粗付 \(C(1+\sigma^{-2})\)，真壁费用
\[
       (a/L)(1+\sigma^{-2})\lesssim b^2 t^3/L
                            \lesssim b^2 t^{-2}
\]
由 \(t^5\le s^{5/2}\) 足够。\(Q_F\) 在这些面用 Cauchy 付 \(\lesssim\sqrt{a/L}\, f\)。

### 5.2　局部矩阵的微分估计

以下只在一只辅助周期盒，记 \(M_1=(80a)^4,\ N=(M_1 L_s)^{1/4}\)。带点、边下标的
\(\Lambda_p,\Lambda_e\) 是平坦点、边 Laplace 加 \(\sigma^2\) 的逆平方根，平坦边阵每向为一份点阵。\(a\sigma\gtrsim b^2\)，故
\[
 \|\Lambda_j\|\le\sigma^{-1},\quad
 \|\Lambda_j\|_4\lesssim N,\quad
 \max_i(\Lambda_j^2)_{ii}\lesssim1,\quad
 \max_i(\Lambda_j^4)_{ii}\lesssim L_s \qquad(j=p,e)
\]
由 Fourier 求和或 F73。在这一节 \('\) 对 DA15 的 \(r\) 微分，局部的边变量偏导另按 \(\partial_a\) 书写。每个一阶局部矩阵 \(D,\mathcal B,B_0,\mathcal V\) 的变动 \(O(d)\)，一、二阶导的算子范数分别 \(O(d),O(d^2)\)。此外
\[
    \|B_0 D\|+\|(B_0 D)'\|\lesssim d\sigma,\qquad
                      \|(B_0 D)''\|\lesssim d^2 .                 \tag{DA16}
\]
实际复制区在原标架有 \(\|1-U_p^0\|\lesssim h/t+h^2\)。把四边对数的普通旋度抽出，误差 \(O(h^2)\)。乘帽后再添 \(O(h/a)\)，于是沿 \(r\) 的曲率和其一阶导均为 \(O(h/t+h/a+h^2)\lesssim d\sigma\)，二阶导 \(O(h^2)\)。用 F10 首式即 DA16。若只把复制区的邻边突然置一，DA16 在接合处缺少依据。

以下用 DA17 统一表示矩阵族的三项估计
\[
     \|U\|\lesssim1,\qquad
     \|U'\|_4\lesssim d N,\qquad
     \|U''\|_2\lesssim d^2 N^2.                                   \tag{DA17}
\]
两族相乘仍满足 DA17，因中间两导数用 \(4,4\) 配到 \(2\)。有一致有界逆的方阵族取逆也保持。固定的部分等距或有界因子可自由放在两端。由 \(d/\sigma=o(1)\)，
\[
\begin{gathered}
 \mathcal B\Lambda_e,\ D^*\Lambda_e,\ D\Lambda_p,\
 \mathcal V\Lambda_p,\ \sigma\Lambda_e,\ \sigma\Lambda_p,\\
 \Lambda_e(G+\sigma^2)\Lambda_e,\quad
 \Lambda_p(\Delta+\sigma^2)\Lambda_p,\quad
 \Lambda_p(D^*\mathcal V+\sigma^2)\Lambda_p
\end{gathered}
\]
均满足 DA17。首行用局部矩阵的导数上端和
\(\|\Lambda_j\|_2\lesssim N^2\)。末行在平坦处为单位阵，整段距单位阵 \(O(d/\sigma)=o(1)\)，故逆亦满足。记
\[
 R_D=(\Delta+\sigma^2)^{-1},\quad
 Z_D=\Lambda_p U_D,\quad Z_m=\Lambda_p U_V,\quad
 Q=\Lambda_e U_Q\Lambda_e .
\]
由上可取 \(U_D,U_V,U_Q,\Pi=I-D\Lambda_p U_D\) 满足 DA17。于是
\[
 \|Z_m\|_4\lesssim N,\quad \|Z_m'\|_2\lesssim dN^2,\quad
   \|Z_m''\|_{4/3}\lesssim d^2N^3,\qquad
             \sup_j\|\operatorname{row}_j Z_m\|\lesssim1 .           \tag{DA18}
\]

还要表明 \(\Theta=\Lambda_e^{-1}\Pi\Lambda_e\) 满足 DA17。左乘等距阵
\([B_{\rm fl};D_{\rm fl}^*;\sigma I]\Lambda_e\)，三行依次为
\[
 \begin{split}
 &(B_{\rm fl}-B_0)\Pi\Lambda_e+B_0\Lambda_e-(B_0 D) Z_D\Lambda_e,\\
 &(D_{\rm fl}-D)^*\Pi\Lambda_e+\sigma^2 Z_D\Lambda_e,\qquad
             \sigma\Pi\Lambda_e .
 \end{split}
\]
第二行用 \(D^*\Pi=\sigma^2 Z_D\)。对 \(E\Pi\Lambda_e\)，\(E=B_{\rm fl}-B_0\) 或 \((D_{\rm fl}-D)^*\)，把未微分的 \(E\) 和最右 \(\Lambda_e\) 取算子范数，乘积 \(O(d/\sigma)\)。一旦导到 \(E\)，就以 \(E'\) 的 \(O(d)\) 配最右 \(\Lambda_e\) 的 \(4\) 范数。二导都落在 \(E\) 时取最右的 \(2\) 范数。同理 \(\sigma^2 Z_D\Lambda_e\) 用 \(Z_D=\Lambda_pU_D\) 即可。最后一项 \((B_0D)\Lambda_p U_D\Lambda_e\) 在零导和一导时用 DA16 吃掉一个 \(\sigma^{-1}\)，二导都在 \(B_0D\) 时用两份 \(4\) 范数。故 \(\Theta\) 满足 DA17。由此
\[
        C_m=\Lambda_e U\Lambda_e,\qquad U=\Theta U_Q\Theta^*
                       \text{ 满足 DA17},\qquad U\succeq0 .        \tag{DA19}
\]
结论并未使用 \(\Lambda_e^{-1}D'\) 的额外梯度上端。

### 5.3　用同一共轭消去一阶

写 \(C'=C_m'=\Lambda_e U'\Lambda_e\)，令
\(K=\Lambda_e(U')^2\Lambda_e\)。则
\[
 \operatorname{Tr}K\lesssim d^2 N^4,\qquad
 \|C_m''\|_1\lesssim d^2 N^4,\qquad
          |C'_{jk}|\lesssim\sqrt{K_{jj}}.                         \tag{DA20}
\]
第一式配 \(4,4,4,4\)，第二式配 \(4,2,4\)，第三式用 \(\|\Lambda_e e_k\|\lesssim1\)。第三式特别允许对 \(k\) 先取上确界。局部的 \(S^{(j)},\partial_a^j\mathcal V,\partial_a^j\log\det W\) 沿路径的零、一、二导均为有界邻接张量，系数分别 \(O(1),O(d),O(d^2)\)。对任一指定首位置组，证明其对 \(M c_Q\) 的贡献沿 \(r\) 的二阶导绝对值
\[
                        \lesssim M_1 d^2 L_s^3 .                  \tag{DA21}
\]
这里的组按核的**第一**位置限制，求和的其余根保持原样。

* 局部四次、\(\log\det W\) 的二次项直接用 DA20。若两次各导一根协方差，对邻项乘积用 \(K_{jj}\) 的和。仅一根协方差有一导而局部系数也有一导时用 \(\sum_j\sqrt{K_{jj}}\le\sqrt{12 M_1\operatorname{Tr}K}\)。
* F31 的一迹项同理，\(Z_m''\) 另与 \(O(M_1^{1/4})\) 的 \(4\) 范数相配。二迹因子项中，两导在同一 \(Z_m\) 时由 DA13、DA18 给 \(O(d^2 N^4)\)。两份 \(Z_m'\) 用 HS 配对，\(C_m\) 条目有界。若一次导在 \(C_m\)，一次在 \(Z_m\)，典型和为
\[
    \sum_{\alpha,\beta}\sum_{j\sim\alpha,\ k\sim\beta}
        |C'_{\alpha\beta}(Z_m)_{j\beta}(Z_m')_{k\alpha}|
          \lesssim (\operatorname{Tr}K)^{1/2}\|Z_m'\|_2 .
\]
先在 \(\alpha\) 上固定首边，用 DA20 和 \(Z_m\) 行界，再对 \(\alpha\) 作 Cauchy。另一种次序交换两边。若两导同在协方差，固定 \(Z_m\) 时边二次型范数由 DA18 行界及 F15 控制，包括插在迹里的首位置投影。故只用 \(\|C_m''\|_1\)。含局部系数导数的项用同一行界及 HS 配对。
* F32 的一端张量允许乘首面组指标。记二端为 \(T,\widetilde T\)，后者符号只标记另一端，二者是有界局部三阶张量。对任一正阵 \(E\)，以 \(R_f=\Lambda_e^2\) 记平坦带质量逆，有
\[
       \langle T,(E\otimes R_f\otimes R_f)T\rangle
                      \lesssim L_s\operatorname{Tr}E .
\]
这是 F32 同面二边压缩与两端张量的稀疏性。若两导落在同一根，按 \(\|C_m''\|_1\) 和另两根的压缩即可。若各导一根，在两端先各取出 \(\Lambda_e^{\otimes3}\)，把两根的 \(U'\) 分到不同端，第三根的 \(U\) 用算子范数。用 Cauchy，两侧平方正好各有一根 \(K\) 与两根 \(R_f\)。因此只付 \(CL_s\operatorname{Tr}K\)。若另一导落在张量，改为一侧取 \(K\)，另一侧取 \(R_f\) 并带 \(O(d)\) 的局部系数。这些界无需假定协方差变化可交换，也不会出现两份 \(\|C_m'\|_2\) 的红外损失。

这证明 DA21。逐组的标量收缩在全体边同时作常值色共轭时不变，包括截取的每一个首位置。平坦点的导数是对全体 \(w_e,a_{*,e}\) 的线性泛函。对所有全局共轭取平均，每个虚四元数均值为零，故该导数精确为零。由 Taylor 公式，每组的系数差至多 DA21 右端。这里不需要 \(r\mapsto-r\) 的精确偶性。

\(Q_F\) 的邻项比较另用一导。沿 DA15 集成 DA20，邻项变化平方和至多 \(C M_1 d^2 L_s\)。局部二阶张量变化 \(O(d)\)。平坦的 \(E F''[x,x]\) 为实四元数，而局部标架里 \(F_*\perp Q_1+Q_2=2+O(d)\)，故与其配对多一份 \(d\)。把全部组的 \(M_1\) 相加至多 \(C M\)，再在原面上 Cauchy 即可。

### 5.4　同一个平坦常数

平坦的有限传播收缩在任意周期 \(>60a\) 的平坦四维周期盒相同。取边长 \(N_0=\lceil\min(t,R)\rceil\)，有 \(a=o(N_0)\)，全平坦时取 \(\tau_f=1/N_0\)、去掉常点与常边。DA10–14 可在此盒重做，\(\sigma\asymp b^{10}/N_0\)，\(q=O(1)\)，得到与 F67 的 \(c_{N_0}\) 差至多 \(C\sigma^2 L_s^4\)。由 F67，\(|c_{N_0}-c_{\rm vac}|\lesssim (1+\log N_0)^{130} N_0^{-2}\)。这一步只用平坦结果。合并第 4 节、DA21、真壁与 \(d^2=\epsilon^2 b^{84}\lesssim b^{84}m_t\)，即 DA9。上述 \(200,100\) 只为给下一节吸收留足余量。


## 6　熵余项再保留一阶

先为 F17 截后的纯高条件律证明，稍后也用于 DF19 带噪声的真实条件律。统一用 \(a=a_*+\epsilon L_1Y\)，\(E_cY=0\)，\(x=L_1y\)，支撑上 \(\|x\|_\infty\le2 b^{42}\)。令
\[
 J_5(y)=\tfrac16(\log w)^{(3)}[x^3]
           -\tfrac1{120}S_Q^{(5)}[x^5],\qquad
 J_5^o(y)=J_5(y)-\tfrac13\operatorname{Tr} B'(y)^3 .
\]
\(B(y)\) 为 DF25 的中心化二次向量。所有系数在固定的 \(a_*\) 计算。\(J_5,J_5^o\) 都是奇多项式。Gram 二次项和低读数核的二次项合成 \(\|y\|^2/2\)，纯高时不含读数。剥去读数、外壁、源和截面选择项中尚未处理的项后，对数密度的变量部分为
\[
 -\|y\|^2/2+\ell\cdot y-Q_F-\epsilon P_3
                  +\epsilon^2 J_4+\epsilon^3 J_5+\mathcal R .
                                                                    \tag{DA22}
\]
未知线性项保留。对 \(\|L_1 y\|_\infty,\|L_1 v\|_\infty\le3 b^{42}\) 且线段在图内，
\[
 \begin{split}
 |\mathcal R|+|d\mathcal R[v]|&\lesssim M b^{260}\epsilon^4 J,\\
 |d J_5[v]|+|d J_5^o[v]|&\lesssim b^{170}J\sqrt M\,\|L_1 v\| .
 \end{split}                                                       \tag{DA23}
\]
第二行在同一 \(y\) 域允许任意 \(v\)。第一行对 \(S_Q\) 用六阶导，对 \(\log w\) 用四阶导。F15 的行界与 \(\|Z_a\|_4^4\lesssim MJ\) 适用于全线段，四因子取四个 \(4\) 范数，较少因子按维数补齐。沿 \(v\) 的导数直接对一导式作 Taylor 展开，不求五阶体积导。第二行中含 \(V'[L_1v]Z_*\) 或同类局部因子的 HS 范数由行界给，剩下至多两个 \(4\) 范数。DF27 的极小极大论证也给
\(\|B'(y)\|_4^4\lesssim MJ\|L_1y\|_\infty^4\)，
\(\|B'(v)\|_2\lesssim\sqrt J\,\|L_1v\|\)，故三次迹有同样的导数上端。所有奇式都是在固定条件下对 \(y\) 而言。

### 6.1　反向高斯试点

记 \([X]_2^2=E_c\|X\|^2/M\)，这里方括号表示均方而非取整。\(g\) 为相应维数的独立标准高斯基准，\(z=B(g)\)，\(g'=g-\epsilon z\)。沿用 DF27–29、68 的高斯配对。在本节的两种协方差下只需
\[
 \begin{split}
 [z]_2&\lesssim\sqrt{L_s},\quad
 [L_1 z]_2\lesssim J,\qquad
 [B'(g)z]_2+[\nabla J_4(g)]_2\lesssim J^{3/2},\\
 [B'(z)z]_2&\lesssim t J^2,\quad
 |E_\gamma P_3(z)|\lesssim M J^3,\qquad
 [\nabla J_4(g)]_2\lesssim\sqrt J .
 \end{split}                                                       \tag{DA24}
\]
为核对适用条件，DF27 的 \(A\preceq C_0 J L_1^*L_1\) 及 \(\operatorname{Tr}A^2\lesssim MJ^3\) 只用 DA8、F12、F16。第四矩计算中将 \(C=R_\tau^{1/2}U R_\tau^{1/2}\)，\(\|U\|\lesssim1\)，对实对角 \(D\) 有
\[
 |\operatorname{Tr}(DC^2)|\lesssim
      (\operatorname{Tr}D^2 R_\tau^2)^{1/2}\sqrt{MJ}
                 \lesssim\sqrt M J\|D\|_2 .
\]
故 \(\sum_j((C^2)_{jj})^2\lesssim MJ^2\)，由中心二次高斯式的四次矩上端 \(15\) 倍方差平方得
\(\sum_j E|(L_1z)_j|^4\lesssim M J^4\)。两条局部腿相乘后左乘 \(L_1^*\) 得 \(t J^2\)。六次配对按 DF68 的两张四指标张量作 Cauchy。\(J_4\) 梯度的较小上端在高斯点只用 \(\operatorname{Tr}C^2\)，局部三次梯度先拆出线性 Wick 分量，其余用两条协方差的上确界和另两条的 HS 范数。以上没有 \(t\le s^{3/8}\) 限制。还可同时要求
\[
 \|L_1g\|_\infty\le L_s/5,\qquad
 \|L_1 z\|_\infty\le C t b^3
\]
而只去掉 \({\rm negl}\) 的高斯概率。第二项用 DF29 中每行方差 \(O(t^2 L_s)\) 和中心二次式指数尾。所有相关多项式在此例外上的积分也为 \({\rm negl}\)，耦合时 \(Y\) 支撑半径由图的边界及 \(\|L_1^+\|\lesssim1\) 给固定多项式上端。

置 \(\mathcal T(y)=y+\epsilon B(y)\)，\(D'=D_{\rm KL}(\mathcal T_\# P_Y\Vert\gamma)\)。在 \(\|L_1y\|_\infty\le3 b^{42}\) 的凸域上，\(\|\epsilon B'(y)\|\lesssim\epsilon t b^{42}=o(1)\)。换元公式保留三次迹，得
\[
 -D_{\rm KL}(P_Y\Vert\gamma)-\epsilon E_c P_3
 =-D'+\tfrac{\epsilon^2}2 E_c J_3
      -\tfrac{\epsilon^3}3 E_c\operatorname{Tr}B'(Y)^3
                 +O(M b^{170}\epsilon^4 J).                      \tag{DA25}
\]
\(\operatorname{Tr}B'\)、\(y^*B-P_3\) 的均值均为零。四阶余项用 DA23 前的 \(4\) 范数，不含 \(t^4\)。

用 F22 后的一维分位耦合令
\(E_c\|\mathcal T(Y)-g\|^2\le2D'\)，此时 \(g\) 是与 \(Y\) 耦合的标准高斯。记
\[
 \delta_0=\sqrt{D'/M},\qquad
 \rho=\delta_0+\epsilon^2J^{3/2},\qquad
 \Delta_y=Y-g',\quad v=Y-g .
\]
\(\mathcal T(g')-g=-\epsilon^2 B'(g)z+\epsilon^3 B'(z)z/2\)，由 DA24、\(\epsilon t\sqrt J=o(1)\) 与逆映射 Lipschitz 上端二，得
\[
 \begin{split}
 [\Delta_y]_2&\lesssim \rho,\qquad
 [L_1v]_2\lesssim t\delta_0+\epsilon J,\\
 [B(Y)-z]_2&\lesssim b^{42}t\rho+\epsilon J^{3/2},\\
 M^{-1}|E_c J_5(Y)|+M^{-1}|E_c J_5^o(Y)|
        &\lesssim b^{170}J(t\delta_0+\epsilon J).
 \end{split}                                                       \tag{DA26}
\]
若支撑高斯例外产生 \({\rm negl}\)，吸入 \(\epsilon^2J^{3/2}\)。末行是对整高斯先用奇偶性，再沿线段用 DA23 的第二行。这里只用固定系数的多项式，线段不必在原代表的条件支撑中。

### 6.2　吸收相对熵和曲率

对 \(P=J_4,J_3,\|B\|^2\)，有
\[
\begin{split}
 M^{-1}|E_cP(Y)-E_\gamma P(g)|
     &\lesssim b^{90}
       (J^{3/2}\rho+J t^2\rho^2+\epsilon^2J^3),\\
 M^{-1}|E_cQ_F(Y)|
     &\lesssim f\{b^{100}\sqrt{m_t}
                   +b^{42}(t\delta_0+\epsilon J)\}.
\end{split}                                                        \tag{DA27}
\]
第二式用 DA9 和局部差。第一式复用 DF70 的代数，明确两处消项。一次项 \(\nabla P(g)\cdot(-\epsilon z)\) 为奇，余下 \(\Delta_y\) 用 DA24 和 \(\operatorname{Tr}A^2\)。\(J_4\) 在边坐标的 Hessian 上端 \(C b^{84}\)，\(\|B'\|_2^2\) 的二次型上端 \(CJ L_1^* L_1\)。对 \(\|B\|^2\) 写成 DF32 后三项。中间的 \(v^*B'(z)v\) 含两份 \(\Delta_y\) 时用 \(Ct^2 b^3[\Delta_y]_2^2\)，混合项用 \(C\epsilon t J^2\rho\)，两份 \(z\) 时按 DA24 最后的六次配对。末尾平方用 DA26。这样所有显式幂都在 \(b^{90}\) 内。

DA27 第一式乘 \(\epsilon^2\)，第二式不乘，DA26 末行乘 \(\epsilon^3\)。在每个条件下总误差可由
\[
       \tfrac12 D'/M+\tfrac18\epsilon^{-2}f^2+
                     C b^{500}(\epsilon^4 J^3+\epsilon^2 m_t)      \tag{DA28}
\]
上控。具体地，对 \(f\) 先配平方，二次 \(\delta_0\) 项系数至多 \(C b^{90}\epsilon^2t^2J=o(1)\)。余下线性项分别付 \(C b^{180}\epsilon^4J^3\)、\(C b^{340}\epsilon^6 J^2t^2\)，后者也在上端内。对数密度及换元的四阶余项由 DA23、25 吸收。至此高坐标的压强损失已没有单独的 \(s^{-3/2}\) 项。

**平坦下端。** 用 F 第 4.3 节的 \(g'\) 试点，在上述高概率事件上换元并用 Jensen。平坦基准的 \(a_*=0\)，\(F_*=0\)，\(\|L_1g'\|_\infty<L_s/2\)。半径可缩小固定比例以落在 F9 的 \(\epsilon\log s\) 内。线性项均值为零，\(\log\det(I-\epsilon B'(g))\) 线性和三次项为奇，余项由 DA23 的 \(4\) 范数估计。展开 \(P_3(g')\)，二阶项为奇，三阶乘外部 \(\epsilon\) 后用 DA24 的 \(\epsilon^4|E P_3(z)|\)。\(J_4\) 用 DA27 的试点证明，\(J_5\) 按 DA26。二次系数恰为
\[
 E_\gamma\{\nabla P_3(g)\cdot z-\tfrac12\|z\|^2
              -\tfrac12\|B'(g)\|_2^2+J_4(g)\}
                = E_\gamma(J_3/2+J_4).
\]
最后补低坐标 \(s^{-40}\) 球如 F9，付 \(O(q\log s)\)。截掉例外高斯的费用按完整高斯下的多项式矩估计。这证明与上端同精度的平坦下端，含指定常值时间缝元。

## 7　筛选所需的单盒界

先在已具备标架的工作盒上，用 F17 的**无源**纯高条件律，后续图把它截在距均值逐边 \(\epsilon b/4\) 的区域，\(a_*\) 取截后均值。F17 的整个开凸切片强对数凹只需 F15–16 的 \(td=o(1)\)。截前后均值差和相对积分损失为 \({\rm negl}\)，筛选中偏差分支仍用整个切片。固定图和低坐标，含 F9 的 Haar 常数时，无源上端为
\[
 MP_R^0-cs\|F_*\|^2+
 C q\log s+
 CM\left(\frac{t^2+\log s}{L}
               + b^{1000}(\epsilon^4 J^3+\epsilon^2m_t)\right).   \tag{DA29}
\]
这里热圆完整保留。由第 3.2 节、DA9、DA22–28 及 F35 的零角粗式得到。先用真实截后律写熵公式，不要求低坐标有任何近似分布。由
\((M-E)\log(2\pi^2)+(\dim T_1)\log(2\pi/s)/2-3M\int_\xi\omega=Mp_0+O(q\log s)\)
得到归一常数。图数、低坐标体积及截面重数的上端另付 \(Cq\log s\)。平坦下端去掉曲率项、其余误差改负即可。四开轴时去掉热项，同一证明用无绕行的 F35 截断回路。若一只时间圆用于空间补区或时间改为 \(T'\)，上式中 \(R\) 换成该圆的实际长度。

含源且时间完整时采用 F35 的有角上端。图内任一场与本图的 \(a_*\) 在同一列上角差至多 \(C R d\)。这是乘积测地距离和 \(\phi\) 为到单位元距离的结果，极点也成立。合并 \(H_R(\phi)\) 和源并逐列取最大，故 DA29 的 \(P_R^0\) 换成 \(P_R^F\)，只需再付
\[
       C_B M\{d/R^3+\epsilon^2 R^{-4}L_s^2\}.                      \tag{DA30}
\]
后项是 F35 的线性曲率配方，保留负作用的一部分。分母按最大角的平坦下端，用 \(d\) 上控其 \(\epsilon\log s\) 半径。这里没有把带源切片当成强对数凹。

**初始图。** \(t=t_0\) 只调用 F 第 10.2.3 节的粗界，DA29 中的 \(b^{1000}(\epsilon^4 J^3+\epsilon^2 m_t)\) 换为 \(b^{30}\epsilon^2\)，DA30 的 \(d\) 换成 \(d_0'\)。确实 \(t_0\le s^{0.24}\)，故 \((d_0')^2=o(\epsilon b^5)\)、\(\epsilon b^5 d_0't_0^3=o(1)\)，\((d_0')^2J+(d_0')^4t_0^4=O(1)\)，\(J+(d_0')^2t_0^4=o(s/L_s)\)，均由最坏 \(J\lesssim t_0+\log s\) 直接得出。初始图仍用面限下的真实中心，完整保留 \(H_R(0)/R\) 或给定角，恢复 \(c_{\rm vac}/s\) 在上述粗界内。若时间缩短，粗图只用于 \(D\le R/2\) 的开提升。


## 8　任意周期的压强和真实标架

先证保留明确对数成本的估计
\[
                |p_R[F_{\rm src}]-P_R^F|
                     \le C_B L_s/v_R(u(R,i)).                    \tag{DA31}
\]
无源可用 \(i=0\)。这里 \(v_R(u)\) 内已含 DA4 的对数缩短。DF6 的补区论证需要在右边保留这一形式。

### 8.1　先取空间整除

只在本小节令 \(2\le R\le2L\)，时间完整保留，空间三轴为 \(2D(u)=64u\) 的倍数，且每轴至少 \(L\)。按 F 的闭块分级，当前新长度 \(t'\)，上一长度 \(t\)，\(D=32t'\)，\(b\le t'/t\le b^3\)。在 \(t'\le R\) 要求精度 \(h\) 的提升开盒标架，在 \(t'>R\) 要求 F51 的整圆标架。首次失败事件 \(\mathcal A_j\) 要求当前失败而 F 第 7 节的上一层条件 \(\mathcal E_j\) 成立。\(D>R/2\) 时 \(\mathcal E_j\) 在整时间圆及所有起点检查。第一层检查原面限。F41 的有源原面上端沿空间转移仍成立，源为点片的正乘子。

沿空间按 F 第 7.3 节作反射棋盘，得单块概率至多相同时刻全铺概率的 \(1/(V/D^3)\) 次方。时间分两种。

* \(D\le R/2\)。先按 \(\exp(2BV/R^3)\) 去全部源，每空间块费用 \(O_B((D/R)^3)\)，再用第 2.1 节的时间比较。此时 \(mD=T'\in[R/2,R]\)，上、下端均用**上一长度** \(t\)，两只圆的平坦压强主项只差 \(O(R^{-4})\)，乘 \(D^4\) 有界。\(t\ll T'\)，整铺只读 \(D\) 内的提升。
* \(D>R/2\)。不改时间，\(T'=R\)，\(m=1\)。两端均保留源，按 DA29–30 及平坦下端使用同一个 \(P_R^F\)。即使上一长度 \(t\le R\)，有角估计读的也是 \(a_*\) 在原圆上的整列角。

全铺分子切成开空间大盒，段长取 \(D\) 的倍数，保留相间且内部完整的闭块，在每只大盒可保留 \(\asymp M/v_R(D)\) 块。丢掉切口不完整块只丢掉其偏差收费，整铺已经给出的上一层条件仍可用。跨共面合并标架按 F 第 7.1 节。整圆两侧的 \(g_i(R,x)=H_i g_i(0,x)\) 使相对变换 \(j=g_1g_2^{-1}\) 满足 \(j(R,x)=H_1j(0,x)H_2^{-1}\)，沿法向常延拓后仍给一份接缝。下端切同样的空间盒，保留时间的真实长度。

核对每个保留块的成本。\(v_R(D)/v_R(t)\lesssim b^{12}\)，故图数、低维体积、截面与截断对数总成本至多 \(C b^{12}L_s\)。空间开壁及真壁费用至多 \(C v_R(D)(s+t^2+\log s)/L=O(1)\)。后续图 DA29–30 的其余成本至多 \(C_B b^{1012}v_R(t)e_t=o(1)\)，用 DA6。初始图 \(v_R(D)b^{30}\epsilon^2\lesssim b^{42}s^{-0.04}\)。若初始阶段保留源，另有
\[
     v_R(D)d_0'/R^3\lesssim b^{23}\epsilon t_0^4/R^2
                    \lesssim b^{23-4K_0}.
\]
即使 \(t_0<R\) 也可用 \(v_R(D)\le R D^3\)。DA30 第二项此时用 \(D/R\lesssim b^3t_0/R\) 及 \(t_0^4\le R^2/\epsilon\)，仍为 \(o(1)\)。所有成本合计 \(O_B(b^{14})\)。

**确定性小曲率。** 设某保留块上不同原面满足
\(\sum |F_{*,p}|^2\le\epsilon^2 b^{38}\)。提升情形 \(D\le32R\)，重数有常数上端。用 F 第 11.2 节的二分开盒论证，起始盒宽至多 \(s^{0.24}\)，故 \(b^{26}s^{0.36}\epsilon=o(1)\)。每次合并后在父盒重作散度规，只需 \(b^{26} D\epsilon=o(1)\)，由 \(D\le32u\) 足够。若 \(t'>R\)，用 F 第 13.1 节的整圆二分。先在空间宽 \([R,2R]\) 的基盒乘开提升 \([0,R]\) 取上述标架。若端点比 \(H_x=g(R,x)g(0,x)^{-1}\)，相邻点差 \(O(f_0)\)，其中 \(f_0\lesssim\epsilon b^{19}\) 为本块曲率二范。插入
\(\exp((j/R)\log(H_*H_x^{-1}))\) 使端点比一致，空间和时间边增量均 \(O(f_0)\)。此后沿空间合并回父盒，在同一平坦接缝处重作 F8。平坦 Hodge 谱在 \(4c^2/D^2\) 以下的低边向量仅为空间常值时间链，每支扭相至多一根，因为 \(D\ge R\)，\(c\) 取小固定数。相应低投影在最大范数有固定上端，低链单独的面差为零。用 F 第 10.2.2 节的高模逆对角与
\[
 \|a_{\rm hi}\|_\infty+D^{-1}\|a_{\rm hi}\|
        \lesssim f_0+\|a\|_\infty\|a_{\rm hi}\|
\]
吸收。故各层重获同一固定倍 \(f_0\) 的标架，无需依赖 F53 的粗起点，也没有重复时间副本。上述复核说明确定性步骤在 DA4 仍成立。

再用 F38–39 的二选一。若至少一半保留块曲率超过阈值，DA29 的负项因面不交给每块 \(c b^{38}\)。否则至少一半块各有一个带号边坐标偏离本无源高坐标均值至少 \(c\epsilon b^{19}\)。相间块距离 \(\gtrsim D\)，F17 和 F38 后的指数逆界给同一成本。这里用未截的 F17，\(D/t\ge32b\)，故 \(O(t^2e^{-cD/t})\) 乘单盒任一多项式仍趋零，符号与位置取并只需每块 \(O(\log s)\)。带源已在全图上用角变化作上界，偏差仍用无源核。在每个盒固定本图、低坐标之后独立采用上述二选一即可。收回时间和空间次方根，每块首次失败概率至多 \(e^{-c b^{38}}\)。F41 起始坏面及第 3.1 节的递推给单盒标架失败概率 \(\le e^{-c' b^{10}}\)。

按 F 第 8 节的坏盒体积比例作 Markov，在至少一半积分上失败体积比至多 \(e^{-c'' b^{10}}\)，上端删壁，坏盒付全 Haar 与源上确界，名单至多 \(2^{V/L^3}\)。因 \(|P_R^F|\lesssim_B L_s\)，额外成本每点 \(O_B(e^{-c''b^{10}}L_s+L^{-3})\)。好盒取 \(t=u\) 的 DA29–30，合并平坦下端及 DA6 得 DA31。

### 8.2　解除整除和放长时间

将各空间边向下取整到 \(64u\) 的倍数，余下公共盒各轴至少 \(L\)。上端删去余条及接缝上的面，把公共开盒补成周期，下端在原尺寸直接用平坦积分。每点上端的额外费用只有
\[
                   C_B\{s/L+(u/L)L_s\}=O_B(s^{-2}).              \tag{DA32}
\]
确实丢掉的余条全 Haar 积分至多一，源另付该体积的 \(B/R^4\) 上端。公共盒补周期只在三张切口附近付每面 \(2s\)。体积归一用 \(|p_R[F_{\rm src}]|\lesssim_B L_s\)，由上界和每边限在 \(c\epsilon\) 球的下界直接得出。若把整个余条逐面按 \(2s\) 收费，会产生过大的 \(s u/L\)。

取 \(r=2\lceil\sqrt s\rceil\) 及 \(2r\)。无源正谱给
\[
           2p_{2r}-p_r\le p_\infty\le p_{2r},
          \qquad p_\infty\le p_R\le p_{2r}\quad(R\ge 2r).
\]
故真空及所有 \(R>2L\) 的无源压强都在 \(P_*+O(L_s b^{4K_0}\epsilon^4)\) 内。源在 \(R>2L\) 再多 \(B/R^4\)，主项差也为 \(O_B(R^{-4})\)。这给所有时长的 DA31。结合 DA6，DA1–2 的压强部分已证，未用 DF 的力差结论。

### 8.3　取回任意原格的单盒事件

现在回到未作整除的真实原积分，对任意给定工作盒证明同一标架事件。用第 2.1 节的原空间倍增。空间反射后保留的长方体和有界个补区的每边 \(\gtrsim L\)，允许大盒宽在 \([L/8,3L]\) 内。若 \(D\le R/2\)，付回源后在原空间先用 DF6。再开空间壁，分母按 \(T'/R\) 次幂，费用 \(O(s|B|T'/L)\)，这里 \(|B|\) 指反射后长方体的空间点数。补区各轴可复制固定次再封周期，压强差至多 DA31 的误差加 \(O(s/L)\)。注意
\[
 v_{T'}(u(T',0))\gtrsim v_R(u(R,0)),\qquad
 D^4\lesssim v_R(u(R,i))\le v_R(u(R,0)).
\]
第一式由 \(T'\ge R/2\)，第二式用 \(D\le R/2,\ D\le32u(R,i)\)。故补区时间缩短的总成本除以保留块数至多
\[
       C D^4\{R^{-4}+ L_s/v_R(u(R,0))+s/L\}\lesssim L_s .
\]
这里必须保留 DA31 的 \(v_R\) 版本。用任意大对数幂的 DA1 作此步会丢掉筛选余量。\(D>R/2\) 不缩时，补区完全约去。

若 \(T'\ge2L\)，分子时间也开成大盒，切口取 \(D\) 的倍数，舍去两侧不完整的收费块，仍保留 \(\asymp M/D^4\) 块。上端用 DA29 四开轴的 \(P_*\)，分母可按 DA31，因 \(P_R^0\ge P_*\)，只多上述同阶成本。若 \(T'<2L\) 则保留整时间圆。\(D>R/2\) 时一定 \(R<2L\)，同圆的有角项仍照第 8.1 节相消。故每块筛选费依旧 \(O_B(b^{14})\)，反射后取根及递推证明任意空间、任意时间、含源或无源的**指定单盒**失败概率为 \({\rm negl}\)。没有对任意大的整格取并。


## 9　真实条件律和第一遍分部

### 9.1　选择代表及带噪声读数

每只工作盒取 DA4 的 \(t=u\)。以下写 \(e=e_R^{\,i}\)，所有 \(\lesssim_b\) 在末级只需固定对数幂。由 DA6，
\[
 \frac qM+\frac sL+\epsilon^4J^3+\epsilon^2 m_u
       +i\epsilon/R^3\lesssim_b e,\qquad
 \epsilon u\sqrt J=o(1),\qquad u^2\sqrt e\lesssim\sqrt J.            \tag{DA33}
\]
在真实原场上用 DF9–20。为明确求导时的测度，记 \(\nu=2\pi^2\)。每图取光滑 \(0\le\chi\le1\)，在 \(\|a\|_\infty\le d/6\) 为一，\(\|a\|_\infty\ge3d/4\) 为零，方向导数上端 \(C\|v\|_\infty/d\)。可用 DF9 前的高偶数范数。取 \(k_0=\lceil C_0 q\log s\rceil\)，
\[
 I=\nu^M\sum_j\int dg\ \delta_0(H^*a_j(g,U))|\det N_{a_j}|
                 \chi(a_j)^{k_0},\qquad \lambda=e^{-C_1q\log s}.
\]
F9 的内区小球给合格场 \(I\ge e^{-Cq\log s}\)。DF11 的同组点规网格、实际点指数导数的低维 Schur 补给去截断原始重数 \(I_{\rm raw}\le e^{Cq\log s}\)，只用 DA7、\(ud=o(1)\)、\(M\lesssim s^{12}\)。取 \(C_1\) 充分大，原场乘 \(I/(I+\lambda)\) 后总质量损失 \({\rm negl}\)。第 2.1 节的核算和
\((I_{\rm raw}/\lambda)^{1/k_0}\lesssim1\)
给 DF12、15。具体说，沿各图任意依赖额外读数的方向 \(\delta a\) 满足 \(\|\delta a\|_\infty\lesssim_b\epsilon\)，按选中代表的**总律**
\[
       \mathbb E |d\log(\chi^{k_0})[\delta a]|
          +\mathbb E |d\log(I+\lambda)[\delta a]|
                       \lesssim_b q.                              \tag{DA34}
\]
第二项按原群速度 \(W(a)\delta a\) 读，第一项在零点直接导权。这里是逐原场对图和规变共同作 Hölder 后再积分，额外读数可先用方向最大范数取上端。

由 DF10，选中代表的截面密度在图内含 \(\nu^{M-E} w\)。盒内原场边缘的额外因子记 \(r_{\rm ext}\)，用纯外部权归一。时间完整时，盒内源单列在密度中，其余仅有跨壁作用。时间开段时把所有触及本盒的时间列源归入 \(r_{\rm ext}\)，这样的列至多 \(C M/L\)。任一盒内点规延拓到全场后对外边换元，故 \(r_{\rm ext}\) 规不变。两种情形统一有
\[
 \begin{split}
 |\log r_{\rm ext}|&\le C_B M(s/L+i/(LR^3)),\\
 |d\log r_{\rm ext}[\delta a]|+|d\Psi_{\rm in}[\delta a]|
     &\le C_B M(s/L+i/R^3)\|\delta a\|_\infty .
 \end{split}                                                       \tag{DA35}
\]
其中 \(\Psi_{\rm in}\) 仅在时间完整时非零。Lipschitz 源可先在角上偶延拓并周期光滑化，端点的偶性使它为群上的光滑类函数。所有估计只用源上界与 Lipschitz 常数，最终在每份固定有限格取一致逼近极限。

再作一次独立低列读数
\(z_2=T_2^*a+\epsilon u G_2\)，\(G_2\) 为标准高斯。固定图和读数后，条件密度在**完整截面**上正比于
\[
 e^{-sS_Q(a)+\Psi_{\rm in}}w(a)
 \frac{r_{\rm ext}(U(a))\chi(a)^{k_0}}{I(U(a))+\lambda}
                  \exp[-\|T_2^*a-z_2\|^2/(2\epsilon^2u^2)] .
                                                                    \tag{DA36}
\]
设 \(a_*=E_c a\)。图与读数的混合熵至多 \(C q\log s\)，因为图数及读数各坐标二次矩有 DF20 的上端。又
\(\mathbb E\|T_2^*(a-a_*)\|^2/(\epsilon^2u^2)\le C q\)，由取 \(z_2\) 作估计量。此时 \(L_1\) 为完整 DA8 的拉回。式 DA22 要另加
\(\log(r_{\rm ext}\chi^{k_0}/(I+\lambda))+\Psi_{\rm in}\)。

### 9.2　熵与径向公式

由第 7 节平坦下端、DA35 与单盒失败概率，工作盒代表总积分的对数至少为
\(M P^Q-O_b(Me)\)，其中 \(P^Q=P_R^F\) 于完整时间，四开轴为 \(P_*\)。上端逐条件用 DA22–28，读数的常数项为非正，线性项因 \(E_cY=0\) 消失，二次项已计入完整 Gram。其余因子中 \(\log\chi\le0\)，\(-\log(I+\lambda)\le C_1q\log s\)，外壁用 DA35，角源按 DA30 与 F35 合并。在四开轴时用无绕行式。DF20 的熵恒等式把这些条件上端加回，得
\[
         \mathbb E\{D'/M+\epsilon^{-2}f^2\}\lesssim_b e.           \tag{DA37}
\]
这一往返不要求 DA36 强对数凹，也不对 \(a_*,L_1\) 求导。

以下方括号均方包含图和读数。逐条件使用 DA24–27 后再平均，有
\[
 \begin{split}
 [L_1(Y-g)]_2&\lesssim_b u\sqrt e+\epsilon J,\qquad
 [B(Y)-z]_2\lesssim_b u\sqrt e+\epsilon J^{3/2},\\
 \epsilon^2[B(Y)-z]_2^2&\lesssim_b e,\\
 \frac{\epsilon^2}M\mathbb E|E_c P(Y)-E_\gamma P(g)|
       +\frac{\epsilon^3}M\mathbb E|E_c J_5(Y)|&\lesssim_b e
               \quad(P=J_3,J_4,\|B\|^2).
 \end{split}                                                       \tag{DA38}
\]
第二行用 \(\epsilon^2u^2\lesssim1\) 及 DA33。\(E_c z=0\)，故在 \(\|B\|^2\) 的比较中也可改用 \(\widehat B=B-E_cB\)。

在每个固定条件下沿 \(v_0=y\) 作分部，支撑在图内，零点按微分权处理。DA34–35 给总平均的外加项费用 \(O_b(Me)\)。对原作用另写 Taylor 展开，Gram 项扣掉读数的 \(\tau^2\|T_2^*L_1Y\|^2/2\)，其总费用 \(O(q)\)。径向公式中 \(Q_F\) 精确消去，\(s\|F_*\|^2\) 用 DA37。三阶余项合并为 \(3\epsilon^3 E J_5/2\)，由 DA38 吸收，最终
\[
  s\,\mathbb E S_Q=\tfrac92 M+
       \epsilon^2\mathbb E J_4(Y)-\tfrac\epsilon2\mathbb E P_3(Y)
                                    +O_b(M e).                    \tag{DA39}
\]
第一遍分部尚须计算三次期望。

## 10　第二遍分部，用凸极小化控制每个边速度

### 10.1　方向及散度

在固定图与读数下记 \(L_1=L'\)，\(\lambda_0=\epsilon^{-1}\)，对实数 \(a\) 和截面白化坐标中的向量 \(z_0\) 定义
\[
 \begin{split}
 \varphi(a)&=\frac{\lambda_0^2}{b}
        \left(\exp\{b(a^2/\lambda_0^2-1/4)\}-e^{-b/4}\right),\\
 T(z_0)&=\arg\min_v\left\{\tfrac12\|v-z_0\|^2+
                       \sum_j\varphi((L'v)_j)\right\},\\
 r(z_0)&=z_0-T(z_0),\qquad
 c=L'T(z_0),\qquad A_0=\langle r(z_0),T(z_0)\rangle .
 \end{split}                                                       \tag{DA40}
\]
行 \(j\) 遍历实边色坐标。用分量最大范数代替每边欧氏范数只差常数。目标严格凸，存在唯一极小点，按隐函数定理光滑。记
\[
 H_\varphi=(L')^*\operatorname{diag}(\varphi''(c_j))L',\qquad
 r=(L')^*\varphi'(c),\quad
 A_0=\sum_j c_j\varphi'(c_j)\ge0,\quad
 0\preceq r'=I-(I+H_\varphi)^{-1}\preceq H_\varphi .             \tag{DA41}
\]
\(r'\) 是对 \(z_0\) 的导数。由 \(A_0\ge0\)，有 \(\|T\|,\|r\|\le\|z_0\|\)。在 \(z_0=B(Y)\) 的全支撑，\(\|z_0\|\) 有统一多项式上端，因 \(Y\) 支撑半径、\(M\)、\(t\) 均为多项式。与 \(v=0\) 比较，任何
\(|c_j|\ge\lambda_0\) 都要付 \(\varphi(\lambda_0)\)，比任意固定多项式大。因此在整个支撑
\[
             \|L'T(B(Y))\|_\infty\le\lambda_0 .                  \tag{DA42}
\]

关键是导数的迹。若 \(|a|\le\lambda_0/4\)，则 \(|\varphi'(a)|+\varphi''(a)={\rm negl}\)。若 \(|a|\ge\lambda_0/4\)，显式微分给
\[
 |\varphi'(a)|\le4a\varphi'(a)/\lambda_0,\qquad
 \varphi''(a)\le(16+2b)a\varphi'(a)/\lambda_0^2 .
\]
于是逐场
\[
 \sum_j|\varphi'(c_j)|\le4 A_0/\lambda_0+{\rm negl},\qquad
 \operatorname{Tr}r'\lesssim b A_0/\lambda_0^2+{\rm negl}.        \tag{DA43}
\]
末式依赖 DA8 的行二范。这里没有用激活坐标的个数估计散度。

在 DA24 的高斯好事件，\(\|L'z\|_\infty\le C u b^3\le\lambda_0/8\)，\(z=B(g)\)。取 \(z_0=B(Y)\)，由 DA43，
\[
 |\langle r,z\rangle|\le A_0/2+{\rm negl},\qquad
 \|r\|^2+A_0
 =\langle r,z_0-z\rangle+\langle r,z\rangle
 \le\tfrac12\|r\|^2+\tfrac12\|z_0-z\|^2+A_0/2+{\rm negl}.
\]
在例外事件上直接用 \(\|z_0\|\) 的多项式上端及 \(A_0\le\|z_0\|^2\)。故
\[
   M^{-1}\mathbb E(\|r\|^2+A_0)
            \le [B(Y)-z]_2^2+{\rm negl}.                         \tag{DA44}
\]
这个估计不要求真实条件律下所有边都落在高斯好事件内。

### 10.2　代入分部

用下列方向，条件中心始终固定，
\[
    T_Y=T(B(Y)),\quad \widehat T=T_Y-E_c T_Y,\qquad
                         v_0(y)=\epsilon(T(B(y))-E_cT_Y).
\]
由 DA42，\(\|L_1v_0\|_\infty\le2\)，实际边对数速度为 \(\epsilon L_1 v_0\)。所以 DA34–35 及 DA23 的余项导数仍可用。\(E_c v_0=0\) 消去未知 \(\ell\)。需控制如下三份误差，其上端均为 \(O_b(Me)\)
\[
 \begin{split}
 \epsilon\,\mathbb E|\langle Y,r\rangle|,\qquad
 \epsilon\,\mathbb E|\operatorname{Tr}(r' B'(Y))|,\qquad
 \epsilon^2\,|\mathbb E\langle\widehat B,\widehat T-\widehat B\rangle| .
 \end{split}                                                       \tag{DA45}
\]
第一项用 \(\|L'Y\|_\infty\le2b^{42}\) 和 DA43，费用至多 \(C b^{42}\epsilon^2\mathbb E A_0+{\rm negl}\)。第二项用 \(r'\succeq0\)、\(\|B'(Y)\|\lesssim u b^{42}\) 与迹界，费用至多
\(C b^{43}\epsilon^3 u\mathbb E A_0+{\rm negl}\)。第三项用
\(\langle B(Y),r\rangle=\|r\|^2+A_0\)，条件均值项用
\([E_c B(Y)]_2\le[B(Y)-z]_2\) 及 Cauchy。三者均由 DA44、DA38 给出。只有 \(r'\) 需要非负性。

再核对 DA22 中三项的导数。置 \(d_1=u\sqrt e+\epsilon J^{3/2}\)。由 DA24、38、44 及 DA33，
\[
 [\widehat T-z]_2\lesssim_b d_1,\qquad
 [L'\widehat T]_2\lesssim_b J+u d_1\lesssim_b J .
\]
* \(Q_F\) 的导数先换 \(\widehat T\) 到 \(z\)，再把 \(Y\) 换成 \(g\)，整高斯 \(dQ_F(g)[z]\) 为奇。第一步用 \(\|L'Y\|_\infty\lesssim b^{42}\)、\(\|L'\|\lesssim u\)，第二步用好事件 \(\|L'z\|_\infty\lesssim u b^3\) 及 DA38。乘外部 \(\epsilon\) 后每点费用至多 \(C_b\epsilon^2u\sqrt e\,d_1\lesssim_b e\)，用 DA37 的 \((\mathbb E f^2)^{1/2}\lesssim_b\epsilon\sqrt e\)。
* \(dJ_4(g)[z]\) 也为奇。高斯梯度用 DA24 的 \(\sqrt J\)，边 Hessian 用 \(O(b^{84})\)。乘 \(\epsilon^3\) 后每点费用至多
\(C_b\epsilon^3\{\sqrt J d_1+J(u\sqrt e+\epsilon J)\}\lesssim_b e\)。
* \(dJ_5(Y)[\widehat T]\) 用 DA23 及 \([L'\widehat T]_2\) 直接得每点费用 \(C_b\epsilon^4J^2\lesssim_b e\)。这里 \(C_b\) 仍表示固定对数幂。

分部公式中 \(\operatorname{Tr}B'(Y)\) 为线性式，条件均值为零，故散度只余 DA45 第二项。用 \(\nabla P_3=3B+E_\gamma\nabla P_3\)，并注意 \(E_cY=0\)，得到
\[
 \begin{split}
 \epsilon \mathbb E P_3(Y)
   &=\epsilon\mathbb E\langle Y,B(Y)\rangle
     =-3\epsilon^2\mathbb E\|\widehat B(Y)\|^2+O_b(Me)\\
   &=-\epsilon^2\mathbb E E_\gamma J_3(g)+O_b(Me).
 \end{split}                                                       \tag{DA46}
\]
末步用 DA38 和 \(E_\gamma J_3=3E_\gamma\|B(g)\|^2\)。这样处理了整个三次式，不必把短逆推广到更低的质量。

### 10.3　取回原六面和

将 DA46 代入 DA39，再按 DA38 比较 \(J_4\)，由 DA9、33 有
\[
              \frac{s}M\mathbb E S_Q
                  =\frac92+\epsilon^2\mathbb E c_Q+O_b(e)
                  =\frac92+\frac{c_{\rm vac}}s+O_b(e).           \tag{DA47}
\]
DF10 对规不变观测为精确恒等式，代表权损失每点只付 \({\rm negl}\)。逐盒按体积平均，跨盒面每点至多 \(Cs/L=O(\epsilon^4)\)，即得 DA1–2 的有限圆版本。向 \(R\to\infty\) 先固定空间，用 F80 后的首根可微性及凸差商。四轴热力学负斜率可在固定邻域积分 DA47 后按 F112 取限，再在极限压强取两侧差商。若裸区间位于端点，\(L\) 可取为端点 \(s^3\) 的更小固定倍，所有上端不变。源的 Lipschitz 极限在原固定格上逐项通过 \(S e^{-sS+\Psi}\) 积分。以上各步都没有对随 \(s\) 重选的格数求链式导数。


## 11　光滑角源及超过任意固定对数幂的空间窗口

### 11.1　可消去一次变化的源

若
\[
       \widetilde F(U)=F_{\rm src}(\arccos\operatorname{Re}U),
             \qquad \|\widetilde F\|_{C^2(S^3)}\le B ,
\]
则 DA2 可以进一步换成
\[
 \boxed{\quad
 |p_R[F_{\rm src}]-P_R^F|+s|A_{R,F}-A_*|
             \le C_B L_s^C (s^{-2}+s^{-1}R^{-2}) .
 \quad}                                                        \tag{DA48}
\]
这里要对群上的类函数求两阶导。只要求在角区间上二次可导而不处理端点，未必有这一条件。

给出对前面证明的改动。在完整圆图内，一列乘积对边对数方向 \(v\) 的一导至多该列 \(\sum|v_e|\)，混合二导至多 \(C(\sum|v_e|)(\sum|w_e|)\)。按列 Cauchy，
\[
                   |d^2\Psi[v,w]|\le C_B R^{-2}\|v\|\|w\| .       \tag{DA49}
\]
取 \(u=u(R,0)\)，改初始长度为
\[
         t_0=[b^{-K_0}\min(s^{0.24},(sR)^{1/5})]_2^\downarrow.
\]
仍有 \(u/t_0\gtrsim s^{1/24}\)。在保留源的每一层，F17 改用真实带源高列切片。纯高负对数 Hessian 的下端至少 \(c s/t^2\)，而 DA49 的相对费用 \(O_B(t^2/(s R^2))=o(1)\)，所以 F17 及未截偏差估计仍成立。取截后带源均值为 \(a_*\)。在源的条件期望中一次项精确消去，后续图 DA30 的 \(d/R^3\) 换为 \(d^2/R^2\)，初始图改为 \((d_0')^2/R^2\)。平坦下端试点 \(E_\gamma g'=0\)，截去例外只付 \({\rm negl}\)，同样可取二次费用。初始平坦下端的正负高斯配对也消去一次源项。故 DA29 的高斯常数不变。

初始费用乘 \(v_R(D)\le R D^3\) 后至多 \(C b^{37}\epsilon^2t_0^5/R=o(1)\)。后续费用已在 DA6 的 \(i=0\) 内并容许 \(b^{1000}\)。若 \(D\le R/2\)，时间反射前照旧去掉源。由此 DA31、单盒事件及 DA37 都可采用无源尺度。最后 DA36 条件下的两个方向在各自条件中均值为零，先减去 \(d\Psi(a_*)\)，再用 DA49，得到每点费用 \(O_b(\epsilon^2/R^2)\)。时间开段时 \(R\ge2L\)，DA35 的原 \(O_b(\epsilon/R^3)\) 已小于 \(O_b(\epsilon^4)\)。这证明 DA48。

### 11.2　任意预定空间子集的中间角费用

用 F2 的
\[
 W_R(\phi)=R^3[H_R(0)-H_R(\phi)]
       =4R^3\sum_{j\ge1}\frac{\int_\xi e^{-jR\omega}}j
                                     (1-\cos 2j\phi).
\]
\(\int_\xi e^{-jR\omega}\lesssim(jR)^{-3}\)，\(j=1\) 还有相同量级下端，来自原点邻域 \(|\xi|\lesssim1/R\)。群上 \(\cos 2j\phi=\operatorname{Re}(U^{2j})\) 的二阶范数 \(O(j^2)\)，故 \(W_R\) 在 DA48 的允许类中，且 \(W_R\ge c\sin^2\phi\)。加入 \(W_R\) 的最大值与无源主项相同。对原无源圆及任意预定空间权 \(0\le a_x\le1\)，有
\[
 \boxed{\quad
  \log E_R\exp\{R^{-3}\sum_x a_x W_R(\phi_x)\}
        \le \frac{\sum_x a_x}{R^3}\,\delta_R,\qquad
 \delta_R=C L_s^C(R^2/s+R^4/s^2).
 \quad}                                                        \tag{DA50}
\]
确实沿任意空间方向，\(D_j\) 为第 \(j\) 点片上所有源指数乘子，\(T\succeq0\) 是无源一步。对
\(\operatorname{Tr}\prod_{j=1}^{N_i} T^{1/2}D_jT^{1/2}\)
用 Schatten Hölder，每一因子重复 \(N_i\) 次，得到把该片源沿该轴平铺的对数配分函数的算术平均。再作另两轴，得到 \(\frac1V\sum_x\log Z_R[a_x W_R]\)。固定 \(x\) 用 \(a_x\) 的凸弦上端，扣 \(\log Z_R[0]\)，最后用 DA48。这个推导允许奇、偶及各不相同的空间周期。

由 Jensen 和平移，
\(E_R\sin^2\phi_x\lesssim\delta_R\)。
任意确定空间子集 \(D\) 上，还有
\[
 \Pr_R\left\{|D|^{-1}\sum_{x\in D}\sin^2\phi_x\ge v\right\}
       \le \exp\{-(cv-\delta_R)|D|/R^3\}.                         \tag{DA51}
\]
该式用整份原圆的压强，未在子集处开壁。

### 11.3　任意周期、同一原格的空间连续段

固定 \(0<\eta<1\)，记 \(H=\sqrt s/R\)，令 \(H\ge L_s^{C_\eta}\)，\(C_\eta\) 取充分大固定数。一个可用的读法是 \(R\le s^\gamma,\ \gamma<1/2\) 固定。对任意预定的空间最近邻连通点集 \(\mathcal D\)，不要求整除，令
\(T_x=\cos\phi_x\)。则
\[
 \boxed{\quad
 \Pr_R\left\{\min_{\varsigma=\pm1}\max_{x\in\mathcal D}
                |T_x-\varsigma|>H^{-2+2\eta}\right\}
   \le C_\eta |\mathcal D|
                     \exp[-c_\eta H^{\eta/4000}] .
 \quad}                                                        \tag{DA52}
\]
共同的号由样本决定。将任意一道时间缝上的边同时乘中心元 \(-1\)，原无源律不变。在两个好号分支中各占相同概率。

证明单独把**无源标架筛选**的 \(b\) 换为 \(b_1=H^{\eta/(4K_0)}\)。只在此段使用这份 \(b_1\)，DA50 仍用原来的 \(L_s\) 损失。列出核对，避免把任意对数常数直接换成 \(s\) 的正幂。增大 \(C_\eta\) 使 \(L_s^4\le b_1\le s^{1/(8K_0)}\)。无源 \(t_0\ge \frac12 s^{0.24-1/8}\)，\(u/t_0\gtrsim s^{1/3-0.24}\)。\(t_0\gg b_1^{50}\)，\(D\le32u\) 和 \(\epsilon u\le b_1^{-K_0}\)。DA7 的截尾更小，开盒递归起点 \(b_1^{26}s^{0.36}\epsilon=o(1)\)，初始粗费 \(b_1^{42}s^{-0.04}=o(1)\)。DA9 至 DA30 在筛选中明列的最大幂 \(b_1^{1000}\) 仍由 DA6 留出的 \(b_1^{-K_0+3}\) 吸收，平坦参考的 \(L_s^{130}\) 也在内。DF6 的补区可直接用原 DA31，因为 \(v_R(u(R,0))\) 在改用较大 \(b_1\) 后只会变小。第 8.3 节遂给单盒坏概率 \(\le e^{-c b_1^{10}}\)。在此不会用到 DA33 之后隐去幂数的力差步骤。

设 \(u_1\) 是上述新终点，则
\[
 u_1/R\asymp H^{2/3-\eta/4},\qquad
 Rh_1=R\epsilon b_1^{30}=H^{-1+30\eta/(4K_0)}.
\]
任给一个空间点，在包含该点及其六个邻点的指定空间小立方乘整圆取 F51，边长可取 \(u_1\)。合格时所有角离同一缝元的角至多 \(C R h_1=o(H^{-1+\eta})\)，由整列积的距离。若该点 \(\sin\phi_x>H^{-1+\eta}\)，则全小立方都有
\(\sin\phi\ge H^{-1+\eta}/2\)。用 DA51，\(\delta_R=o(H^{-2+2\eta})\)，故该情形费用至多
\[
       \exp[-c (u_1/R)^3 H^{-2+2\eta}]
                      \le \exp[-c' H^{5\eta/4}] .
\]
两种失败合并，逐点取并。在余下事件，每个点的 \(|\cos\phi_x|\ge1-H^{-2+2\eta}\)，且相邻两点的角在同一小立方中，符号必相同。沿连通点集传递即得 DA52。

例如 \(|\mathcal D|\le\exp(c_\eta H^{\eta/4000}/2)\) 时有趋一概率的共同中心号。若 \(s\asymp\log k,\ R\le s^\gamma\)，一条长 \(\lfloor\exp((\log k)^a)\rfloor\) 的空间路径在格上容得下且
\(0<a<(1/2-\gamma)\eta/4000\)，便可用 DA52。它超过每个固定的 \((\log k)^j\)，除以 \(k\) 仍趋零。这是沿**空间**的中间尺度，热宽仍遵守 DA3。与 F45 的整除几何面指数是不同结论。


## 12　任意空间周期的共同中心号与反向奇根

DA52 适于一条路径上每一点同时合格。此节只选两点，允许空间距离大得多。把 F45 的整除限制去掉，热宽仍在 DA3 中。所用的不整除估计是一个有限正转移引理。

### 12.1　把每根带的余步集中到一端

设沿某轴的无源正转移为 \(T\succeq0\)，长度 \(N\)，\(Z=\operatorname{Tr}T^N\)。有 \(l\) 个宽 \(D\) 的有向闭带，沿该轴相邻起点的循环距离至少 \(4D\)。各带任意插入局限于该带的事件，含两端片，得到核 \(A_j\)，磁权平分。带内可含偏心的子块。取
\[
    K=2^{\lfloor\log_2(N/(2D))\rfloor}\ge2,\qquad
                      w=N/K-D\in[D,3D).
\]
则在同一周期上
\[
 \boxed{\quad
 P\{\text{各带的所有插入}\}
   \le\prod_{j=1}^l
     \left(\frac{\operatorname{Tr}[(A_j^* A_j)^{K/2}T^{N-KD}]}
                     {Z}\right)^{1/K}.
 \quad}                                                        \tag{DA53}
\]
右端每一份将一根带交替镜像复制 \(K\) 次，连续占据大于 \(N/4\)、至多 \(N/2\) 的本轴长度。剩余步恰为整数。带核不要求自伴。

证明。各空隙 \(g_j\ge3D\)，\(\sum_j g_j=N-lD\)。把 \(A_j T^{g_j}\) 写成 \(A_jT^w\) 与 \(T^{g_j-w}\)，分别用 Schatten 指数 \(K\) 及 \(N/(g_j-w)\)。指数倒数和为一，后者给 \(Z^{(g_j-w)/N}\)。对前者
\[
       \|A_j T^w\|_K^K
         =\operatorname{Tr}\big((A_j^*A_j)T^{2w}\big)^{K/2}.
\]
在任意非负 \(X,Y\) 上，偶数 \(p\) 有
\[
       |\operatorname{Tr}(XY)^p|
            \le\|XY\|_p^p
             =\operatorname{Tr}(X^2Y^2)^{p/2}.
\]
第一步是 Schatten Hölder，第二步是移迹。重复到一次迹，得到
\(\operatorname{Tr}((A_j^*A_j)^{K/2}T^{Kw})\) 的上端。归一后即 DA53。普通核连续，带核由普通核支配故为 HS，所用乘积均在相应迹理想中。分数步只在正谱上使用。每一份实际概率中都为原来的整步与原来的分母。

在三个空间方向分别取间距至少 \(4D\) 的起点集，只在其笛卡尔积中任意子集的 \(m\) 只立方插入事件。沿一轴把同一坐标带内的插入合成一个 \(A_j\)，连续使用三轴 DA53。先前的镜像不会改变未展开轴的坐标。记 \(K_i\) 为三轴 \(K\)，\(K_\square=\prod_i K_i\)。结果是每个原插入的镜像直积铺概率的 \(1/K_\square\) 次方相乘，每份铺有 \(K_\square\) 块。未用事件之间的独立性。

### 12.2　任意位置的联合标架失败

仍取无源，\(H=\sqrt s/R\ge L_s^{C_0}\)，\(C_0\) 充分大。取
\[
  b_1=H^{1/(4K_0)},\qquad
  r=2^{\lceil\log_2(R b_1^3)\rceil},\qquad D=32r .
\]
按第 11.3 节的筛选核对，\(b_1^{10}\) 可作起始坏面指数，\(b_1^{38}\) 可作每个保留块的首次失败指数。\(r\ll u(R,0)\) 在用 \(b_1\) 时仍成立，因为 \(u/R\asymp H^{5/12}\)。若 \(r\ge b_1^5 t_0\)，将第 8.3 节的分级终点改成 \(r\)，倍率仍可取在 \([b_1,b_1^3]\)。各中间长度均不大于原终点，故筛选费用只会继续满足 DA6 及第 8.3 节的补区界。

在每个轴取 \(n_i=\lceil4N_i/D\rceil\)，以 \(\lfloor jN_i/n_i\rfloor\) 为起点放宽 \(D\) 的闭区间，三轴相乘作根块，时间取整圆。相邻起点的间距在 \([D/5,D/3]\) 内，故覆盖全空间且相邻根块有公共点。称根块好正或好负，若其中所有角分别落在 \([0,\pi/4]\) 或 \([3\pi/4,\pi]\)。其余称坏。对任意 \(m\) 个指定的不同根块有
\[
              \Pr_R\{\text{这些根块全坏}\}
                             \le e^{-c b_1^9 m}.                  \tag{DA54}
\]

先说明没有标架缺陷时的角振幅。若 \(r\ge b_1^5 t_0\)，合格 F51 的角振幅至多 \(C R\epsilon b_1^{30}=o(1)\)。若 \(r<b_1^5 t_0\)，只要求根块不同原面都满足 \(\rho_p\le\epsilon b_1^5\)。沿相邻时间列逐面比较其乘积的角差，再沿空间路相加，振幅至多
\(C D R\epsilon b_1^5\lesssim t_0^2\epsilon b_1^{15}=o(1)\)。
因此坏根块要么所有角都在 \([\pi/6,5\pi/6]\)，要么有一张起始坏面或某级首次失败的见证。见证只在本根块内找，依次下降到不合格的上一层子块即可。

对每轴起点按循环距离小于 \(4D\) 连边，度数有固定上端，贪心染色。三轴取颜色组，指定根块中至少固定比例属于同一组，满足 DA53 的间距。只在这批根块中取并。一半以上为中间角时，在其不交空间立方的并集上用 DA51，费用至多 \(\exp[-c m D^3/R^3]\le\exp[-c' m b_1^9]\)，选法至多 \(2^m\)。否则有固定比例的缺陷。选见证时每根块只有 \(s^{C}\) 种可能，因为级数、空间位置和时间起点数至多多项式。取最大的一类起始坏面或同级失败，至少 \(l\gtrsim m/L_s\) 个。不同坏面用 F41 的联合上端给 \(\exp(-c l b_1^{10})\)。同级失败按以下两遍使用 DA53。

1. 每个见证位于相应宽 \(D\) 的根块，时间起点可不同。在根块宽上沿三轴作 DA53，得到 \(l\) 份镜像直积铺的 \(1/K_\square\) 次方相乘。每份铺只来自一只原见证，因此这一铺已经具有同一个时间起点。
2. 在一份镜像铺的每轴每四个根块保留一个，三轴相乘，剩下 \(K_\square/64\) 个同向的见证。各轴 \(K_i\ge4\) 且是二的幂。见证在根块中的偏移完全相同，新起点间距至少 \(4D\)。若该级闭块宽 \(D_j\le D\)，在宽 \(D_j\) 上再用三轴 DA53，记新的乘数为 \(K_\square'\)。这次的每份镜像铺是首次失败事件本身的连续整铺，因为该事件在空间法向反射下不变。各轴连续宽 \(K_i'D_j\in(N_i/4,N_i/2]\)。第 8.3 节开壁前后及 DF6 的估计给其概率至多 \(\exp(-c b_1^{38} K_\square')\)，这是取回空间次方根**之前**的估计。故每份第一遍镜像铺的概率至多 \(\exp(-c b_1^{38} K_\square/64)\)。

收回第一遍次方根得总费 \(\exp(-c l b_1^{38})\)。合并两类，用 \(b_1\ge L_s^4\) 将挑选位置与类别的 \(\exp(O(m L_s))\) 吸收，证明 DA54。这里没有把不同时间或相邻块的偏差当作独立事件。

### 12.3　两点和奇根

写 \(A_{\min}=\min_{i<j}N_iN_j\)。对任意两空间点 \(x,y\)，有
\[
 \boxed{\quad
    \Pr_R\{T_xT_y<1/2\}
      \le C e^{-c b_1^9}
               + C n_1 n_2 n_3 e^{-c b_1^3 A_{\min}/R^2}.
 \quad}                                                        \tag{DA55}
\]
按 F45 的轮廓计数，给坏根块任填正号。相邻好块必同号，故每条异号边至少有一个坏端。以共基本面为邻接，任一连通分量与每个基本面的交数为偶。指定大小 \(j\) 的分量至多 \(2^j\) 种坏端选择且至少 \(j/6\) 个不同坏端，含固定根边的连通集数至多 \(C^j\)（沿生成树往返编码）。大小至少 \(\min_{i<j}n_i n_j\) 的部分按所有根边取并得 DA55 第二项。更小分量在每个方向至少漏掉一条同向整圈，由面平移与所有闭路的交数均为偶。若两点所选根块异号，至少一个分量与连接它们的路径相交奇次。这个分量的每个轴投影都包含两个根坐标之一，否则经过两个不受影响的横截面和漏掉的整圈可以绕开它。投影径 \(O(j+1)\)，需选的起边至多 \(C(j+1)^3\)。按 DA54 求和，再计两点所选根块本身坏的概率，得第一项。

固定 \(R,N_2,N_3\)，沿第一**空间**轴取普通转移，首根归一，令 \(\lambda_-\) 为时间缝共同乘 \(-1\) 的奇扇区最大根。于是
\[
             2e^{-2sN_2N_3}\le-\log\lambda_-\le
                          e^{-c b_1^3 N_2N_3/R^2}.               \tag{DA56}
\]
确实选 \(N_1\) 为不超过 \(\exp(c_1 b_1^3 N_2N_3/R^2)\) 的最大偶数，\(c_1\) 充分小。它超过两个横轴，DA55 在 \(d_1=N_1/2\) 处给 \(E T_x T_{x+d_1}\ge1/3\)。若 \(S_1\) 是归一转移，乘子 \(T_x\) 范数至多一且只换奇偶，分解迹得
\(1/3\le2\lambda_-^{d_1}\operatorname{Tr}S_1^{d_1}\)。普通核的直接上下端给 \(\log\operatorname{Tr}S_1^{d_1}\le C sR N_2N_3\)。取对数即得上端，严格正的普通核使首根单重且中心偶。这个选择只用于同一固定横截面的算子估计。

下端来自时间缝翻号 \(g\) 对单步核的精确比较。以两端片 \(a,b'\) 为参数，右片改成 \(gb'\) 时片内磁权不变，跨片面中只翻转 \(N_2N_3\) 张时间与第一空间轴共成的面，每张作用变化至多二，积分后仍有
\[
 e^{-2sN_2N_3}\le S_1(a,gb')/S_1(a,b')\le e^{2sN_2N_3}.
\]
对奇函数将两份核相减再除二，得到
\(|S_1 f|\le\tanh(sN_2N_3)S_1|f|\)。取二范数和负对数，用 \(-\log\tanh v\ge2e^{-2v}\) 即得 DA56 左边。

特别若 \(N_i\asymp k\)，\(s\asymp\log k\)，\(R\le s^\gamma,\ \gamma<1/2\)，DA55 对相距固定物理空间距离、任意整步舍入的两点给同号概率趋一。再用 DA50 的单点二阶上端，得到 \(E_R T_x T_y\to1\)，单点均值由整缝中心对称精确为零。这里 \(R/k\to0\)，所测的是保留短圆时的反向转移。冷真空的原时间转移仍待另估。


## 13　长圆、短裸区间和逐格加细

### 13.1　长圆的值与谱计数

这里与以下各节均无源。设 \(\Lambda_\beta=C(1+\log\beta)^C\)，按式可取不同的有限 \(C\)。先固定同一个空间。以 \(E_j\ge0\) 表普通时间转移除过首根后的负对数，计重数，略去零根。置 \(F_0(r)=V^{-1}\log\sum_j e^{-rE_j}\)。令 \(r_0=\lfloor\sqrt\beta/3\rfloor\)。由 DA1 及 \(H_r(0)\lesssim 1/r^3\)，
\[
     F_0(r)\le C r^{-3}+\Lambda_\beta(r\beta^{-2}+\beta^{-1}/r)
                   \quad(2\le r\le\sqrt\beta,\ r\in\mathbb Z).
\]
特别 \(F_0(r_0)\le\Lambda_\beta\beta^{-3/2}\)。于是对 \(R,T\ge\sqrt\beta\)，含一端无穷，有
\[
 \boxed{\quad
   |p_R-p_T|\le\Lambda_\beta\beta^{-3/2}|R^{-1}-T^{-1}|,\qquad
            p_R\ge p_\infty .
 \quad}                                                         \tag{DA57}
\]
确实 \(F_0\) 的实插值非负、非增、凸，所以 \(F_0(r)/r\) 对 \(1/r\) 的导数在 \([0,2F_0(r/2)]\) 中。若四轴都至少 \(2\lceil(2\beta)^3\rceil\)，可每次只换一轴，右端用 \(a=\sum_i|1/n_i-1/m_i|\)。再送各轴得与四维热力学压强的比较。

对 \(0\le E\le V\) 另有
\[
       \log\#\{j:E_j\le E\}
           \le C V^{1/4}E^{3/4}+\Lambda_\beta V\beta^{-3/2}.       \tag{DA58}
\]
用 \(rE+VF_0(r)\) 上控，取整数 \(r\asymp\min\{(V/E)^{1/4},\sqrt\beta/L_\beta^{C'}\}\)，至少为二，\(E=0\) 取第二项，\(C'\) 大到两个有对数的误差都至多 \(C/r^3\)。取第一项时直接得到第一份，取第二项时两项都按第二份计。冷端 \(V\asymp k^3,\ \beta\asymp\log k\) 时第二份仍大。

### 13.2　短裸区间的比热和两圆力差

固定格数，取 \(I=[s_-,s_+]\subset[\beta,2\beta]\)，\(w=|I|>0\)，记 \(\langle f\rangle_I=w^{-1}\int_I f\,ds\)。有限 \(R\) 上有
\[
 \left\langle |s^2 p_R''-9/2|\right\rangle_I
     \le\Lambda_\beta\left[\beta^{-1}+\beta^{-1/2}R^{-2}
                           +(\beta^{-1}+R^{-2})/w\right].         \tag{DA59}
\]
由 U1 控制负部。写 \(d=p_R-P_*\)，有
\(\int_I s^2 d''=[s^2d']_{\partial I}-2\int_I s d'\)，两项用 DA1，另有 \(s^2P_*''=9/2+2c_{\rm vac}/s\)。此式从 DF77 的证明直接得到，未对 DA1 的上端求导。

同一空间 \(R_0\ge\sqrt\beta\) 有
\[
 \boxed{\quad
 \left\langle\sup_{R\ge R_0}s^2|A_R-A_\infty|^2\right\rangle_I
          \le\Lambda_\beta\frac{\beta^{-5/2}(1+w)}{R_0 w}.
 \quad}                                                         \tag{DA60}
\]
也可固定另一圆 \(T\ge\sqrt\beta\)，对 \(R\ge\sqrt\beta,\ |1/R-1/T|\le a\) 取上确界，右端 \(1/R_0\) 换成 \(a\)，中心换成 \(A_T\)。若四轴均满足 DA57 的换轴条件，允许 \(a\) 为各轴倒数差之和的给定上端，比较同一固定基准盒，含热力学极限。

为证这些形式，按 DF80 写 \(x=s/\beta\)，各压强同时减 \(P_*(\beta x)\)，加 \(b_\infty x^2/2\)，其中 \(b_\infty=C L_\beta^2/\beta\)。U1 给凸性。各函数对同一基准差至多 \(D=\Lambda_\beta\beta^{-3/2} a\)，首式取 \(a=1/R_0\)。DA1 给全段斜率落在
\(b_\infty I/\beta+[-\Lambda_\beta\beta^{-2},\Lambda_\beta\beta^{-2}]\)，长至多 \(\Lambda_\beta\beta^{-2}(1+w)\)。若 \(z\) 夹在基准和任一候选的同点斜率之间，则该点基准减 \(zx\) 的值离其在 \(I/\beta\) 的最小值不超过 \(2D\)，用两个支撑线分别照顾左右。沿两支的变差合计至多 \(4D\)。用斜率差平方等于在两斜率间对基准斜率与 \(z\) 之差的绝对值积分再乘二，先对候选取上包，再积分，得到 \(x\) 积分至多 \(8D\) 乘斜率段长。换回 \(s\) 后乘 \(\beta/w\)，且 \(x\le2\)，即 DA60。

### 13.3　室内的六面和

每张面的作用均分到含它的四个四维格胞，得格胞作用 \(S_c^\square\)，沿用 U92、DF50 的确定格胞集与记录。具体地，\(D\) 含 \(n\) 胞，删去距补集至多四的起点后给出其余内边外的所有正边，另可自适应读至多 \(q_0\) 根不同内边，全部记录、停止时刻、独立种子记 \(\mathscr T\)。要求
\[
             |\partial D|/n+q_0/n\to0,\qquad n\log s/s\to\infty .
\]
写 \(W(A)=s(\sum_D S_c^\square-nA)/\sqrt n\)，\(\nu_0=N(0,9/2)\)。以下说条件高斯极限，指 DF51 的二阶矩趋 \(9/2\)、条件均值的二阶矩趋零、联合律对 \(\nu_0\otimes P^{\mathscr T}\) 的 KL 趋零和条件密度与 \(\nu_0\) 的上确界范数差的期望趋零。

* **逐裸参数。** 令 \(a_R=C L_s^C(s^{-2}+s^{-1}R^{-2})\)，取 DA1 的一致上端。若 \(\sqrt n a_R\to0\)，则 \(W(A_*)\) 有条件高斯极限。例如任意固定 \(\eta>0\) 可取
\[
                         n\le s^{-\eta}\min(s^4,s^2R^4).          \tag{DA61}
\]
确实在 U92 对 \(\|\omega\|_2=1\)、支集至多 \(n\) 的胞权取两边 \(s(1\pm t\omega_c)\)，在原区间 \([\beta,2\beta]\) 取 \(0<t\le1/8\) 即留在扩区。逐胞把 DA1 的斜率积分，得到 DF48 的两侧矩母函数乘积的对数至多
\((9/2)t^2+C(t^4+t^2/s+t\sqrt n a_R)\)。取 \(t=(\sqrt n a_R)^{1/3}\)，配独立拷贝之差得方差上端 \(9/2+O(s^{-1}+(\sqrt n a_R)^{2/3})\)。DF51 其余证明只用此式和 U59、68、69、86、88、94 的内边分部、密度及熵，不改变读边次序。真均值换到 \(A_*\) 所作平移为 \(o(1)\)。

* **在 \(I\) 平均。** 设 \(R\ge\sqrt\beta,\ w\ge\beta^{-1+\xi}\)，\(0<\xi<1\) 固定。对 \(W(A_R)\)，以上条件高斯极限在 \(I\) 平均成立，无额外 \(n\) 上端。用 DA59 代入 DF76–78 即可。特别协方差矩阵最大根恰为整盒比热，这是 U92 在常值处取二阶导数且常值向量给等号。这里对每只给定盒平均，DA59 内没有再对时长取上确界。

* **两份未经平移的和。** 同一 \(s\) 在上述 \(I\) 均匀取一次。两圆共用同一空间，各取 \(n\) 胞。若 \(R_1,R_2\ge R_0\ge\sqrt\beta\)，且固定 \(\eta>0\) 满足
\[
                n\le\beta^{5/2-\eta}\frac{R_0w}{1+w},             \tag{DA62}
\]
则可共同以 \(A_\infty\) 居中。若共同以 \(A_{R_1}\) 居中，\(R_0\) 可换成 \(1/|1/R_1-1/R_2|\)，两圆等长时不需要此限。两结论均由 DA60 乘 \(n\) 使平移的平均平方趋零得到。按 DF52、79，可给定 \(s\) 后任取两份记录真边缘的可测耦合，再耦合余下条件场，使两份 \(\sum_D S_c^\square\) **完全相等**的概率趋一，且其差乘 \(s/\sqrt n\) 的均方趋零。先作实值和的最大耦合，再按其余条件律抽样。平均条件 TV 趋零保证相等概率，二阶矩收敛配边缘弱收敛保证平方一致可积。两圆各扣自己的 \(A_R\) 时同理但需保留 \(n(A_{R_1}-A_{R_2})\) 的平移。

对 \(w=1,\ R_1\asymp k\)，一般的两只长圆和相邻两只长圆分别允许 \(n\) 为 \(k\beta^{5/2-\eta}\)、\(k^2\beta^{5/2-\eta}\) 的固定小倍数。两者都超过每个固定对数幂，仍须先固定格数再对裸区间积分。它们都没有让物理四体积正的室不经平移相等。


### 13.4　所有整数的裸网格

令 \(Y_l^*(s)=\sup_{\min_i n_i\ge l}|s(A_{\mathbf n}-A_{\rm th})|\)，允许一轴无穷，热力学中心取负右导数。取固定 \(c_1,c_2>0\) 及 \(c_1/j\le t_{j+1}-t_j\le c_2/j\)，\(C_1,c_*>0\) 固定。DA1、57 还给
\[
 \boxed{\quad
  \sum_{j\ge J}
     \sup_{|s-t_j|\le C_1(\log j)^{3/2}/j}
           (Y_{c_*j}^*(s))^2
           \le C(1+\log\log J)^C(\log J)^{-3/2}.
 \quad}                                                         \tag{DA63}
\]
假设进一步 \(t_j=\varphi(j)\)，\(c_1/r\le\varphi'(r)\le c_2/r,\ |\varphi''(r)|\le C/r^2\)。给定各 \(v_i\ge0\)，取 \(s_j\) 在上述扰动内，\(1/n_{j,i}=v_i/j+O((\log j)^{3/2}/j^2)\)，则
\[
 \boxed{\quad
 \sup_{J\le P\le Q\le2J}
  \left|\sum_{j=P}^Q s_j(A_{\mathbf n_j}(s_j)-A_{\rm th}(s_j))\right|
           \le C(1+\log\log J)^C(\log J)^{-1/2}.
 \quad}                                                         \tag{DA64}
\]
容许各项在固定误差常数下分别选取。DA63 可取任意子列，DA64 要连续整数段。

核对 U77–82 的离散费用。在各 \(h\in[\beta,2\beta)\) 整数，令 \(l_h=c_*\min\{j:t_j\in[h,h+1]\}\)，空段略去，\(D=\Lambda_\beta\beta^{-3/2}\)。DA57 控制对基准的值差至多 \(C D/l_h\)。在各单位段及其两旁固定个单位内，DA60 证明中全部斜率的范围长 \(w_h\le\Lambda_\beta\beta^{-2}\)。取 \(N_h=\lceil l_h/h^{3/2}\rceil\) 个等分小段，在各段内任选一点。固定斜率 \(z\)，截到 \(w_h\) 的基准斜率差 \(|f'_+-z|\) 限在上面 \(CD/l_h\) 的子水平集内，其超水平集至多两段，积分至多 \(C D/l_h\)。在 \(x=s/\beta\) 中，任一区间 \(J'\) 包含的样点至多 \(C(1+\beta N_h |J'|)\)，样点在各小段的固定倍扩大内亦可。按层积分再对 \(z\) 积分，乘 \(h^{3/2}\)，得到各单位段最坏点的平方和乘这份权重至多
\[
            C(\beta D+h^{3/2}w_h)w_h\le\Lambda_\beta\beta^{-5/2}.
\]
每小段容纳的 \(j\) 至多 \(C h^{3/2}\)，要求的扰动也在扩大段内。先在本段求和再按 \(\beta\) 二进求和得 DA63。

对 DA64 记 \(\beta=t_J,\ x_j=t_j/\beta,\ x'_j=s_j/\beta,\ H_0=\lceil C_2\beta^{3/2}\rceil\)，\(C_2\) 充分大。写 \(d_j(x)=p_{\mathbf n_j}(\beta x)-p_{\rm th}(\beta x)\)。DA57 给 \(|d_j|\le CD/J,\ |d_{j+H_0}-d_j|\le C D H_0/J^2\)。目标为 \(-x'_j d'_{j,+}(x'_j)\) 的和，把系数换成 \(x_j\) 仅费 \(\Lambda_\beta\beta^{-3/2}\)，用 DA1。上、下差商分别取 \([x_{j+H_0},x_{j+2H_0}]\)、\([x_{j-2H_0},x_{j-H_0}]\)。基准斜率偏差的和至多 \(C H_0\Lambda_\beta\beta^{-2}\)，因为重数 \(O(H_0)\)，并段在裸参数上长 \(O(1)\)。上侧差商的系数 \(a_j=x_j/(x_{j+2H_0}-x_{j+H_0})\le C\beta J/H_0\)，且 \(|a_{j+H_0}-a_j|\le C\beta\)。错开 \(H_0\) 配对，端点至多 \(2H_0\) 项付 \(C\beta D\)，内部每项至多 \(C\beta D/J\)。下侧同界，得 DA64。

DA63 还给出在所有充分大整数上以 \(1/j\) 求和的例外集界。任意 \(0\le\alpha<3/4\)，任意 \(v>0\)，上确界乘 \((\log j)^\alpha\sqrt j\) 后超过 \(v\) 的整数的调和尾和至多
\(C_\alpha v^{-2}(1+\log\log J)^C(\log J)^{-3/2+2\alpha}\)。先在 DA63 的二进裸段乘 \(\beta^{2\alpha}\) 再求和。仅有 \(s_j\sim c\log j\) 时仍缺占用数或逼近条件。

## 14　反测、物理几何与限序

### 14.1　加入稀疏的时间链

把 DF71 的 \(b_0,B,N\) 改成
\[
       b_0=\lceil\beta^{2/3}\rceil,\qquad B=b_0^3,\qquad
       N=b_0\lceil e^\beta/b_0\rceil.
\]
取横轴为 \(b_0\) 的倍数，原 Wilson 场独立附加每 \(B\) 个空间格一条二态时间链，系数和空间分配按 DF71。即三向粗格的非负分配 \(w_a(x)\) 满足 \(\sum_a w_a(x)=1,\ \sum_x w_a(x)=B\)，每胞作用多 \((\beta B)^{-1}\sum_a w_a(x)\sigma_a(t)\)，\(\sigma_a\in\{0,1\}\)。在链上取
\[
 P=\begin{pmatrix}1&N^{-2}\\N^{-2}&1\end{pmatrix},
 \quad h=3/2+d_0/N-s/\beta,\quad d_0\in\{-1,0,1\}.
\]
令 \(\lambda_\pm\) 为 \(P^{1/2}\operatorname{diag}(1,e^h)P^{1/2}\) 的两个正根。固定 \(\beta,N,d_0\) 求导，各圆压强添加
\[
 g_R=(BR)^{-1}\log(\lambda_+^R+\lambda_-^R),\qquad
 g_\infty=B^{-1}\log\lambda_+ .
\]
有 \(0\le g_R\le C/B,\ 0\le-s g_R'\le3/B,\ g_R''\ge0,\ 0\le g_R-g_\infty\le(\log2)/(BR)\)。故 DA1–3、48 的误差上端、U1、正热迹均保留。U92 只需按每条链用正矩阵 Hölder 再对横向权 Jensen，见 DF54。DA61 的附加平移绝对值至多 \(C\sqrt n/B=o(1)\)，可把链全部加入独立种子再遗忘，DF51 仍成立。所有只读 Wilson 场的角律及其 \(s\) 导数完全不变，包括 DA50–55 中的原场事件。这里没有验证附加变量的空间反射正性。

令 \(s_0=3\beta/2\)，三空间轴取 \(N\)，\(A_R^{[d_0]}=A_R-g_R'\)。在 \(s=s_0,\ t=1,2\) 有
\[
 B s\big[(A_{tN}^{[d_0]}-A_\infty^{[d_0]})
                             -(A_{tN}-A_\infty)\big]
       \longrightarrow -d_0\frac{3}{2(1+e^t)}.                   \tag{DA65}
\]
非恒链至少有两次翻号，总权上端 \(C\sum_{j\ge2}\binom{tN}{j}N^{-2j}=O(N^{-2})\)，恒链权为 \(1,e^{td_0}\)。真空占据由
\(2\lambda_+=1+e^h+\sqrt{(1-e^h)^2+4N^{-4}e^h}\)
的对数导数给出，在 \(d_0=1,0,-1\) 时依次趋 \(1,1/2,0\)。所以 DA65 成立。三个选择的放大真空差两两分开，放大 \(N,2N\) 差也两两分开，各至多排除一个落入足够小零邻域的值。至少一个选择同时有
\[
  s\min\{|A_N^{[d_0]}-A_\infty^{[d_0]}|,
                |A_N^{[d_0]}-A_{2N}^{[d_0]}|\}\ge c/B .
\]
在 \(|s-s_0|\le\beta/N\) 内恒链权仍上下有界，平均占据方差下端为正常数，因而
\(s^2(p_N+g_N)''\ge s^2 g_N''\ge c N/B\)。取以 \(s_0\) 为中心且 \(2\beta/N\le w\le1\) 的裸区间，比热与 \(9/2\) 之差的绝对值平均下端为 \(c\beta/(Bw)\gtrsim1/(\beta w)\)。这正好检验 DA59 的短窗口幂次。附加自由度和系数均依赖 \(\beta\)，改变了求导的总作用。这说明单凭上述标量控制和 Wilson 边缘仍不能推出指定裸点的冷端力差衰减，未构造原 Wilson 的反例。

### 14.2　原历史与物理对照

按 U 第 19.4 节，先定有限物理前缀、相、几何和读数，沿原提取取足够晚的外盒，再在每只对应盒上取相容的充分细原格，最后送层。各时长用同一份真空或四体积减法。一个物理单位 \(k\) 格，\(s\asymp\log k\)。DA3 的热宽 \(R/k\to0\)，DA55 的两点可相隔固定物理**空间**距离，DA56 量的是反向奇根。DA59–62 的平均固定格数，DA63–64 的整数列还需明确的逼近条件。

* **紧 \(U(1)\) 与三色 Maxwell。** 有限紧 \(U(1)\) 无源盒在整道缝上可乘任意同一相位，单点绕时相位即均匀。此时 DA50–55 的二元中心结论没有同样的前提。自由三色两极化的短热圆系数为 \(6\pi^2/90=\pi^2/15\)。取三长 \((x,Y,Y)\) 的非零纵向动量 \((2\pi/x,0,0)\) 的横极化模，方盒 \(x=Y\) 有 \(YE=2\pi\)，固定 \(Y\) 后伸长 \(x\) 有 \(YE=2\pi Y/x\to0\)。零模和通量另计。短热系数和 DA58 的计数都未区分这两个低能极限。
* **四维共形。** Banks–Zaks 的物质作用和热边界 \(\mathcal N=4\) 的费米、标量及边界均需要重证转移、标架和分部。四次热幂本身可由尺度对称给出。DA3 没有排除同比放大的共形热表。
* **三维 Ising 型 \(Z_c\)。** 解禁闭临界要取 \(R/k\to Z_c>0\)。DA55 在趋零热宽取得共同中心号，没有把该号延拓到 \(Z_c\)，DA59–64 的短裸平均和带符号求和也没有给临界指数、中心标签的联合律或临界导数。

尚缺指定历史的逐层四次放大力差、冷端原时间慢谱的所需上端、\(X_nJ_n=O(1)\)、\(b_n\to0\) 或相应单尺度 32。未由此判定原质量隙。


## 15　原 Wilson 中心扭缝的面积界

本节可独立接在第 12 节后。沿第一空间轴，把同一条时间缝上的全片边乘 \(-1\) 的对合记为 \(g\)，在片函数上记为 \(G\)。用无源普通正转移 \(T\)，令
\[
 Z=\operatorname{Tr} T^{N_1},\qquad
 Z_{\rm tw}=\operatorname{Tr} G T^{N_1},\qquad
 \mathfrak a=N_2N_3 .
\]
\(G\) 是酉自伴对合，与 \(T\) 对易。原积分中只须取一条第一空间轴的切口，翻转同时跨过该切口和时间缝的 \(\mathfrak a\) 张面的基本半迹。各面权始终严格正。等价地，沿第一轴作提升，片变量在跨过一个周期后按 \(g\) 粘合，沿第一轴的连接边照常重复。记反周期提升上的根块及好坏标签按第 12 节读取。好坏不随整周期平移改变，好正、好负互换。

仍取 DA54 的 \(R,s,N_i,b_1,D,n_i\)，无整除条件。则
\[
 \boxed{\quad
     e^{-2s\mathfrak a}\le \frac{Z_{\rm tw}}Z
         \le \min\{1,C n_1\exp(-c b_1^3\mathfrak a/R^2)\}.
 \quad}                                                         \tag{DA66}
\]
这同时给出了同一裸参数下两份原积分的**压强值差**。在
\(\log(C n_1)\le(c/2)b_1^3\mathfrak a/R^2\) 时，
\[
      \frac{c b_1^3}{2R^3 N_1}
          \le p_R-p_R^{\rm tw}\le \frac{2s}{R N_1}.               \tag{DA67}
\]
下端来自跨过横截面的坏根块，未把 \(Z_{\rm tw}\) 当成另一份正热谱。以下逐一证明。

### 15.1　反周期下的未归一联合上端

令 \(\nu_g(E)=Z_{\rm tw}(E)/Z\)。这是正测度，总质量至多一且未知。第 12 节的根块满足
\[
      \nu_g\{\text{指定的 }m\text{ 只根块全坏}\}
                          \le e^{-c b_1^9 m}.                    \tag{DA68}
\]
关键是保留普通 \(Z\) 作分母。

1. 沿第一轴放间距至少 \(4D\) 的带。把切口放到一处未用空隙。等价性由在两个切口之间把所有时间缝边同时翻号换元得到，各根块读数用相应的提升。带内所用事件在整带翻号下不变。DA53 的证明中把 \(G\) 留在一份 \(T^{g_j-w}\) 前后，Schatten 范数完全相同。结果右边每份的分子和分母都已回到**普通**周期。另两轴顺序作普通 DA53 后，可用第 12.2 节的整套两遍镜像铺。
2. 中间角的估计也只用普通分母。沿第一轴按第 11.2 节对
\(\operatorname{Tr}\big[G\prod_j(T^{1/2}D_jT^{1/2})\big]\)
作 Hölder，\(G\) 用算子范数一，其余各片用 \(N_1\) 范数。因 \(W_R\) 对中心翻号不变，各片的角读数不依赖切口。另两轴仍为普通周期。于是
\(\int\exp(R^{-3}\sum a_x W_R)\,d\nu_g\)
有 DA50 的相同指数上端，进而有 DA51。
3. 按第 12.2 节选固定比例稀疏根块，分中间角、起始坏面及同级首次失败。同级事件用上面的两遍镜像。若见证为起始坏面，先在根块宽上作三轴第一遍镜像，回到普通周期。在所得铺中每轴每四个留一份，这些起始面各异，普通 F41 给每份铺 \(e^{-c b_1^{10} K_\square/64}\)。收回各次方根得每见证 \(e^{-c' b_1^{10}}\)。此步避免在扭过的面上预设 F41。所有计数及其吸收与 DA54 相同。由此得 DA68。

### 15.2　一次非平凡绕行

将坏根块在基本域内任意填正负，在提升中按反周期延拓。相邻好块在提升中有公共点，故异号的根边至少有一坏端。异号指标在原粗环面上是周期的，每一基本方格有偶数条异号边，但沿每一条第一轴整圈有奇数条。用共基本方格为邻接，将异号边分成连通分量。每个分量分别在每一基本方格有偶交数，因同一方格内的异号边已属同一分量。固定任一第一轴整圈，至少一个分量在此圈有奇交数。逐方格平移，所有 \(n_2n_3\) 条第一轴整圈均与该分量有奇交数，故其大小 \(j\ge n_2n_3\)。

只需在最初固定的第一轴整圈选一条起边，有 \(n_1\) 种选择。大小 \(j\) 的连通集至多 \(C^j\) 种，逐边选坏端至多 \(2^j\) 种，不同坏端至少 \(j/6\) 个。由 DA68，
\[
       \nu_g(1)\le n_1\sum_{j\ge n_2n_3}
                        (2C)^j e^{-c b_1^9 j/6}
            \le C' n_1 e^{-c' b_1^9 n_2 n_3}.
\]
代 \(D\asymp R b_1^3\) 即 DA66 右边。由扭过的每张面变化至多 \(2s\) 得左边。取对数除以 \(RV\) 得 DA67。

### 15.3　两个几何极限

\(N_i\asymp k,\ s\asymp\log k,\ R\le s^\gamma,\ \gamma<1/2\) 时，DA66 给 \(Z_{\rm tw}/Z\to0\)。同一原空间转移的奇、偶迹分别为 \((Z-Z_{\rm tw})/2,(Z+Z_{\rm tw})/2\)，故二者之比趋一。若先固定 \(s,R,N_2,N_3\) 令 \(N_1\to\infty\)，严格正核首根单重且为偶，迹比 \(Z_{\rm tw}/Z\to1\)。可在各个固定横截面先送纵向，再做外层极限。DA66 的 \(n_1\) 正保留了这个区别。

两种极限都是短热宽时的中心扭缝。对照第 14.2 节，连续中心的紧 \(U(1)\) 缺两离散好号的共同标签，三色 Maxwell 的非零纵量子本身已经随纵向伸长下降。含物质的 Banks–Zaks 未必保留同一中心对合，热 \(\mathcal N=4\) 即使保留中心也缺本稿纯 Wilson 的片核和坏块证明。DA66 在 \(R/k\to Z_c>0\) 的三维 Ising 处没有给界。


## 16　选择中心的真实压强代价及其力差

### 16.1　任意空间形状与任意强同号源

仍在 DA54 的无源原格。用 \(T_x=\cos\phi_x,\ a=1/\sqrt2\)，固定任一奇函数 \(f:[-1,1]\to[-1,1]\)，要求 \(f(v)=1\) 当且仅当 \(v\ge a\)，例如把 \(\sqrt2 v\) 截在 \([-1,1]\)。取 Borel 可测即可。记
\[
   \theta=C e^{-c b_1^9}
             +C n_1 n_2 n_3 e^{-c b_1^3 A_{\min}/R^2},
     \qquad \sigma=\operatorname{sign} T_{x_0}.
\]
\(x_0\) 任意固定，零值事件由 Haar 绝对连续性为零。DA54–55 及中心对称给
\[
     P(f(T_x)\ne\sigma\mid\sigma=+1)\le\theta ,
\]
负分支同样。事实上若 \(x\) 所选根块好且 \(T_{x_0}T_x\ge1/2\)，便有 \(f(T_x)=\sigma\)。本小节先取 \(\theta\le1/4\)，物理同比例放大的空间盒满足。对任意非空预定空间子集 \(\Omega\) 有
\[
 \boxed{\quad
       0\le-\log\!\big(2P\{T_x\ge a\ \forall x\in\Omega\}\big)
        \le C\theta(1+s+|\log\theta|)|\Omega| .
 \quad}                                                         \tag{DA69}
\]

证明。按 \(\sigma=+1\) 条件化所得 \(Q\) 的相对熵为 \(\log2\)。令 \(B\subset\Omega\) 是所有 \(T_x<a\) 的位置，\(H_Q(B)\le |\Omega|[-\theta\log\theta-(1-\theta)\log(1-\theta)]\)，且 \(E_Q|B|\le\theta|\Omega|\)。对每种确定的 \(B_0\)，在其中每列各留一根时间边。固定余边后，令各该列满足 \(T_x\ge a\) 的乘积 Haar 概率为 \(p_a^{|B_0|}\)，\(p_a>0\) 固定，因每列的其余乘子固定。所选边涉及的不同面至多 \(6|B_0|\)，故对应原条件概率至少 \(p_a^{|B_0|}e^{-12s|B_0|}\)。其余列好坏已固定。于是
\[
 P(B=B_0)\le e^{C(1+s)|B_0|}P(B=\varnothing).
\]
按相对熵的数据处理，
\(\log2\ge-H_Q(B)-\log P(B=\varnothing)-C(1+s)E_Q|B|\)。
这给 DA69 右边，左边由整缝翻号及两事件不交。

给任意非负 \(h_x\)，仅在 \(\Omega\) 内非零，\(z=\sum h_x>0\)，\(M_h=z^{-1}\sum h_x f(T_x)\)，记
\[
 p_h=(RV)^{-1}\log\int e^{-sS+\sum_x h_x f(T_x)}\,dU .
\]
\(z=0\) 时压力就是原压力。同号负源由对称等价。无论强度、形状，有
\[
 \boxed{\quad
  0\le\log\cosh z-RV(p_h-p_R)
    \le C\theta\min\{z,(1+s+|\log\theta|)|\Omega|\}.
 \quad}                                                         \tag{DA70}
\]
确实 \(E e^{z M_h}=E\cosh(zM_h)\)。在 \(\Omega\) 上全正或全负给 DA69 的上端。又 \(E(1-|M_h|)\le 2\theta\)，由 Jensen 及 \(\log\cosh\) 为一 Lipschitz 得另一上端。沿固定非负剖面改变 \(z\)，压力响应在全部 \(z\ge0\) 上有
\[
 0\le\tanh z-\partial_z\log E e^{z M_h}\le C\theta .
\]
把 \(|M_h|\tanh(z|M_h|)\) 按递增的 \(\cosh(z|M_h|)\) 加权只会增加均值，而 \(r\tanh(zr)\) 在 \([0,1]\) 的 Lipschitz 常数与 \(z\ge0\) 无关。零场二阶导 \(E M_h^2\) 也在 \(1-O(\theta)\) 与一之间。这里用在中心邻域取定值的原绕时读数，极小场每点 \(O(1/V)\) 的全过程保留了有限体积的 \(\log\cosh\)。

### 16.2　取消纵横比限制，含正中心硬约束

令 \(H=\sqrt s/R\ge L_s^{C_0},\ b_1=H^{1/(4K_0)}\)，进一步增大固定 \(C_0\) 使 \(b_1^9/L_s\to\infty\)。则在任意允许的体积中
\[
 \boxed{\quad
 0\le\frac{-\log\!\big(2P\{T_x\ge a\ \forall x\}\big)}{RV}
                        \le C e^{-c b_1^9}.
 \quad}                                                         \tag{DA71}
\]
可见 DA70 左侧除以 \(RV\) 后也不超过同一上端，无需 \(\theta\le1/4\)。

取 \(\ell=\lfloor e^{c_0 b_1^9}\rfloor\)，\(c_0\) 取足够小，\(\ell\gg s^3\)。各轴大于 \(2\ell\) 时切成 \([\ell,2\ell]\) 的段，较短轴不切。每块独立封成空间周期，保留时间圆。所有块仍满足空间下限。每块 \(B\) 以 DA54 及取并知全部根块好概率至少 \(1-C|B|e^{-c b_1^9}\)，\(|B|\) 为空间格数。误差小于 \(1/2\)，好时整块必同号。故独立积律中全正概率至少
\(2^{-m}e^{-CV e^{-c b_1^9}}\)，\(m\) 为块数。切口的空间边按原起点改接至对应块首点，Haar 变量仍是一一对应，所有 \(T_x\) 未改。变动的面总数 \(O(RV/\ell)\)，故换回原律只付 \(\exp(C sRV/\ell)\) 的比值。又 \(m-1\le C V/\ell\)，因为有切口时至少一轴长度贡献 \(\ell\)。合并后减掉 \(\log2\) 得 DA71。硬约束是原积分乘指标，正反两相的 \(\log2\) 不可直接忽略于小体积。

### 16.3　统一强度的力差

取 \(I=[s_-,s_+]\subset[\beta,2\beta]\)，\(w=|I|>0\)，固定空间、时间，令
\[
 B_\beta=(\sqrt{\beta/2}/R)^{1/(4K_0)},\quad
       D_\beta=C e^{-c B_\beta^9},\quad
       a_\beta=\Lambda_\beta(\beta^{-2}+\beta^{-1}R^{-2}).
\]
要求 \(\sqrt{\beta/2}/R\ge L_{3\beta}^{C_0}\)。令 \(\mathcal P\) 包含所有
\(p_h-\log\cosh z/(RV)\)
及所有非空 \(\Omega\) 上的正中心硬约束压强加 \(\log2/(RV)\)。固定源或约束求导，\(A_q=-q'\) 均为原六面作用在相应权下的每点期望。则
\[
 \boxed{\quad
 \begin{split}
 \sup_{q\in\mathcal P}\left|\langle s(A_q-A_R)\rangle_I\right|
         &\le C\beta D_\beta/w,\\
 \left\langle\sup_{q\in\mathcal P}s^2|A_q-A_R|^2\right\rangle_I
         &\le C D_\beta\left(1+\frac{\beta a_\beta}w
                                     +\frac{\beta^2D_\beta}{w^2}\right).
 \end{split}
 \quad}                                                         \tag{DA72}
\]
两式中上确界的位置不同。若只取 \(0\le z\le Z_0\) 并且扩区内 \(\theta\le1/4\)，则 \(D_\beta\) 可换成
\(\min(D_\beta,C Z_0\sup_{[\beta/2,3\beta]}\theta/(RV))\)。
也可按 DA69–70 指定 \(|\Omega|\) 上端再缩小 \(D_\beta\)。

在扩区内各候选都是凸函数，相对基准 \(p_R\) 的值差至多 \(D_\beta\)，用 DA71。第一式直接分部。第二式用 \(x=s/\beta\)，这次不减共同曲率。基准在 \(I\) 向两侧各扩 \(w/2\) 后，斜率范围由 DA1 长至多 \(C(w/\beta+a_\beta)\)。候选在 \(I\) 内的斜率由两侧 \(w/(2\beta)\) 的差商控制，斜率段长只添 \(C\beta D_\beta/w\)。再按 DA60 的两支变差，得 DA72。各固定候选的导数连续，上确界可测。特别 \(w\ge\beta^{-C_2}\) 任意固定 \(C_2\) 时第二式仍为 \(C e^{-c' B_\beta^9}\)。对 \(Z_0\) 有界及物理同比例空间盒，右端还带 \(1/(RV)\)。这些是**原六面期望**的比较，包含给整盒硬选一号，不需要对附加源导数作范数假设。

另有逐裸点的版本。对满足 \(\theta\le1/4,\ C z\theta\le1/2\) 的有限源，
\[
   s|A_h-A_R|\le
      C\big((RV)^{-1/2}+a_\beta\big)\sqrt{z\theta}.               \tag{DA73}
\]
在对 \(S\) 的期望中可以把源权换成 \(U=\cosh(zM_h)/\cosh z\)，因 \(S\) 为中心偶。\(0\le U\le1\)，DA70 给 \(E U\ge1-Cz\theta\)，所以 \(\operatorname{Var} U\le C z\theta\)。另一方面，用 DA61 前的两侧指数矩，支持增至整个盒，按 DF49 取 \(t=c\min(1,(\sqrt{RV}a_\beta)^{-1})\)，有
\(\operatorname{Var}(sS/(RV))\le C((RV)^{-1}+a_\beta^2)\)。
对 \(S,U\) 的协方差作 Cauchy 即得。例如 \(R\le s^\gamma,\gamma<1/2,\ N_i\asymp k,\ s\asymp\log k\)，允许源总强度 \(z\le\exp(c' B_\beta^9)\)，\(c'>0\) 足够小，DA73 仍小于每个固定的 \(s^{-j}\)。这是相同时间长度上选取中心的力差。未将两只不同物理热宽的裸点力差降到此量级。


## 17　奇偶扇区的逐点力差与长圆扭缝

### 17.1　短圆上原转移的两扇区

沿第一空间轴，用 \(G\) 的偶、奇扇区原迹 \(Z_\pm=(Z\pm Z_{\rm tw})/2\)，\(A_\pm=-(RV)^{-1}\partial_s\log Z_\pm\)。记 \(r=Z_{\rm tw}/Z\)。在 DA66 右边小于 \(1/2\) 的范围，**逐给定裸点**有
\[
 \boxed{\quad
  |A_+-A_-|=\frac{2r}{1-r^2}|A_{\rm tw}-A_R|
         \le C n_1 e^{-c b_1^3 N_2N_3/R^2},\qquad
          A_{\rm tw}=-(RV)^{-1}\partial_s\log Z_{\rm tw}.
 \quad}                                                         \tag{DA74}
\]
只用两份正积分的每点作用均在 \([0,12]\)，及恒等式
\(r'=-RV\,r(A_{\rm tw}-A_R)\)。未对 DA66 的右端求导。更高固定 \(j\) 阶的 \(\log(Z_+/Z_-)\) 导数至多 \(C_j(RV)^j r\)，由正积分的各阶原矩界及商法则。若 \(N_i\asymp k,\ s\asymp\log k,\ R\le s^\gamma,\gamma<1/2\)，DA74 乘任何固定 \(k\) 幂仍趋零。这是同一原空间转移的时间缝**中心奇偶**迹之间的力差，未对原时间转移的两只冷热长度作这个断言。

### 17.2　所有 \(R\) 的扭缝单面尾

以下恢复任意 \(R\ge2\)，保持第 1 节空间条件，另设 \(\log N_1\ge c_0\beta,\ c_0>0\) 固定，仍以第一空间轴和时间轴为扭面方向。写
\(S^{\rm tw}=\frac12\sum_p \widetilde\rho_p^2\)，
\(\widetilde\rho_p=|1-\eta_pU_p|\)，\(\eta_p=-1\) 恰在指定扭面上，其余为 \(+1\)。\(P_{\rm tw}\) 是以 \(Z_{\rm tw}\) 归一的正律。则每张面均有
\[
       P_{\rm tw}\{\widetilde\rho_p\ge t\}
          \le C e^{-c s t^2}+C\frac{s}{RN_1}
          \le C_{c_0}e^{-c_{c_0}s t^2}\qquad (0\le t\le2).
                                                                    \tag{DA75}
\]
第一步无需 \(\log N_1\) 下限。证法是先估坏面的总数而后取单面。未扭的 \(J_t=\sum_p {\bf1}_{|1-U_p|\ge t}\) 满足
\[
       E e^{J_t}
             \le (1+C e^{-s t^2/12})^{6RV}
\]
由沿全部子集展开及 F41。逐场有 \(\widetilde J_t\le J_t+\mathfrak a\)，而 \(dP_{\rm tw}/dP\le e^{4s\mathfrak a}\)，后者只用每张面费用，任意 \(R\) 都成立。Jensen 给
\(E_{\rm tw}\widetilde J_t\le C s\mathfrak a+C RV e^{-s t^2/12}\)。
每一面方向的有符号读数在平移下同分布。第一空间轴的切口可通过在一段空间内翻转时间缝边移动，时间缝位置可通过在一段时间内翻转第一轴切口边移动。两种操作都是中心翻号，保持各对应的 \(\eta_p U_p\) 及 Haar。除以每方向面数 \(RV\) 得第一式。再用 \(t\le2\) 和 \(\log N_1\gtrsim\beta\) 得第二式。

由此 U1 对 \(p_R^{\rm tw}\) 保持，常数可依 \(c_0\)。核对所需修改如下。

* DA75 给 U5 的全部 \(L^r\) 上端及某个固定 \(c>0\) 的指数矩 \(E_{\rm tw} e^{c s\widetilde\rho_p^2}\le C\)。U7 在单面上只需按此常数增大 \(m\) 中的固定因子，使同一坏事件费用 \(\le s^{-100}\)。
* \(S^{\rm tw}\) 仍点规不变，故 U6 无变化。提升到第一轴开覆盖，在属于第 \(j\) 个周期的时间缝上把时间边乘 \((-1)^j\)，所有提升面成为普通 Wilson 面，取值就是 \(\eta_p U_p\)。各点、边的切向量用与 U6 相同的平凡化，中心乘保持它们，伴随运输不变。因此 U7–8 的局部 Hessian 与 \(W\) 的界按同一开模板，U9–12 的正逆支配和开路填充仍用原伴随运输及提升后的面。在时间短的情形再展开时间覆盖，同一标号重复。
* 其余积分分部仍在原有限紧乘积上，测度为 \(e^{-sS^{\rm tw}}\) 乘 Haar，无壁。局部导数按上述开模板搬回，U13–29 的估计只用这些导数、U5 的矩和同一逆界。于是
\[
        s^2(p_R^{\rm tw})''\ge\frac92
            -C_{c_0}L_s^2(s^{-1}+s^{-1/2}R^{-2}).                \tag{DA76}
\]
这里没有要求扭缝本身提供反射正性。

### 17.3　长圆与固定物理横截面

令 \(I,w\) 如 DA59，\(a_\beta=\Lambda_\beta(\beta^{-2}+\beta^{-1}R^{-2})\)，
\(b_\beta=C L_\beta^2(\beta^{-1}+\beta^{-1/2}R^{-2})\)，
\(D=6\beta/(RN_1)\)。对同一固定盒，
\[
 \begin{split}
   \sup_{s\in I}s|A_{\rm tw}-A_R|
           &\le C(a_\beta+\sqrt{D b_\beta}),\\
   \left\langle s^2|A_{\rm tw}-A_R|^2\right\rangle_I
           &\le C D\left(b_\beta+\beta a_\beta/w+\beta^2D/w^2\right).
 \end{split}                                                       \tag{DA77}
\]
确实普通与扭缝值差至多 \(D\)。由 U1、DA76，在 \(x=s/\beta\) 上同时减 \(P_*(\beta x)\)，加 \(b_\beta x^2/2\) 后仍为凸，增大常数即可。按 DA1，任一长 \(h\) 的 \(x\) 区间上普通基准斜率范围至多 \(b_\beta h+C a_\beta\)。用两侧差商取 \(h=\sqrt{D/b_\beta}=o(1)\) 得第一式。再按 DA72 的扩段和斜率论证得第二式。若 \(R\ge\sqrt\beta,\ w\ge1\)，则
\[
     \left\langle s^2|A_{\rm tw}-A_R|^2\right\rangle_I
                             \le\frac{\Lambda_\beta}{R N_1}.
\]
特别 \(R,N_i\asymp k,\ \beta\asymp\log k\) 时平均均方根至多
\(C(1+\log\log k)^C/k\)。这份力差读的是同一盒开、关一份时间与空间中心扭缝，窗口内所有格数固定。DA74 的奇偶迹降幅未延续到这里，DA77 也还差原历史上四次放大所需的幂。


## 18　有限体积绕时源的近原点复零点

一个可直接检验的短圆后果如下。取 DA69 的 \(\theta\to0\) 的盒列，固定非负剖面 \(\alpha_x\) 之和为一。定义
\[
       M_\alpha=\sum_x\alpha_x f(T_x),\qquad
                       L(z)=E_R e^{z M_\alpha}\quad(z\in\mathbb C).
\]
\(L\) 为偶整函数，\(L(\bar z)=\overline{L(z)}\)。因 \(E|M_\alpha-\sigma|\le2\theta\)，沿实线段在两变量之间积分得
\[
          |L(z)-\cosh z|\le 2\theta |z| e^{|\operatorname{Re}z|}.   \tag{DA78}
\]
特别取 \(z_j=i\pi(j+1/2)\)，\(j\in\mathbb Z\)。存在绝对 \(c,C>0\)，对 \(\theta(1+|z_j|)\le c\) 的每个 \(j\)，以 \(z_j\) 为心、\(C\theta(1+|z_j|)\) 为半径的圆盘内，\(L\) 有且仅有一个零点，单重且纯虚。缩小 \(c\) 后，这些圆盘覆盖 \(|z|\le c/(2\theta)\) 中所有零点。事实上
\[
 |\cosh z|^2=\sinh^2(\operatorname{Re}z)+\cos^2(\operatorname{Im}z),
\quad e^{-|\operatorname{Re}z|}|\cosh z|
            \gtrsim\min(1,\operatorname{dist}(z,\{z_j\})).
\]
圆周上先取 \(C\) 大再取 \(c\) 小，用 DA78 和 Rouché 定理。纯虚由 \(z\mapsto-\bar z\) 对称及唯一性。圆盘外的排除用同一不等式。

均匀源 \(\alpha_x=1/V\) 时，第一对逐点源零点为
\(\pm i(\pi/2+O(\theta))/V\)。在第 17.1 节的物理空间盒上可同时追踪 \(\exp(c' b_1^9)\) 级别的零点。若直接读基本半迹，改用 \(f(v)=v\)，由 DA50、55 得
\(E|M_\alpha-\sigma|\le C(\delta_R+\theta)\)，因为在 \(T_{x_0}T_x\ge1/2\) 时 \(1-|T_x|\le\sin^2\phi_x\)。故此版仍有 DA78 及同样的零点结论，把 \(\theta\) 换成 \(C(\delta_R+\theta)\)。没有断言全平面零点定理。这里的复变量是外加绕时场强，裸耦合始终实且固定，时间仍是 DA54 的短圆。


## 19　独立的短圆证明，面积指数提高到 \(\sqrt s\)

这一节只用 F3、F41、普通正转移及 DA53 的有限迹代数，**独立于 DA1–3、48 和 DF 的分部**。短圆取
\[
       2\le R\le c_0 s^{1/4},\qquad
       D=2^{\lfloor\log_2(c_1\sqrt s/R)\rfloor},\qquad
       B_D=(D/R)^3,\qquad
       m_D=\min\{s/R,B_D\}.
\]
先选小的固定 \(c_1>0\)，再取充分小 \(c_0>0\)，故 \(D/R\) 可始终大于任一预先需要的绝对常数。空间下限如第 1 节，以 \(s\) 为 F 的参数时 \(N_i\) 可不足 \(2\lceil s^3\rceil\)，在 \(s\le2\beta\) 满足该条件。故本节可直接取 \(\beta/2\le s\le2\beta\)，或以 F 第 13 节的固定比区间版覆盖 \(s\le3\beta\)。根块起点仍取第 12.2 节的 \(n_i=\lceil4N_i/D\rceil\) 份。

**结论。** 对下述扭缝比，固定整数 \(R\) 是一个重要特例
\[
 \boxed{\quad
 e^{-2s N_2N_3}\ \le\ \frac{Z_{\rm tw}}Z\
            \le \min\{1,\ C n_1 e^{-c \sqrt s\, N_2N_3/R^4}\}.
 \quad}                                                         \tag{DA79}
\]
此式在上述整个 \(R\) 范围均成立。相应的反向转移和基本半迹满足
\[
 \begin{split}
  2e^{-2s N_2N_3}\le-\log\lambda_-
                     &\le e^{-c \sqrt s\, N_2N_3/R^4},\\
  P_R\{T_xT_y<1/2\}
                     &\le C e^{-c m_D}
              +C n_1 n_2 n_3 e^{-c \sqrt s\, A_{\min}/R^4}.
 \end{split}                                                       \tag{DA80}
\]
特别 \(R\) 固定时 \(m_D=s/R\) 对充分大 \(s\) 成立。若 \(s\asymp\log k,\ N_i\asymp k\)，则 DA80 的两点出错上端为 \(C_R k^{-\delta_R'}\)，某个固定 \(\delta_R'>0\)。这一步真实越过了每个固定的 \((\log k)^{-1}\) 幂。阈值 \(1/2\) 固定，未以这条概率代替 \(1-E T_xT_y\) 的上端。

### 19.1　由平均角改选中心号

宽 \(D\) 的空间根块乘整时间圆，取其中 \(D^3\) 个半开空间格点。若至少 \(99/100\) 的角在 \([0,\pi/6]\) 为好正，至少同样多在 \([5\pi/6,\pi]\) 为好负，否则为坏。根块中所有内部空间边均可读，所用面一并在闭带内。相邻根块好时必同号，因为在提升中公共点至少占一半。对于任意 \(l\) 个指定不同根块，原无源律和第 15.1 节未归一正测度都满足
\[
              P\{\text{指定根块全坏}\}\le e^{-c B_D l}.           \tag{DA81}
\]

用第 12.2 节的有界染色选出固定比例的间隔根块。先看其中一块 \(Q\)。若其中至少 \(1/200\) 的角在 \([\pi/6,5\pi/6]\)，称为第一类。对任意给定一批这样的不交块，费用至多 \(\exp(-c B_D\,\#\text{块})\)。确实 F3 可取 \(\gamma=3/10\)，对 \(W_R\) 有 DA50 的证明，误差 \(\delta_R=O(s^{-c})\) 已足够。此处只用其一致 Lipschitz 范数。DA51 对并集直接给结论。含扭缝时用第 15.1 节的酉因子 Hölder，无需先控制带扭分母。

否则两端区间各有至少 \(1/200\) 的格点。令 \(\bar\phi_Q\) 为这 \(D^3\) 点的平均角。由两两角差平方和、开立方 Poincaré 及逐列比较，
\[
 c D^3\le\sum_{x\in Q}|\phi_x-\bar\phi_Q|^2
  \le C D^2\sum_{xy\subset Q}|\phi_x-\phi_y|^2
  \le C D^2 R\!\sum_{p\in Q\times{\rm time}}\rho_p^2 .            \tag{DA82}
\]
中间和按最近邻无向空间边，最后只需每根边对应的 \(R\) 张时空面。逐列用对角时线的共轭比较，乘积距离至多各步距离之和，球面弧距由弦长的 \(\pi/2\) 倍上控。Poincaré 可从相邻点差沿三条坐标路相加，对端点取平均并用一维 Cauchy 得到。含扭缝时在根块的提升读相同不等式。故第二类每块必有上述面和至少 \(cD/R\)。

普通不交块上用 F41 及 Markov，第二类每块的指数至多
\[
          -c sD/R+C R D^3\le-c' s D/R\le-c'' B_D.
\]
第一步吸收只要 \(D^2 R^2/s\le c_1^2\)。第二步用 \(R\ge2\)。含扭缝时，先把第二类事件换成 DA82 末尾的面和下端，沿宽 \(D\) 的三轴按第 15.1 节用 DA53。若镜像后使用了相邻闭带，每轴每四带留一次，留下固定比例的互不相交事件，各自的半开点集由镜像带入。普通 F41 在该铺中同样适用，收回各次方根即可。选两类之一共至少一半，取并的 \(2^l\) 由足够大的 \(B_D\) 吸收，得 DA81。

由第 15.2 节反周期奇交数，扭缝上端为 \(C n_1 e^{-c B_D n_2n_3}\)。因
\[
                  B_D n_2n_3\asymp D N_2N_3/R^3
                             \asymp\sqrt{s}\,N_2N_3/R^4 ,
\]
得到 DA79。整个证明没有要求块内每一点都好。普通周期的两只根标签按第 12.3 节有异号或端块坏概率上端
\(C e^{-c B_D}+C n_1 n_2 n_3 e^{-c\sqrt s A_{\min}/R^4}\)。

### 19.2　把好号送回指定的单点

仅用普通无源原律。对任一指定块 \(Q\) 中指定的 \(x\)，取依次包含 \(x\) 的二进子立方，边长 \(1,2,\ldots,D\)。每一级子盒与父盒均值之差由父盒的一阶 Poincaré 不等式上控，父盒宽 \(d\) 的费用至多
\(C d^{-2}\sum_{uv\subset Q_d}|\phi_u-\phi_v|\)。
确实按三条坐标路逐段望远镜后，每条边最多出现 \(C d^4\) 次，父子点对有 \(\asymp d^6\) 对。因此存在确定非负权 \(w_e\)，
\[
 |\phi_x-\bar\phi_Q|\le \sum_{e\subset Q}w_e|\phi_u-\phi_v|,
 \qquad \sum_e w_e\le CD,\qquad \sum_e w_e^2\le C .
\]
最后一式按二范数三角不等式，每级 \(\lesssim d^{-1/2}\)。再逐列比较得非负面权 \(v_p\)，\(\sum v_p\lesssim RD,\ \sum v_p^2\lesssim R\)，左边至多 \(\sum v_p\rho_p\)。

对任意确定非负面权和 \(\lambda\ge0\)，F41 还有下列直接后果
\[
          \log E\exp(\lambda\sum_p v_p\rho_p)
            \le C\lambda s^{-1/2}\sum v_p
                      +C\lambda^2 s^{-1}\sum v_p^2.                \tag{DA83}
\]
令 \(a_p=\lambda v_p/\sqrt s\)。展开 \(\prod_p[1+(e^{\lambda v_p\rho_p}-1)]\)。每一非空子集的项先用
\[
  \sup_{r\ge0}(e^{a_p r}-1)e^{-r^2/12}\le C a_p e^{C a_p^2},
\]
再用 F41，故上端为该子集各 \(C a_p e^{C a_p^2}\) 之积。还原乘积并逐项取对数即得 DA83，不需要面之间独立。于是
\[
       P_R\{|\phi_x-\bar\phi_Q|\ge C RD/\sqrt s+u\}
                                  \le e^{-c su^2/R}.             \tag{DA84}
\]
减小固定 \(c_1\) 使第一项小于 \(\pi/100\)。好正块平均角至多 \(\pi/6+\pi/100\)，故此点未落入 \([0,\pi/4]\) 的好正块事件概率至多 \(e^{-c s/R}\)。负号同理。对两给定点用 DA81 后的根标签上端，得到 DA80 第二式。第一式由 DA80 第二式及 DA56 的转移论证，取 \(N_1\) 为 \(\exp(c'\sqrt s N_2N_3/R^4)\) 以内最大偶数。\(c_0\) 取小保证即使在 \(R=c_0 s^{1/4}\) 附近，端块误差也小于所需的固定常数。

### 19.3　固定短圆向物理空间尺度传递的强度

在 DA79–80 的范围，令
\[
       \theta_*=C e^{-c m_D}
               +C n_1 n_2 n_3 e^{-c\sqrt s A_{\min}/R^4}.
\]
第 16.1 节及 DA78 可直接将 \(\theta\) 换成 \(\theta_*\)，因为 DA84 对所选端点也给回到 \(\pi/4\) 以内的费用。若 \(m_D/L_s\to\infty\)，第 16.2 节把切盒宽取为 \(\lfloor e^{c' m_D}\rfloor\)，逐块先对全部坏根块取并，再按每点一只固定根块对 DA84 取并，故 DA71 可用 \(C e^{-c m_D}\)。DA72 中 \(D_\beta\) 随之可用 \(C e^{-c\inf m_D}\)，下确界在扩区取。即便不采用 DA1，DA72 证明在 \(a_\beta\) 处用 \(C\beta\) 的平凡斜率界，DA73 用 \(12s\) 的平凡标准差上端也足以保留固定 \(R\) 时的指数，只需缩小指数常数。

所以 \(R\) 固定、\(N_i\asymp k,\ s\asymp\log k\) 时，选定任意同号源或正中心硬约束的中心修正压强误差、按任一固定负幂宽裸区间平均的力差均方根都有某个 \(C_R k^{-\delta_R'}\) 的上端。源总强度 \(z\le k^{\delta_R'}\) 时，缩小 \(\delta_R'\) 后逐点力差也有这个量级，且均匀截幅源可追踪 \(k^{\delta_R'}\) 对复零点。这里的幂可能很小且依赖固定 \(R\) 和裸轨道上下端。它仍是选中心的空间效应，热宽 \(R/k\to0\)。对原真空与正物理宽热圆的差仍须按第 14.2 节区分。


## 20　把中心扭缝分散到多层的反向估计

还有一条可直接从原积分证明的上端。任意 \(R\ge2\)，同一原格，
\[
 \boxed{\quad
  0\le -\frac1{N_2N_3}\log\frac{Z_{\rm tw}}Z
       \le C s^{3/4}.
 \quad}                                                         \tag{DA85}
\]
只要单面二阶矩上端即成立。再采用第 8.3 节的无源空间标架，则在上式右边可取
\[
          C L_s^C\,\frac{s}{\min(\sqrt s,(sR)^{1/3})}.            \tag{DA86}
\]
故 \(R\) 固定时 DA79、85–86 给同一份每面积扭缝代价的下端 \(c_R\sqrt s\)，上端 \(C_R L_s^C s^{2/3}\)。这里用带随机色方向的**严格保 Haar**换元。

### 20.1　空间片的色方向

固定一层时间缝，记其起点片的空间边为 \(V_{xy}\)。取 \(l\ll\min_i N_i\)，在每个空间点 \(z\) 周围半径 \(2l\) 的立方各选一份仅依赖本片空间边的标架 \(G^z_x\)。假定对每根内部边有
\[
            E_R|1-G_x^z V_{xy}(G_y^z)^{-1}|^2\le d_l^2.           \tag{DA87}
\]
取 \(\chi_l(x-z)\) 为支撑在半径 \(l\) 的非负帽，平方和一，对相邻 \(x,y\) 有
\(\sum_z|\chi_l(x-z)-\chi_l(y-z)|^2\le C/l^2\)，例如格上三向三角帽相乘再归一。对各 \(z\) 取独立三维标准高斯 \(g_z\)，置
\[
     \xi_x=\sum_z\chi_l(x-z)\operatorname{Ad}_{(G_x^z)^{-1}} g_z ,
                   \qquad n_x=\xi_x/|\xi_x| .
\]
零点任填方向。给定该片后每只 \(\xi_x\) 都是标准高斯。令
\(\Delta=\xi_x-\operatorname{Ad}_{V_{xy}}\xi_y\)。先在高斯下取平方均值，再对原律取平均，用 DA87 得
\(E|\Delta|^2\le C(l^{-2}+d_l^2)\)。同样有
\[
             E|n_x-\operatorname{Ad}_{V_{xy}}n_y|^2
                          \le C(l^{-2}+d_l^2).                   \tag{DA88}
\]
确实先固定该片，左边的被积量至多 \(4|\Delta|^2/|\xi_x|^2\)。高斯正交分解 \(\Delta=B\xi_x+\eta\)，\(\eta\) 独立于 \(\xi_x\)，\(\|B\|_{\rm HS}^2+E_g|\eta|^2=E_g|\Delta|^2\)。用 \(E_g|\xi_x|^{-2}=1\)，再对该片积分即得。没有要求相邻盒的标架相容。

### 20.2　保测换元

把第一轴切口置于 \(N_1-1\) 到零。令 \(u_x=\pi\min(x_1/l,1)\)，视 \(n_x\) 为单位虚四元数，取 \(h_x=\cos u_x+n_x\sin u_x\)。只把时间缝上的时间边改为
\[
                      U_0(t,x)\longmapsto h_x U_0(t,x).
\]
对固定空间片和固定高斯种子，这是逐边 Haar 左乘。令 \(\eta_{xy}=-1\) 仅位于第一轴切口，余处为一。对涉及此缝的时空面，翻号后的新面弦距至多
\(\rho_p+\delta_{xy}\)，其中
\[
       \delta_{xy}=|h_x-\eta_{xy}V_{xy}h_yV_{xy}^{-1}|.
\]
这是比较两条正对角路径后左乘 \(h_x^{-1}\) 的三角不等式。跨切口时两端分别是 \(-1,1\)，故 \(\delta=0\)。其余只在至多 \(C lN_2N_3\) 张面上有变化，由 DA88 及 \(|u_x-u_y|\le\pi/l\)，有
\(E\delta^2\le C(l^{-2}+d_l^2)\)。纯空间面和其余时间面不动。记改后场为 \(U'\)，对原无源律及独立高斯用 Jensen，
\[
 \begin{split}
 -\log(Z_{\rm tw}/Z)
   &\le s E\{S^{\rm tw}(U')-S(U)\}\\
   &\le C s l N_2N_3\,(s^{-1}+l^{-2}+d_l^2).
 \end{split}                                                       \tag{DA89}
\]
这里用 \(E\rho_p^2\lesssim1/s\) 控制交项。两种选法如下。

* 在每个开空间盒，沿固定坐标次序从同一角点铺树规。相邻终点的两条树路加该边可用至多 \(C l\) 张空间面填充，因为只把一条单位边穿过其后的坐标段。逐面作三角不等式及 \(L^2\) 三角不等式得 \(d_l\le C l/\sqrt s\)。取 \(l=\lfloor s^{1/4}\rfloor\) 代 DA89，得 DA85。这条证明只调用 U5 的单面二阶矩。
* 取 \(l\) 为 DA4 无源终长 \(u\) 的小固定比例取整。第 8.3 节的单盒事件保证对每个指定片上的该开空间盒，除 \({\rm negl}\) 概率有精度 \(C h\) 的标架。只用其存在，不用读到的时间边。实际选择时在这份空间片上用固定可数稠密规变列，取第一份边误差 \(\le 2C h\) 的标架，找不到时用恒等规变，故可测并且只依赖该片。得到 \(d_l^2\le C h^2+{\rm negl}\lesssim l^{-2}\)。代回 DA89 得 DA86。单个盒的失败只按每边取期望，不对整片取并。

在 DA77 的长圆比较中，\(R\ge\sqrt\beta\) 时可据 DA86 把 \(D\) 换成
\(\Lambda_\beta\sqrt\beta/(RN_1)\)。故 \(w\ge1,\ \log N_1\ge c_0\beta\) 时有
\[
   \boxed{\quad
     \left\langle s^2|A_{\rm tw}-A_R|^2\right\rangle_I
        \le\frac{\Lambda_\beta}{\sqrt\beta\,R N_1}.
   \quad}                                                        \tag{DA90}
\]
只用 DA85 及 U2 也可在完整 \(w=\beta\) 裸段把分母中的 \(\sqrt\beta\) 换成 \(\beta^{1/4}\)，因为此时 DA77 的基准斜率误差 \(O_\delta(\beta^{-5/4+\delta})\) 已小于共同曲率 \(b_\beta\)。在 \(R,N_i\asymp k,\ \beta\asymp\log k\) 下，DA90 的均方根为
\(O((1+\log\log k)^C/[k(\log k)^{1/4}])\)。仍需按原几何先固定整数格、再作裸积分。


## 21　复算与依赖边界

从项目根目录运行

~~~sh
python3 -B math_tools/handoffs/2026-12-15/physical-audit149/check.py
python3 -I -B math_tools/handoffs/2026-12-15/physical-audit149/check.py
~~~

[check.py](check.py) 仅用 Python 3 标准库，输入在文件内，无随机数、网络或文件写入。两次冷运行各通过 **54,210 项**确定性检查，主要是整数与有理数的有限等式、不等式和分段幂次。计数为程序中逐项断言次数。

* DF6、DA53 在整数矩阵上核对奇周期余步、多根非自伴带和剩余整步数。DF14 的一份非平坦低维迹为 \(-1808/44415\)，确认迹项不能整体丢弃。DA11–14 核对非对角 Schur 平方、非自伴点逆压缩和重复指标乘子。
* DA15–21 用单张开方格在四根非交换四元数边上做二阶截断级数，直接组装点边矩阵。协方差迹和三根收缩的一次项均为零，二次项分别为 \(24104110904/8120352471\) 与 \(-263110137249711104/564154396389137449973\)。DF42–44 的两份非零高斯配对值为 \(-634/875,-123912/21875\)。
* DA40–45 先指定极小点再反算输入，在 \(\lambda_0=8,\ b=64\log2\) 时将指数化为二的整数次幂，以 \(2/3\le\log2\le3/4\) 夹住 Hessian。尺度检查逐区间检查幂次折点及其邻域。DA65 有限链取 \(e^h=1+1/N\) 和倒数，检测首阶极限的间距。
* DA55、66 在 \(4\times3\times3\) 的粗环面枚举两种界面位置的全部 \(2^9\) 组合并添入有气泡的样本，逐分量核对相邻基本方格与贯穿圈的奇偶性。DA66、74–75 另用扭缝矩阵及 \(3\times2\) 的二维离散中心群全部 \(2^{12}\) 份场，检查标号移动、根迹、导数和条件概率。DA69–73、78 以小型三值中心对称测度核对响应和误差。
* DA79–84 用边长到 32 的立方逐层核对角均值、路径重数、非负权的一范和平方和。DA85–90 用非交换四元数核对两条面路、跨缝的零失配、三角帽及幂次。离散对照只核对所列代数或计数。没有用离散模型代替原 \(SU(2)\) 律，也没有把有限检查当作解析证明的形式化验证。

审查时可先取 DA53、第 19 节及 DA85，这条短证明不需要第 3–10 节的新定标。较长链依次为 DA7、DA9、DA28、DA31、DA37、DA46 与 DA1–3。特别应核对 DA11 的正平方、DA17–21 的两根同时求导、DA27 的整高斯奇项、DA43 的截断散度与 DA53 的原周期分母。DA76 只依赖 U 的原场比热证明和 F41，DA90 再用 DA1、DA86。物理限序、未完成的冷端目标和三类对照按第 14.2 节。
