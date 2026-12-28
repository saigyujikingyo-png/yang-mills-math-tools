# 两个真实试验速度直接相乘，控制原扩散的总作用二阶差

2026-12-17，TD15–30。沿 [TD1–14](LOCAL.md) 和 [共同输入](../physical-stride168/INPUT.md)。令 \(h=e_A\)，\(m=m_A\) 为 \(p_h(v)=\langle h,(1-P_v)h\rangle\) 首次达到 \(1/4\) 的整数。使用原支上的 \(p_h(1)=O(1/X),\ m\gtrsim XL^2\log X,\ \beta\to\infty,\ \beta=O(\log L)\)。[RT83–95](../physical-return171/SMOOTH.md) 给 \(\log m=O(\sqrt\beta L^3)\)。全部上端只需要这个档的时间。设 \(d_*=\beta^{-3/2}\)。

## 1　结论及直接数值

令 \(U_v\) 是生成元 \(-H\) 的平稳单份辅助扩散。新得
\[
 \boxed{\quad
 \frac{E|Y(U_m)-Y(U_0)|^2}{m V d_*}
           \le C(1+L^2d_*)\,\mathcal L_m .
 \quad} \tag{TD15}
\]
对所有 \(0\le v\le m\) 换左边分子的 \(m\) 为 \(v\) 仍成立。没有按真换号条件取样。若只取 \(A(U_m)\ne A(U_0)\) 的条件二阶矩，最多多四倍。没有假设比热上界、各层间的已知转移概率或作用两端同窗。这里也没有 \(1/X\)、首步平滑或稀有壳余项。关键是删去一个指定号方向，消掉真实反对称配对的第二个信号。

单由 [TT20](../physical-trace172/PHASE.md) 积分，TD15 左边有常数上端。现在如果它在子列上有正下端，原核恰在 \(m_A\) 的亏损至少是 \(c/(1+L^2d_*)\)。若只知 \(\mathcal L_m\to0\)，TD25 仍可用实际两张非零动量表判别。两条都是同一裸点上原单份函数的检验。

## 2　速度的相对距离矩

给任意单份实列 \(a\)，可含常列，记
\[
 \begin{gathered}
 R_m(H)=mH(1+mH)^{-1},\quad q_a=P_1R_m(H)a,\quad
 W_a=\sqrt m\,DP_1(1+mH)^{-1}a,\quad Q_a=\langle a,q_a\rangle,\\
 C_a=Dy\cdot W_a,\qquad B_a=\|C_a\|^2,\qquad G_a=\mathcal G(W_a).
 \end{gathered}\tag{TD16}
\]
这里 \(C_a\) 是除以 \(\sqrt B\) 后的零格动量，\(G_a\) 没有零格动量。对 \(Q_a>0\) 写 \(b_a=B_a/Q_a,\ g_a=G_a/Q_a\)。

有任意预定有限阶 \(d\) 的一致上端
\[
 \begin{split}
 &\sqrt m\,\delta W_a=q_a,\qquad
   \|q_a\|^2+\sum_{j=0}^d\{\|D^j W_a\|^2+m\|D^jH_1W_a\|^2\}\le C_d Q_a,\\
 &\sum_{i,j}\ell_{ij}^2\sum_{r=0}^d
               \|D^r(D_j W_{a,i})\|^2\le C_d Q_a,\qquad
 \sum_{j=1}^d\|D^j C_a\|^2\le C_d L^{-2}Q_a .
 \end{split}\tag{TD17}
\]
\(\ell_{ij}\) 为起点最短格距加一。混合 Hessian 用缩放协变槽。固定阶有序右架换算只添同边联络。首行由 [OD9](../physical-order166/README.md) 保留部分热流，再作谱演算。若对含 \(H_1\) 的项保留半单位，平方乘子对 \(Q_a\) 的比是 \(x^2/(1+mx)\)。这一比在无穷远没有上界。为此在该项只留四分之一单位给 OD9，余比 \(x^2 e^{-x/2}/(1+mx)\le C/m\)。

第二行首项是 [ZR36–38](../physical-zero173/WEIGHT.md) 的无权相对版。逐步核对如下。精确梯度上 \(\langle W_a,H_1W_a\rangle=\|\delta W_a\|^2\le Q_a/m\)。对四个最小空间相位各取正负，外微分给相位差平方乘 Hessian 平方。联络主项不变，势只在共面根间给 \(O(1/L^2)\|W_a\|^2\) 的差。相位差平方和下端为 \(c(\ell_{ij}-1)^2/L^2\)，且 \(m\ge L^2\)，故有零阶距离矩。升阶时在 \(D(H_1W_a)\) 的方程中保留两个原槽。主项为粗 Laplace，Hessian 势最多平移一槽至共面边，权比有界。单独乘 \(W_a\) 的三槽源及曲率乘力只在原两槽邻近时出现。与 \(\ell^2 D W_a\) 配对后得到下一阶。反复微分时每个新系数保持有限邻接，低阶项由同样的带权上端控制。右端 \(\|\ell D^{r+1}H_1W_a\|^2\le C_r L^2Q_a/m\)，用首行。这里不使用 \(a\) 的上确界。

最后一项对每个固定导数槽 \(j\)，用
\[
 B^{-1}\left|\sum_i D_j(f_i W_{a,i})\right|^2
   \le \frac{\sum_i\ell_{ij}^{-2}}B
           \sum_i\ell_{ij}^2|D_j(f_i W_{a,i})|^2,\qquad
 \frac{\sum_i\ell_{ij}^{-2}}B\le C L^{-2}. \tag{TD18}
\]
任意更多导数放在同一个和式内。若指定槽击中力，只余固定邻域，否则用 TD17 的距离矩和 SH12 消去未微分力。更高阶击中力的槽各只在固定邻域，指数与常数不依格长。这证明 TD17。

再专取 \(a=h,y\)。有
\[
 c\le Q_h\le1,\qquad
 c\le Q_y\asymp 1+E|y(U_m)-y(U_0)|^2,\qquad
 E C_y=Q_y/\sqrt m .
 \tag{TD19}
\]
第一项由 \(Q_h\ge(p_h(m)-p_h(1))/2\)。最后一项由分部。中项先看 \(H\) 对 \(y\) 的谱测度。它的一阶矩 \(E|Dy|^2=(72V-12E Y/\beta)/B\asymp1\)，因
\(HY=|f|^2-72V+12Y/\beta\)，而 [SH34](../physical-shell169/SHELL.md) 给 \(E Y\le C V\)。二阶矩 \(\|Hy\|^2\le C\) 由一次散度上端及 \(|D^2y|_{\rm HS}\le C\)。所以在某个固定 \([0,R]\) 上一阶矩仍有正下端，且 \(e^{-x}mx/(1+mx)\ge c_R x\)。得 \(Q_y\ge c\)。再用
\[
 Q_y\le p_y(m)\le 2 Q_y+2 p_y(1),\qquad
 p_y(1)\le E|Dy|^2,\quad
 2p_y(m)=E|y(U_m)-y(U_0)|^2 .
 \tag{TD20}
\]
这些比较没有测任何裸参数导数。

按 [TT69](../physical-trace172/LAYER.md) 的未分层原律相对界，
\[
 b_h+b_y\le C d_*,\qquad g_h+g_y\le C L^2 d_* .
 \tag{TD21}
\]
两个读数都满足 TT69 的点规不变条件。对 \(y\) 先除 \(C\beta\sqrt V\)，再乘回去。指数余量 \(C\beta^2 V e^{-cV/\beta^{25}}\) 仍由 TD19 吸收。仅由 \(B_y\ge Q_y^2/m\) 及 TD21 也有 \(Q_y\le C m d_*\)。下文先保留各项实测值。

## 3　恢复式 (29) 的反对称信号

在原 \(M\) 维系数空间取 \(P\) 为 \(E C_h\) 的正交补投影，零向量时取恒等。置 \(b=Ph\)。由于 \(Q_{z^\top h}\le\sum p_j z_j^2\)，
\[
 Q_b\ge Q_h-\max p_j\ge c,\qquad
 E C_b=0,\quad B_b\le B_h,\quad G_b\le G_h,\quad
 \mathcal D_m(Jb)\le C\mathcal L_m .\tag{TD22}
\]
投影不需要读任何双份路径。取 TD13 中的 \(W=W_b,\ R=W_y\)。令 \(g=\sqrt m\,\delta A\)。恰有
\[
 g=C_y(Z)q_b(U)-C_b(U)q_y(Z),\qquad
    \langle Jb,g\rangle=Q_b Q_y/\sqrt m .
 \tag{TD23}
\]
因 \(E q_a=0\)，只有第一项留下。第二个潜在贡献是 \(\langle E C_b,E[b q_y]\rangle=0\)。没有丢同号对角概率。由两份初始独立、TD14、17，
\[
 \begin{split}
 \|g\|^2+\mathcal N(A)
     &\le C\{B_y Q_h+B_h Q_y+L^{-2} Q_h Q_y\},\\
 \mathcal G_\Sigma(A)&\le 2(B_y G_h+B_h G_y).
 \end{split}\tag{TD24}
\]
尤其导数未碰到标量系数时保留实际平方 \(B_y,B_h\)。若至少有一次碰到该系数，可用 TD17 的 \(L^{-2}\)。没有多份重配中的独立第三份可供冻结。代 TD12、22 得
\[
 \boxed{\quad
 \frac{Q_y}{m}
 \le C\,\mathcal L_m
     \big[L^{-2}+ b_y(1+g_h)+ b_h(1+g_y)\big].
 \quad} \tag{TD25}
\]
这给 TD15。若按另一个辅助时长 \(k\) 观察实际核，直接把 TD24 中 \(\mathcal N,\mathcal G_\Sigma\) 的费用乘以 \(m/k\)，保留 \(\|g\|^2\) 的两项 \(b_h+b_y\)。因此
\[
 \frac{Q_y}{m d_*}
 \le C\,\mathcal L_k\left[1+\frac m k(1+L^2 d_*)\right] .
 \tag{TD26}
\]
这里从 TD22 只需要 \(\mathcal D_k(Jb)\le C\mathcal L_k\)。并未用 \(k\) 重新定义 \(m\)。

## 4　两个进一步的删支条件

若沿一条子列 \(Q_y\ge\eta m d_*\)，\(\eta>0\) 固定，且 \(\mathcal L_m\to0\)，则
\[
 g_h+g_y\ \ge\ c_\eta/\mathcal L_m .\tag{TD27}
\]
因此只要 \(g_h+g_y\) 有界，此种极大响应支已经得到固定正下降。这只需两张原单份表。把它们的非零频费用相对于各自 \(Q\) 相加为 \(\mathcal J\)。由 TD17、SH12 和 Parseval，未加逆频权的两表总量至多常数。因此取 \(C_\eta\) 充分大时
\[
 \sum_{0<\omega_\theta\le C_\eta\mathcal L_m}\!
   \frac1{\omega_\theta}
    \left(\frac{E|\widehat{a(W_h)}(\theta)|^2}{Q_h}
          +\frac{E|\widehat{a(W_y)}(\theta)|^2}{Q_y}\right)
     \ge c_\eta'/\mathcal L_m . \tag{TD28}
\]
如果去掉 \(H>\delta\) 的场谱部分，至多再损失 \(C/\delta\)。确实对 \(D_j a(W)\) 取锚 \(x(j)\)，用 [RT141](../physical-return171/PHASE.md) 和 TD17–18 的带权和得 \(\sum_{\theta\ne0}\omega_\theta^{-1}\|D\widehat{a(W)}(\theta)\|^2\le C Q\)。故在 \(\delta=C'_\eta\mathcal L_m\) 上仍能保留一半。空间频率在粗格计，场谱用单份 \(H\)。这只限定了剩余障碍的位置。

另外令 \(r_L=\sqrt{m V d_*}\)。在 \((1+L^2 d_*)\mathcal L_m\to0\) 时，TD15 给出
\[
 \sup_{v\le m}\Pr\{|Y(U_v)-Y(U_0)|>\eta r_L\}\to0,\qquad
 \frac{E\int_0^m |Y(U_v)-Y(U_0)|^2\,dv}{m r_L^2}\to0 .
 \tag{TD29}
\]
第一行的上确界在概率外。由 [JX61](../physical-coupled175/FREQUENCIES.md) 的首末逃逸支若仍成立，沿真失配条件律必须同时有
\[
 \frac{|Y(U_m)-Y(U_0)|}{\sqrt V}\longrightarrow\infty,\qquad
 \frac{|Y(U_m)-Y(U_0)|}{r_L}\longrightarrow0
                       \quad\text{依概率} .\tag{TD30}
\]
所以最大允许二阶量级的逃逸已排除，慢到任意程度的逃逸尚未排除。相反，如果有正比例的两端同窗，本页也没有单靠 TD29 排除中途又回来的尖峰。下一步 [两条线](LINES.md) 使用总作用之和的局部校准，在真正两份上对付这类路径。
