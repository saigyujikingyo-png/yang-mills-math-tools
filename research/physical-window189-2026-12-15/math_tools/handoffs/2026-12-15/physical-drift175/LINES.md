# 两条预解式流线上只收经平滑后的相对速度

ED76–102。沿 [SF1–4](../physical-shift174/FAMILY.md)、[SF16–25](../physical-shift174/CROSSING.md) 的指定原格。以下只需 [ZR1–5](../physical-zero173/CURRENT.md)、[BT1–11](../physical-bath171/PIN.md) 及 [RT108](../physical-return171/PATH.md)。压强、比热和总作用的不同峰可以完全不受控。第 5 节附加 [TT51](../physical-trace172/LAYER.md) 的相位估计以降低空间费用。全篇不将副本结论倒推到两份。

## 1　以行程自身作单位

\(n=N+1\ge4\) 为偶数，每步仍在所有真份上均匀重配，同名预定整色，真亏损为 \(1-\Gamma_m^{(n)}\)，\(m=m_A\)。选出两份被测场 \(U,U'\)，留下 \(s=N-1\) 份储备，储备中的 \(Z_1\) 是读反对称表时的实际第二份。记
\[
 B=sV/256,\quad r=\sqrt B,\quad Y=\beta S,\quad
 D=\beta^{-1/2}d,\quad H_0=D_\rho^* D,\quad P_t=e^{-tH_0}.
 \tag{ED76}
\]
本页 \(B\) 为储备胞数，与 [ED4](BOARD.md) 的矩阶参数无关。公平符号 \(\sigma\) 下 \(b=\sigma_A\)，从 \(U\sim\rho\) 出发，记 \(\gamma=(\sigma,U)\)。令
\[
 \begin{split}
 W&=\sqrt m\,D P_1(1+mH_0)^{-1}b,\quad q=\sqrt m\,D_\rho^* W,\\
 \dot X_t&=\sqrt m\, W(X_t),\quad X_0=U,\quad
 j_t=\exp(-\int_0^t q(X_\tau)d\tau),\qquad y_\gamma(t)=Y(X_t),\\
 I_\gamma&=\int_0^1 j_t(\xi(t) q(X_t)-\dot\xi(t))\,b(X_t)\,dt .
 \end{split}                                                    \tag{ED77}
\]
\(0\le t\le1\) 是无量纲线参数，\(\xi\in C_c^\infty(0,1)\) 固定非负且积分为一。本页 \(y_\gamma\) 未除 \(\sqrt{V/256}\)。ZR2–5 给
\[
 |q|\le2,\quad e^{-2}\le j_t\le e^2,\quad
 E_U j_t F(X_t)=E_\rho F,\quad \int_0^1 |W(X_t)|^2\,dt\le2,
 \quad |I_\gamma|\le C_\xi,\quad E_{\sigma,U} I_\gamma\ge1/8-o(1).
 \tag{ED78}
\]
最后一式因 \(E_U I_\gamma=\langle b,q\rangle\)。星号律用 SF16–18 所用 \(I_\gamma^{(a)}\) 的平方归一，其中 \(I_\gamma^{(a)}\) 将 ED77 最后一项的 \(b(X_t)\) 换为 \(P_a b(X_t)\)，\(0<a\le1\) 固定。按换元和谱演算
\[
 E_{\sigma,U}|I_\gamma^{(a)}-I_\gamma|^2
       \le C E_\sigma\|P_a b-b\|^2
       \le C p_h(1)=O(1/X),\qquad h=e_A .
 \tag{ED79}
\]
特别，两种星号律的全变差趋零。下端的数值估计可先用未平滑的信号。

给任意连续 \(y\)，记 \(d(y)=r+\operatorname{osc}_{[0,1]}y\)。取固定 \(K\ge1\)，定义
\[
 \mathscr E_a(y)=\inf_{\substack{z\in H^1(0,1)\\
                              \|z-y\|_\infty\le a}}
                           \int_0^1|\dot z|^2dt,\qquad
 \mathscr R_K=\{\gamma:\mathscr E_{Kr}(y_\gamma)\le K^2 d(y_\gamma)^2\}.
 \tag{ED80}
\]
**结论。** 对 \(N\gtrsim L^2\) 的同一序列，任意固定 \(K\) 有
\[
 \boxed{\quad
 \Pr_*(\mathscr R_K)^2
     \le C_K\big[1-\Gamma_m^{(N+1)}+p_h(1)+(1+m)e^{-c B}\big] .
 \quad}                                                         \tag{ED81}
\]
因此亏损趋零会强迫对每个固定 \(a_0>0\)
\[
 \frac{\mathscr E_{a_0 r}(y_\gamma)}
                 {(r+\operatorname{osc} y_\gamma)^2}
                   \longrightarrow+\infty\quad\text{依星号概率}.
 \tag{ED82}
\]
任意固定上端的事件均被充分大 \(K\) 的 ED80 包含即可。对单调匀速的漂移或有限个斜率与总幅度成比例的一般漂移，左边一致有界，幅度可以任意大。式中没有 \(\log m\) 的加费。只用 \(\log m=o(V)\) 消去余项。若进一步采用第 5 节，ED82 在 \(N\gtrsim L^2\beta^{-3/2}\) 已成立。

## 2　实际亏损控制两份上的分层变分

按 BT1–3 以 \(Y(U)+Y(U')\) 作中心变量，\(c_l=l r,\ |c_l|\le A_0 B\)，权为 \(w_l\)，\(Z_l\mu_l=w_l\rho^2\)。特别
\[
 0<w_l\le1,\quad \sum_l w_l\le C,\qquad
 w_l\ge\exp\!\left[-\kappa(Y(U)+Y(U')-c_l)^2/B\right].
 \tag{ED83}
\]
写 \(D^{(2)}\) 为两个被测场的全梯度，\(f(U,U')=b(U)\)，\(v=b(U)-b(Z_1)\)，并置
\[
 \mathcal L_\sigma=
 \inf_{(g_l)}\sum_l E_{\rho^2} w_l
                \big(|f-g_l|^2+m|D^{(2)}g_l|^2\big).
 \tag{ED84}
\]
可按光滑实函数取下确界。由 BT4 和 RT108，
\[
 \mathcal L_\sigma\le C\left[
  (1+L^2/s)\left\{\langle v,(1-T_n^m)v\rangle+
                              (1+m)e^{-cB}\right\}+p_b(1)\right].
 \tag{ED85}
\]
为避免混淆 BT4 的两个读法，明确说明这里的 \(k=2\) 且负读数在储备。对每个 \(l\)，[RT23](../physical-return171/RETURN.md) 中储备位移只动时间边，\(\bar v_l-f=-\int b(Z_1)\chi(Z)d\rho^s\) 与两被测场无关。故在 BT8 对每个 \(\delta U_l\) 的内积里都恰好为零。BT9 首行对任意 \(v-u\) 成立，次行及 BT10–11 完全不读 \(v\)。这就把 BT4 对 \(f\) 的结论原样传给这个 \(v\)，常数可吸收 \(|v|\le2\)。未将真实第二份的标签换成条件平均作为观测量。

再取 \(H_l=(D^{(2)})^*_{\mu_l}D^{(2)},\ R_t(x)=tx/(1+tx)\)。ED84 是 \(\sum_l Z_l\langle f,R_m(H_l)f\rangle_{\mu_l}\)。由 \(R_m\le e^{-x}R_m+2R_1\) 及 \(R_m\le (1+L^2/s)R_{m/(1+L^2/s)}\) 即可用 BT4。剩余 \(R_1\) 的所有变分同取 \((1+H_0)^{-1}b(U)\)，由 ED83 上端得 \(Cp_b(1)\)，与 RT108 相同。最后 [SH6](../physical-shell169/DUAL.md) 逐轨道成立，所以
\[
 E_\sigma\langle v,(1-T_n^m)v\rangle
          =\langle Jh,(1-T_n^m)Jh\rangle\le C(1-\Gamma_m^{(n)}).
 \tag{ED86}
\]

## 3　两条曲线的联合方向

在 ED80 的线上可选取 \(z=z_\gamma\)，使 \(D_\gamma=\operatorname{osc} z>0\) 且
\[
 \|z-y_\gamma\|_\infty\le (K+2)r,\qquad
                         \|\dot z\|_2\le C_K D_\gamma .
 \tag{ED87}
\]
先取 ED80 的极小解，以最小 \(\int z^2\) 破同分，见第 4 节。若 \(\operatorname{osc}z\ge r\)，用 \(d(y_\gamma)\le(2+2K)\operatorname{osc}z\)。否则换为 \(z(0)+rt\)。所有选择均可测。

每条这样的线另取 \(\eta_\gamma\in H^1_0(0,1)\)，使
\[
 J_\gamma=\int_0^1 j_t\eta_\gamma(t)\dot z(t)\,dt\ \ge D_\gamma/2,
 \qquad
 \|\eta_\gamma\|_\infty+\|\dot\eta_\gamma\|_2\le C_K .
 \tag{ED88}
\]
取最早的极小点及极大点，按先后定向，区间的有向指示函数与 \(\dot z\) 配对为 \(D_\gamma\)。以两端各长 \(\varepsilon\) 的线性斜坡截到零，含区间端点等于零或一时仍如此。由 ED87，区间长至少 \(C_K^{-2}\)，误差至多 \(\sqrt{2\varepsilon}C_K D_\gamma\)。取充分小的固定 \(\varepsilon\)，再除 \(j_t\)，即得 ED88，因 \(|\dot j_t|\le2j_t\)。

固定 \(\sigma\)，在 \(U,U'\) 上独立取两线，写下标 \(1,2\)，各自时间 \(t,u\)。只取
\[
 E=\{\gamma_1,\gamma_2\in\mathscr R_K,\ D_1\le D_2\},
 \qquad \Lambda=\mathbf1_E\,I_1/D_2 .
 \tag{ED89}
\]
在 \(E\) 外整体取零。不要把两个时间变量锁在同一时刻。对每个起点对，参数方形内的场
\[
 \mathcal V=\dot z_2(u)\partial_t-\dot z_1(t)\partial_u,\qquad
 \mathcal V[z_1(t)+z_2(u)]=0,\qquad
                 \operatorname{div}_{t,u}\mathcal V=0
 \tag{ED90}
\]
恰好杀掉两条近似作用之和。令 \(\chi_l(t,u)\) 指示 \(c_l\) 为离这个和最近的中心，并列取较小者。因 \(Y\le12\beta V,\ s\gtrsim L^2\beta^{-3/2}\) 时 \(\beta/s\to0\)，沿所用序列不碰中心截断，ED83 给
\[
 \sum_l\chi_l=1,\qquad
 \chi_l(t,u)>0\ \Longrightarrow\
                w_l(X_t,X'_u)\ge e^{-\kappa(2K+9/2)^2}.
 \tag{ED91}
\]
标签沿 \(\mathcal V\) 在分部意义下不变。先把最近中心的阶梯指示换成和变量上的有界光滑函数，ED90 和一维绝对连续链法则即成立。再逐点有界收敛，跳点按指定并列值作单侧逼近即可。两条速度各只由另一个时间微分，未使用 \(z''\)。同样，\(\Lambda\) 和各线的整段选择都在固定起点后才分部。

记 \(\varphi_1=\xi,\ \varphi_2=\eta_{\gamma_2}\)，
\[
 J_i(t_i)=j_{i,t_i}\varphi_i(t_i),\qquad
 R_i=-\partial_{t_i}J_i=j_{i,t_i}(\varphi_i q_i-\dot\varphi_i),
 \quad P=J_1J_2,\qquad
 S=R_1 J_2\dot z_2-J_1\dot z_1 R_2 .
 \tag{ED92}
\]
此处 \(J_i(t_i)\) 是函数，ED88 中 \(J_{\gamma_i}\) 是积分。对任意光滑 \(g_l\)，方形上的分部给
\[
 \iint \chi_l S g_l(X_t,X'_u)
           =\iint \chi_l P\,\mathcal V[g_l(X_t,X'_u)] .
 \tag{ED93}
\]
边界因两个 \(\varphi_i\) 消失。把 \(g_l\) 换成被测 \(f=b(X_t)\) 并先对 \(l\) 求和时，只用 ED92 左面的代数，无须求 \(b\) 的导数。因为 \(\int R_2=0\)，得到 \(\iint S f=I_1 J_{\gamma_2}\)。故
\[
 \begin{split}
 \tfrac12 A_\sigma
 &\le E_{U,U'}\Lambda \iint S f\\
 &=E_{U,U'}\Lambda\sum_l\iint\chi_l
                  \big\{ S(f-g_l)+ P\,\mathcal V[g_l]\big\},
 \qquad A_\sigma=E_{U,U'}\mathbf1_E I_1^2 .
 \end{split}                                                      \tag{ED94}
\]
右面全在 \(X_t,X'_u\) 处。按 ED78、87、88 和变量分离，每个所选起点对都有
\[
 \begin{split}
 \iint \Big[|S|^2+|P|^2
         \big\{|\dot z_2|^2|W(X_t)|^2+
                     |\dot z_1|^2|W(X'_u)|^2\big\}\Big]
                  \le C_K(D_1^2+D_2^2)\le 2C_K D_2^2 .
 \end{split}                                                      \tag{ED95}
\]
第一项只需 \(\|R_i\|_2\le C_K,\ \|J_i\|_\infty\le C_K\)。乘 \(\Lambda^2\) 再积分，至多 \(C_K A_\sigma\)。余下的平方正好是 \( |f-g_l|^2+m|D^{(2)}g_l|^2\)。以 ED91 换成 \(w_l\)，再用 ED78 的两次独立换元。Cauchy 及取下确界给 \(A_\sigma\le C_K\mathcal L_\sigma\)。这是有序对上逐对除较大行程，无须在行程的对数尺度上再挑一档。

对给定 \(\sigma\)，两线同律且独立，因此
\[
 A_\sigma\ge C_\xi^{-2}E_{U,U'}\mathbf1_E I_1^2 I_2^2
       \ge (2C_\xi^2)^{-1}
                   (E_U\mathbf1_{\mathscr R_K} I_\gamma^2)^2 .
 \tag{ED96}
\]
并列只会增加下端。再在 \(\sigma\) 上 Jensen，用 ED78–79、85–86 即得 ED81。证法未使用两份被测场之间的重新配对来同步参数时间。参数方形仅在 ED84 的变分下端出现。


## 4　有限速度证书与穿越时间

对任意 \(a>0\) 与连续 \(y\)，取二等分网 \(t_i=i2^{-j}\)，\(0\le i\le n_j=2^j\)，写 \(y_i=y(t_i)\)、\(h_i=t_{i+1}-t_i\)。有精确对偶
\[
 \begin{split}
 E_j(a)&=\min_{|z_i-y_i|\le a}
                    \sum_{i<n_j}\frac{(z_{i+1}-z_i)^2}{h_i}\\
 &=\max_{p_i\in\mathbb R}\left[
 2\sum_{i<n_j}p_i(y_{i+1}-y_i)
  -\sum_{i<n_j}h_i p_i^2
  -2a\sum_{i=0}^{n_j}|p_{i-1}-p_i|\right],\quad p_{-1}=p_{n_j}=0,\\
 &\hspace{28mm} E_j(a)\ \uparrow\ \mathscr E_a(y).
 \end{split}                                                    \tag{ED97}
\]
逐区间用 \(d^2/h\ge2pd-hp^2\) 再对障碍盒取线性最小值给弱对偶。最优 \(z\) 取 \(p_i=(z_{i+1}-z_i)/h_i\)，一阶极小条件恰是 \(z_i\) 使 \((p_{i-1}-p_i)z_i\) 在第 \(i\) 个区间最小，因此相等。端点项也须计入。把离散最优解作线性插值，若能量有界则由 Cauchy 一致 \(1/2\)-Hölder，弱 \(H^1\) 紧性及一致收敛子列给连续约束和极小解。反向限制任意连续可行解到网点，能量不增。任意连续 \(y\) 可一致逼近到误差小于 \(a\)，所以极小值有限。

为作可测选择，先将能量加 \(\delta\int z^2\) 严格凸化。在每个二等分网以上述插值计算积分，唯一极小解连续依赖有限个 \(y_i\)，因盒端点连续移动且目标连续。先让网细，前段紧性及任意可行解在网上的插值逼近给唯一连续问题的极小解。再令正有理 \(\delta\downarrow0\)，回到原极小解中 \(\int z^2\) 最小者，仍唯一。全程只用可数个极限。极值点取最早者也可测。每一张有限网都给下证书。要证一条线的上端，可给一条折线和 \(y\) 的网间模连续性，勿把未控制的网间尖峰漏掉。

还有一个只看停止段的推论。取 \(\tau_0=0\)，在每段首次满足
\[
 |y(\tau_{i+1})-y(\tau_i)|=2r
\]
时重置，未到即止。连续性保证每条有限线只有有限个完整段。用折线连完整段，尾部取常数，每段两函数相差至多 \(4r\)。故
\[
 \mathscr E_{4r}(y)\le
                  \sum_{\text{完整段}}\frac{4r^2}{\tau_{i+1}-\tau_i}.
 \tag{ED98}
\]
结合 ED82，在亏损趋零的反设中必须
\[
 \boxed{\quad
 \frac{\sum_{\text{完整段}}(\tau_{i+1}-\tau_i)^{-1}}
      {(1+\operatorname{osc} y_\gamma/r)^2}
                  \longrightarrow+\infty\quad\text{依星号概率}.
 \quad}                                                         \tag{ED99}
\]
这是逐线的必要条件，非极大值的另一种记号。若完整段数记为 \(k\)，有 \(k\ge\operatorname{osc}y/(2r)-2\)，但不必逐条接近这个下端。ED99 要求复穿多或速度集中。譬如 \(k\le C(1+\operatorname{osc}y/r)\) 且每段长度至少 \(c/(1+\operatorname{osc}y/r)\) 的线不能占固定星号质量。对线性上升后下降的孤峰，若高 \(D\gg r\)、上升宽 \(w\to0\)，任一带内近似的速度平方至少 \((D-2a)_+^2/w\)，所以本结论容许这一支继续存在。

## 5　两被测份共用同一格相位

先前 ED85 是不需相位的独立版本。以下采用 [TT51–61](../physical-trace172/LAYER.md) 的原时长、点规不变、格距和真号假设。令 \(d_*=\beta^{-3/2}\)，\(\epsilon=\exp(-cV/\beta^{25})\)。则可换为
\[
 \boxed{\quad
 \mathcal L_\sigma
 \le C\left[(1+(L^2/s)(d_*+m^{-1}))
       \{\langle v,(1-T_n^m)v\rangle+\epsilon\}
                                     +p_b(1)\right].
 \quad}                                                         \tag{ED100}
\]
这里说明从 TT51 的一被测份改为两被测份所需的全部变化。被测梯度、球乘积和点规群均取两个不相交的副本。用同一个 \(4^4\) 胞位置 \(x\)，以 \(\alpha=1,2\) 作额外行标。相位 \(P_\theta\) 在两份均乘相同系数。未加层的力取列 \(F=(f_1,f_2)\)，加层的 Hessian 为
\[
 M_l=\alpha_l\operatorname{diag}(M_1,M_2)
                      +\kappa_l F F^\top,\qquad
 a_\theta=M_0^{-1/2}F^\top P_\theta u,\quad M_0=V/256 .
 \tag{ED101}
\]
\(\alpha_l,\kappa_l\) 用 TT51 的定义，以 \(B=sM_0\) 作分母。\(u=\sqrt m\,D^{(2)} e^{-H_l}(1+mH_l)^{-1} f\)，这里 \(f=b(U)\) 仍为读数。按 \(\sum_l Z_l\) 计范数，记 \(\mathcal B_m=\sum_l Z_l\langle f,e^{-H_l}R_m(H_l)f\rangle_{\mu_l}\)。要估计的是 **两份相加** 的 \(a_\theta\)，这正是 RT19 对 \(k=2\) 的定义。分开求两个零模的绝对值会丢失秩一项的符号。

* TT52–54 的谱估计由 BT5 给出。截断 \(\Xi\) 取各份 TT19 的积，异常概率按并集及 BT3。\(H=D^{(2)}u\) 含混合块，坏行列截断仍对全梯度作 TT53 的一次分部。每份有自己的小盒和矩阵 \(G,B_\nu,E\)，取直和。TT4 对每个额外列逐一用，TT8 对固定列数半径 \(s_0\) 邻行，至多 \(C(1+s_0)^4\) 行，包括另一份同坐标的边。点规约束对两份分别成立，混合块的相应 \(HG\) 甚至为零。TT54 的 \(p\) 取块对角，\(|(I-p)F|^2\) 为两项之和。乘子平方归一后，TT55 仍是同一列 \(F\) 的五项，局部三槽和 \(\operatorname{diag}(M_1,M_2)\) 非零元只在单份固定邻域。特别 \(\kappa_l \operatorname{diag}(M_1,M_2)(F^\top u)\) 的范数至多 \(C\|a_0\|/s\)，其余全局余项如 TT55 只付 \(C\sqrt{(\mathcal B_m+\epsilon)/B}\)。故 TT56 保留 \(\|a_0\|^2/s^2\)。
* TT57 取相同的细格平面波，远近按起点的**格距**定义，与是否同份无关。平均相位差给混合块同一远距下端。Parseval 先按坐标合并两份，平方只多二倍。TT58 锚点及 TT25 同样先按行合并有界个分量，两份的大盒界分别由各自的 \(\Xi\) 保证。相位与两份所有局部算子的交换均逐份计算。
* TT9–11 的局部矩阵、修正向量及试量按直和计算，配置微分及粗 Laplace 在两份上全取。跨份局部矩阵导数为零。带权分部仍用共同 \(\alpha_l\)，唯一全局矩阵余项是 TT59，其中 \(F^\top u\) 和 \(F^\top P_\theta b_{\rm rot}\) 都为两份之和，\(b_{\rm rot}\) 表 TT9 的修正向量。零频 \(F^\top b_{\rm rot}=\sum_i f_i^\top R_i f_i\ge0\)，所以 TT60 原样吸收，非零频用两行合并后的 TT25。因而
\[
 L^2\|a_0\|^2+\sum_{\theta\ne0}\omega_\theta^{-1}\|a_\theta\|^2
 \le C L^2(d_*+m^{-1})(\mathcal B_m+\epsilon).
 \tag{ED102}
\]
  这里 \(R_i\) 是各份 TT9 中的正算子。局部项只读本份时，另一个场留下作参数。涉及 \(H^\top P_\theta b_{\rm rot}\) 的项则使用包含混合块的 TT58，不能按单份导数截断。

最后在 BT9 用 \(k=2\) 的 RT19 原空间量，保留 RT31 第二行的不带导数项，按 TT61 取真实时间等于 \(m\)。ED102 给 ED100，负读数的常列仍由 ED85 前同一论证消去。由于 \(m\gg L^2\)，对 \(N\gtrsim L^2 d_*\)，只需在 ED81 将 \((1+m)e^{-cB}\) 换为 \(\epsilon\)，于是 ED82、99 也在此档成立。未把 \(s=0\) 纳入比较，亦不对 \(N=1\) 使用该档。

