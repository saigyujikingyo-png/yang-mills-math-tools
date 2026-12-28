# 按单份预解式的流线分配作用层

2026-12-17，狄拉克路 ZR1–16。沿 [共同输入](../physical-stride168/INPUT.md)、[原律有限时比较](../physical-trace172/README.md)。各向同性基本 \(SU(2)\) Wilson，正边概率 Haar，单位三球，实部半迹，正面各一次，四边同为 \(L,\ 8\mid L,\ V=L^4,\ \beta\to\infty,\ \beta=O(\log L)\)。写
\[
 Y=\beta S,\quad \rho=e^{-Y}/Z,\quad D=\beta^{-1/2}\nabla,\quad
 f=DY,\quad \delta=D_\rho^*,\quad H=H_0=\delta D,\quad P_t=e^{-tH}.
 \tag{ZR1}
\]
缩放标架的速度分量对应 \(\beta^{-1/2}v_e U_e\)。一形式用 \(P_t^{(1)}=e^{-tH_1}\)。原核始终用同名边、预定整色。所有标量只在单份原律上计算。这里先给一路短证，可不使用后文逐胞的换元和换位子估计。

## 1　硬号改取实符号，时长仍由整表决定

\(h=e_A,\ m=m_A,\ p_h(m)=\langle h,(1-P_m)h\rangle\ge1/4\)，\(m\) 是首次达到阈值的整数。只用 [DK15](../physical-dirac170/SHELL.md)、[LY24](../physical-layer172/RETURN.md) 所给 \(m\gg L^2,\ \log m=o(V),\ p_h(1)=O(1/X)\)。令 \(\sigma_j\) 独立取 \(\pm1\) 等概率，\(b=\sigma_A\)，对该实标量取
\[
 g=P_1(1+mH)^{-1} b,\quad W=\sqrt m\,Dg,\quad
 q=\sqrt m\,\delta W=P_1 b-g,\quad Q=\langle b,q\rangle.
 \tag{ZR2}
\]
有 \(|b|\le1,\ |q|\le2,\ \|W\|^2\le1,\ 0\le Q\le1\)。[RT32](../physical-return171/TIME.md) 给 \(E_\sigma Q\ge1/8-o(1)\)。另有
\[
 E_\sigma p_b(1)=p_h(1),\qquad
 E_\sigma\mathcal D_k(Jb)=\mathcal D_k(Jh),\qquad
 \Pr_\sigma\{Q\ge1/16,\ p_b(1)\le X^{-1/2}\}\ge c_0>0.
 \tag{ZR3}
\]
最后一式在充分晚时由前两种均值和 Markov 得。称花括号内的符号为有效符号。\(Jb=b(U)-b(Z)\)，\(\mathcal D_k(v)=\langle v,(1-T^k)v\rangle\)。这里先取原两份 \(T\)，本页的分层式也可用 [BT4](../physical-bath171/PIN.md) 的偶数 \(n=N+1\) 份核。各符号共用原先的 \(m\)。

## 2　一段长度为一的确定性流

给定 \(U\sim\rho\)，在这**一份**原场上走
\[
 \dot X_t=\sqrt m\,W(X_t),\quad X_0=U,\qquad
 j_t=\exp\!\left(-\int_0^t q(X_v)\,dv\right),\quad 0\le t\le1 .
 \tag{ZR4}
\]
取缩放切向量，即 \(d\varphi(X_t)/dt=\sqrt m\,\langle W,D\varphi\rangle(X_t)\)。有限格上光滑场完备。\(j_t\) 是相对 \(\rho\) 的正向雅可比，由 \({\rm div}_\rho(\sqrt m W)=-q\)。因此
\[
 e^{-2}\le j_t\le e^2,\quad E_\rho j_t F(X_t)=E_\rho F,\quad
 \int_0^1 |W(X_t)|^2 dt=g(X_1)-g(X_0)\le2 .
 \tag{ZR5}
\]
第三式来自 \(g\) 的方向导数。流线参数 \(t\) 无量纲，不等于原扩散时间、(29) 次数或物理热长。

固定非负光滑 \(\xi\) 紧支撑于 \((0,1)\)，\(\int\xi=1\)。每条流线可看整段再标记 \(l\)，或整条丢弃。记 \(E_l\) 为起点的标记事件，互不交，\(\varepsilon=\Pr(\text{丢弃})\)。设
\[
 u_l(X)=\int_0^1 \xi(t)\mathbf1_{E_l}(X_{-t}(X))\,dt,\quad
 q_l(X)=\int_0^1(\xi(t)q(X)-\xi'(t))\mathbf1_{E_l}(X_{-t}(X))\,dt .
 \tag{ZR6}
\]
这里 \(X_{-t}\) 是逆流。逐场 \(\sum_l u_l\le1,\ \sum_l|q_l|\le C_\xi\)。在弱意义有
\[
 \sqrt m\,\delta(u_lW)=q_l,\quad
 \left\|q-\sum_l q_l\right\|_1\le C_\xi e^2\varepsilon,\quad
 \left\langle b,\sum_l q_l\right\rangle\ge Q-C_1\varepsilon .
 \tag{ZR7}
\]
确实对试验 \(\varphi\) 积分 \(\int \xi j_t\,d\varphi(X_t)/dt\)，先固定起点和标记，分部后用 ZR5。因 \(\xi(0)=\xi(1)=0\)，两端没有项。按被丢弃的起点同算即得第二式。此处关键是能对完整流线作决定，换元后的标记无需可微。

## 3　仅用总作用的简短判据

取 \(M_0=V/256,\ B=NM_0\)，中心 \(c_l=l\sqrt B,\ |c_l|\le A_0 B\)，层权 \(w_l,\mu_l,Z_l,H_l\) 完全按 [BT1–3](../physical-bath171/PIN.md)。定义轨道上的数
\[
 C_{\rm tot}(U)=\min_l\int_0^1
   (1+|W(X_t)|^2)\exp\!\left(\kappa (Y(X_t)-c_l)^2/B\right)dt .
 \tag{ZR8}
\]
\(\kappa\) 是 BT2 的固定常数。可直接用同式 \(w_l^{-1}\) 替换指数，得到较小费用。若 \(C_{\rm tot}\le R\) 则保留该线，取最小化的标记，并列取最小下标。由 ZR5–6 的 Jensen 及 BT2，令 \(\varepsilon_R=\Pr(C_{\rm tot}>R)\)，则
\[
 \sum_l E_\rho w_l^{-1}(|q_l|^2+|u_lW|^2)\le C R .
 \tag{ZR9}
\]
事实上 \(\psi(z)\le\kappa z^2\)，移回起点后只多 \(\|\xi\|_{C^1}^2 e^2\) 的固定倍。任意试量 \(v_l\) 给
\[
 Q-C_1\varepsilon_R
 \le \sum_l\big(\langle b-v_l,q_l\rangle
                 +\sqrt m\langle Dv_l,u_l W\rangle\big)
 \le C\sqrt R\left[\sum_l E_\rho w_l
           (|b-v_l|^2+m|D v_l|^2)\right]^{1/2}.
 \tag{ZR10}
\]
在每个有限格先用光滑逼近。取下确界得正算子 \(R_m(x)=mx/(1+mx)\) 的分层表。由 [RT108](../physical-return171/PATH.md)，
\[
 \mathcal B_m=\sum_l Z_l\langle b,e^{-H_l} R_m(H_l)b\rangle_{\mu_l}
 \ge cR^{-1}[Q-C_1\varepsilon_R]_+^2-Cp_b(1).
 \tag{ZR11}
\]
这一步只用同一个原预解式。层内最优解无需与 \(g\) 接近。

由 [TT61](../physical-trace172/LAYER.md) 得
\[
 \boxed{\quad
 \mathcal D_k(Jb)\ \ge\
 \frac{c R^{-1}[Q-C_1\varepsilon_R]_+^2-Cp_b(1)}
 {1+k^{-1}[m+(L^2/N)(1+m d_*)]}-Ce^{-cV/\beta^{25}},
       \quad d_*=\beta^{-3/2}.
 \quad} \tag{ZR12}
\]
此式要求 \(b\) 点规不变，且 \(k\) 是原核真实整数步。也可直接用 RT109 保留层内空间费用。ZR12 在 \(k=m\) 的空间分母没有自动消掉。若正比例有效符号通过 ZR8，固定两份可取 \(k\ge m(1+L^2d_*)\)，或在 \(k=m\) 取 \(N\ge C L^2d_*\)。下面把真实 \(k=m,N=1\) 的空间问题一同放回流线，见 [逐胞定理](LIFT.md)。

## 4　零动量只付原力沿流的有向原函数

定义 \(a_x(W)=\sum_{x(i)=x} f_i W_i\)，其中 \(x(i)\) 将正边起点分给 \(4x+\{0,1,2,3\}^4\)，\(x\in\mathbb T=(\mathbb Z/(L/4))^4\)。\(\widehat a\) 使用 \(M_0^{-1/2}\) 酉归一。则
\[
 {Y(X_t)-Y(X_0)\over\sqrt B}
     =\sqrt{m/N}\int_0^t\widehat a(0,X_v)\,dv .
 \tag{ZR13}
\]
对实 \(a_0(t)=\widehat a(0,X_t)\)，记 \(a_{0,k}=\sqrt2\int_0^1 a_0(t)\sin(\pi kt)\,dt\)。余弦系数分部，端点正弦为零。于是有精确的最小平方
\[
 \min_{c\in\mathbb R}\int_0^1\frac{(Y(X_t)-c)^2}{B}\,dt
        =\frac mN\sum_{k\ge1}\frac{|a_{0,k}|^2}{\pi^2 k^2}.
 \tag{ZR14}
\]
这一步保留了正负两向的相消。仅凭平方均值不能控制 ZR8 的指数。

若仅有单份判据，允许把 ZR8 的最小值换成相对**时间均值** \(c=\int Y(X_t)dt\) 再就近取格。由 [SH34](../physical-shell169/SHELL.md)，\(E e^{Y/2}\le C^{6V}\)，ZR5 与 Jensen 给
\[
 \Pr\{\int Y(X_t)\,dt>A_0B-\sqrt B\}\le C e^{-cB}
 \tag{ZR15}
\]
（\(A_0\) 取足够大）。就近取格在平方内至多多一个固定常数并增加指数系数一倍。真实 \(Y(X_0)\) 的集中性无所需。举例，给光滑 \(z_n:[0,1]\to\mathbb R\)，支撑在距 \(0,1,1/2\) 各 \(e^{-2\kappa n^2}\) 内，峰值 \(n\) 并在三个点都取到。则
\[
 \sup |z_n|=|z_n(0)|=|z_n(1)|=n,\qquad
 \int_0^1 e^{\kappa z_n^2}\,dt\le 1+4 e^{-\kappa n^2}.
 \tag{ZR16}
\]
此例只说明积分和端点、极大值的逻辑区别，设附加密度有界。若 \(|W|^2dt\) 恰集中在峰处，必须支付 ZR8 的额外权。未将此例当作 Wilson 流线或证明 ZR8 在原史上一致有界。
