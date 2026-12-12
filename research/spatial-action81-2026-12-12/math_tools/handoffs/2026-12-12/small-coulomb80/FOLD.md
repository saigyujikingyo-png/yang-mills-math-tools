# 最近中心改变时的一份共同斜率

用 [BALL](BALL.md) 的 \(u_z,b\) 和 [SUPPORT](SUPPORT.md) 的 \(l_i,\delta,\sigma,r_0\)。令 \(g_y(X)\) 为方向 \(i\) 的第 \(y\) 条平行圈，有 \(M=V/m\) 条，取
\[
  \bar u_z(X)=M^{-1}\sum_y u_z(g_y(X)),\qquad
              s_X=\min(\pi,\min_z\bar u_z(X)).                     \tag{B16}
\]
先对同一个中心平均，再取最小值。所有坐标都是规范不变的全局 \(P\)-Lipschitz 函数。对于 \(z\ne z'\) 有
\(\bar u_z+\bar u_{z'}\ge2\pi\)，由 (B2) 逐圈得到。

## 1　双活跃区的整行估计

使用 [第 79 轮 OUTER (A18)](../small-coulomb79/OUTER.md) 的真磁弦和短步截断，
\[
      \|R_X\|,\ \|R_Y\|,\ \operatorname{dist}(X,Y)=\|\xi\|\le\delta,
                         \qquad Y=e^\xi X .
\]
各平行圈在共轭搬回之后与固定基圈 \(g=g_0(X)\) 相距至多 \(P\delta\)，由逐面换序。故
\[
     |\bar u_z(X)-u_z(g)|\le P\delta,\qquad
                           |s_X-s(g)|\le P\delta.                  \tag{B17}
\]
设 \(s_X>r_0\)。存在只依赖本行 \(X\) 的向量 \(\nu_X\)，使
\[
 \boxed{
 \begin{split}
   |s_Y-s_X|&\le|\nu_X\cdot\xi|+P\delta^2/s_X,\\
   \|\nu_X\|&\le1/l_i,\qquad \|C_X\nu_X\|\le P\delta/s_X .
 \end{split}}                                                       \tag{B18}
\]
这里所有保留的 \(Y\) 同用该向量。

令 \(A\) 是在 \(X\) 处使 \(\bar u_z\) 最小的一个中心，\(r=\bar u_A(X)\)。若 \(r>\pi+P_0\delta\)，其中 \(P_0\) 压过所有上述 Lipschitz 常数，则 \(s_X=s_Y=\pi\)，可取 \(\nu_X=0\)。其余情形取
\(\nu_X=\nabla\bar u_A(X)\)。由 (B17)，每条圈及整段步上的 \(u_A\) 都介于 \(s_X/2\) 与 \(\pi+\varepsilon_0\) 之间。故由 (B4)，二阶余项至多 \(P\delta^2/s_X\)。每条轴边的梯度是以该边为起点的整圈上右平凡化的 \(\nabla u_A\) 除以 \(M\)，这是边积的微分与类函数不变性。各线互不共享边，故
\(\|\nu_X\|^2=m/(M b^2)=1/l_i^2\)。
横向相邻两轴边的速度用面上横边搬回后，两圈只差一条面带，梯度之差至多 \(P\delta/s_X\)，由 (B4) 及伴随等变性。反向边额外的整面伴随搬运至多另付 \(P\delta\)，得 (B18) 的 \(C_X\) 界。这与 [OUTER (A19)](../small-coulomb79/OUTER.md) 的整圈微分一致。

若 \(r\le\pi\)，有
\(|s_Y-r|\le|\bar u_A(Y)-r|\)。
确实当 \(s_Y\ge r\) 时由最小值直接得到。当 \(s_Y<r\) 且改由另一中心 \(B\) 达到时，
\(\bar u_A(Y)\ge2\pi-s_Y\)，于是
\(\bar u_A(Y)-r\ge r-s_Y\)。仍由 \(A\) 达到时为等式。Taylor 即得 (B18)。

若 \(r>\pi\) 且 \(s_Y<\pi\)，仅需处理 \(Y\) 由另一个中心 \(B\) 达到最小的情形。设
\[
 e_A=\bar u_A(X)-\pi,\quad e_B=\bar u_B(X)-\pi,\quad
 H=\bar u_A+\bar u_B-2\pi .
\]
则 \(0<e_A\le e_B\le P\delta\)。由 (B17) 和 (B4)，\(H\ge0\) 且在 \(X\) 的 \(1/P\) 邻域有二阶导数界 \(P\)。沿负梯度单位方向走长度 \(\sqrt{H(X)/P}\) 并用二阶展开，得到
\(\|\nabla H(X)\|\le P\sqrt{e_B}\)。因此
\[
   \pi-s_Y
    \le \nu_X\cdot\xi-e_B+P\sqrt{e_B}\,\delta+P\delta^2
    \le \nu_X\cdot\xi+P\delta^2 .
\]
若仍由 \(A\) 达到最小值，直接展开 \(\bar u_A\)，取绝对值即可。由此证明 (B18)。即使本行 \(s_X=\pi\)，也允许在估计中保留 \(\bar u_A\) 的非零斜率。

## 2　保留整条截能作用

令 \(\kappa=(h^2/V)^{1/3},\ E=\kappa E_{\mathfrak{su}(N)}\) 为慢真空首项，\(q=E+w,\ w\ge0\)。在 \([r_0,\pi]\) 上定义
\[
 W(t)=U_i(t)-h^{7/10}-h^{47/50}/\sin(t/2),\qquad
       (\pi-t)/P\le W'(t)\le P(\pi-t).                             \tag{B19}
\]
由 (B14) 及 \(h^{47/50}/r_0^2=h^{1/150}\)，导数界成立，且 \(W\ge U_i/2\)。
若 \(q\ge W(\pi)\) 取 \(a\equiv0\)。否则在 \(q\le W(r_0)\) 时取 \(t_q=r_0\)，在其余情形取 \(W(t_q)=q\)，记 \(c_q=\pi-t_q>0\)。定义
\[
 a(v)=\begin{cases}
 0,&v\le t_q,\\
 l_i\sqrt2\displaystyle\int_{t_q}^v
         \min\left(\sqrt{W(t)-q},\,
                      \dfrac{W(t)-q}{c_q h^{1/4}}\right)\,dt,
                                      &t_q<v\le\pi .
 \end{cases}                                                       \tag{B20}
\]
则在 \(t_q<t\le\pi\) 上，包括 \(\pi\) 处的左导数，
\[
 \begin{split}
 |a'(t)|&\le P\sqrt t,\qquad
      \operatorname{Lip} a'\le P h^{-1/4},\qquad
      \frac{a'(t)^2}{2l_i^2}\le W(t)-q,\\
     2a(\pi)&\ge S_i(q)-P h^{7/10}.
 \end{split}                                                       \tag{B21}
\]
末式包括 \(a\equiv0\) 情形。导数界因 \(W'\le P c_q\)，且第一分支生效时 \(W-q\ge c_q^2 h^{1/2}\)。若 \(t_q=r_0\)，并不要求导数越过 \(r_0\) 后连续。

核对末式。删去两头的作用丢失至多 \(P r_0^{3/2}=P h^{7/10}\)。用
\(\sqrt{U_i-q}-\sqrt{(W-q)_+}\le(U_i-W)/\sqrt{U_i-q}\)
于 \(U_i>q\)。常数部分的积分用 (B14) 的 \(T_i(q)\le T_i(0)\)。另一部分若非空，以
\(X=t(2\pi-t),\,A=\pi^2,\ a_0=\max(r_0(2\pi-r_0), F_i^{-1}(q))\)
换元，得
\[
 \int_{\{r_0\le t\le\pi,\ U_i>q\}}
       \frac{dt}{\sin(t/2)\sqrt{U_i(t)-q}}
 \le P\int_{a_0}^A
         \frac{dX}{X\sqrt{(X-a_0)(A-X)}}
     =\frac{\pi P}{\sqrt{Aa_0}} .
\]
费用至多 \(P h^{47/50}r_0^{-1/2}=P h^{53/75}\)。第二分支生效时
\(c_q(t-t_q)/P\le W(t)-q\le c_q^2 h^{1/2}\)，由 (B19) 的积分得到第一步。故丢失的长至多 \(P c_q h^{1/2}\)，高至多 \(P c_q h^{1/4}\)，总费用 \(P h^{3/4}\)。这证明 (B21)，且费用对所有 \(w\ge0\) 统一。转折点可任意接近势顶。

## 3　原边核上的对称倾斜

置 \(\phi(X)=a(s_X),\ \mathcal A=\{\phi>0\}\)，
\(\Lambda=e^{-F_0}\)，\(B_h\) 为 [TRANSFER (1002)](../small-flat71/TRANSFER.md) 的一步 Wilson 核。则
\[
 \boxed{\quad
 \|1_{\mathcal A}B_h(X,Y)\cosh((\phi(X)-\phi(Y))/h)
                          1_{\mathcal A}\|
      \le \Lambda\exp(-E-w-c h^{7/10}).
 \quad}                                                            \tag{B22}
\]
这里按积分算子取范数。确实当两端均在 \(\mathcal A\) 时，由 (B18) 和 (B21)，
\(\zeta=a'(s_X)\nu_X\) 给出
\[
 \begin{split}
   |\phi(Y)-\phi(X)|&\le |\zeta\cdot\xi|+
                 P(\delta^2/\sqrt{s_X}+h^{-1/4}\delta^2),\\
   \|C_X\zeta\|&\le P\delta/\sqrt{s_X},\qquad
        \tfrac12\|\zeta\|^2\le W(s_X)-q .
 \end{split}
\]
相对 [CURVATURE (C2)–(C3)](../small-coulomb77/CURVATURE.md)，唯一新增的标量对数费用至多
\(P h^{-1/4}\delta^2/h=P h^{73/100}\)。故以该页同一正权估计保留核的行和，再用 (B13) 和 (B17)，对数上端为
\[
    -F_0-E-w-h^{7/10}-h^{47/50}/\sin(s_X/2)
                     +P\{h^{73/100}+h^{24/25}/s_X\}.
\]
此处 \(s(g)\ge r_0/2\)，换回 \(s_X\) 只多付 \(P\delta\) 并把分母改变至多固定倍数。由 Schur 检验得保留核的结论。其余核在 (C1) 后的范数界为
\(\exp(P-c h^{-1/50})\)，因为 \(\phi\) 全局 \(P\)-Lipschitz。非空时 \(w\le\max U_i\le CV\)，尾项可按相对误差吸收，得 (B22)。

令 \(\mathcal B\) 是 [CENSOR 第 1 节](../spatial-centre79/CENSOR.md) 中一样的比较核，包含相同 Hessian 的忠实价、局部提升停用价和大步标记，\(\ell_0\) 为各自物理首值。则 (B22) 右端可换成
\[
                   \ell_0 e^{-w-c' h^{7/10}} .                    \tag{B23}
\]
理由是保留域内未标记价格的相对逐点对数差为 \(O_*(h^{49/25})\)，其余步同上。由 [REDUCE (12)](../spatial-shape72/REDUCE.md) 及 CENSOR，\(\ell_0=\Lambda\exp(-E+O_*(h^{4/3}))\)。标记用 [TWIST (14)–(15)](../spatial-clock77/TWIST.md) 时，阈值取充分大的 \(P_2(L)(1+|\log h|)\)，使标记差除以 \(\ell_0\) 后的对称倾斜核范数至多 \(h^{10}e^{-1-\max_i\max U_i}\)。这只要求 \(P_2\) 压过电半价吸收 \(\operatorname{Lip}(\phi)\) 所需的平方、全表尺寸与 \(\max_i\max U_i\)，可对三轴及所有 \(w\) 一次选定。
