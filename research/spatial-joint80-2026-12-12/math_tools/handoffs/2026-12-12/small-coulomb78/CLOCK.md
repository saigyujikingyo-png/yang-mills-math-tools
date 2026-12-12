# 按实际能量配对扭转热迹

本页限 \(SU(2)\)。采用 [第 77 轮 PAIR](../spatial-clock77/PAIR.md) 的全部约定，包括真实原转移 \(B\) 和可选的 [TWIST (14)](../spatial-clock77/TWIST.md) 大步标记 \(B^+\)，任意固定忠实表示的单面 Hessian 配平到基本表示。记其一为 \(\mathcal B\)，物理首值 \(\ell_0\)。固定 \(h\to0,\ 4\le L_i\le L=h^{-o(1)},\ \kappa=(h^2/V)^{1/3},\ E=\kappa E_0\)，\(E_0\) 为基本度量慢真空。\(O_*\) 允许乘 \(L,1+|\log h|\) 的固定多项式，\(P(L)\) 仅含 \(L\)。由 [PAIR (20)](../spatial-clock77/PAIR.md)，
\(-\log(\ell_0/\Lambda)=E+O_*(h^{4/3})\)，其中 \(\Lambda=e^{-F_0}\)。

对每一轴 \(i\)，用 [CONVEX (C15)–(C16)](CONVEX.md) 的
\[
   U_i(t)=2\Phi_i(2t),\qquad c_i=\sqrt V/L_i,\qquad
   S_i(q)=c_i\int_0^\pi\sqrt{2(U_i(t)-q)_+}\,dt,\qquad
   T_i(q)=c_i\int_{\{U_i>q\}}\frac{dt}{\sqrt{2(U_i(t)-q)}}.
\]
取 \(\chi\ne1\)，在 \(\mathcal I_\chi=\{i:\chi_i(-1)=-1\}\) 中选最长轴 \(i_*\)。以下下标 \(*\) 只指该轴，\(S_*(q)=S_{i_*}(q),\ T_*(q)=T_{i_*}(q)\)。由 [第 76 轮 ORDER (O5)](../small-coulomb76/ORDER.md)，若 \(L_i\ge L_j\)，对每个 \(q\ge0\) 都有
\[
              S_i(q)\le (L_j/L_i)^{3/2}S_j(q).                    \tag{C17}
\]
确实 \(U_i\le (L_j/L_i)U_j\)，减 \(q\) 后取正部仍保留相同倍数，弧元比为 \(L_j/L_i\)。所以每个能量都可取同一条最长被检测轴。

## 1　按势顶距离调整开启段

固定轴并省略其下标。取 \(r_0=h^{7/15}\)。在 \([r_0,\pi/2]\) 用
\[
       W(t)=U(t)-h^{7/10}-h^{47/50}/\sin t,\qquad q=E+w,\quad w\ge0 .
\]
则 \(W\ge U/2\)。由 \(U(t)=F(t(\pi-t))\) 和 [CONVEX (C8)](CONVEX.md) 之后的 \(F'\) 界，
\[
    (\pi/2-t)/P(L)\le W'(t)\le P(L)(\pi/2-t).                       \tag{C18}
\]
这里 \(h^{47/50}/r_0^2=h^{1/150}\)，且 \(\cos t\le\pi/2-t\)。
若 \(q\ge W(\pi/2)\)，取 \(a_w\equiv0\)。否则，令 \(t_q=r_0\) 当 \(q\le W(r_0)\)，其余情形取 \(W(t_q)=q\)，并令 \(b=\pi/2-t_q>0\)。在 \(0\le v\le\pi/2\) 上取
\[
 \begin{split}
  a_w(v)&=0 \qquad(v\le t_q),\\
  a_w(v)&=c_i\sqrt2\int_{t_q}^{v}
     \min\left\{\sqrt{W(t)-q},\,
              \frac{W(t)-q}{b h^{1/4}}\right\}\,dt
                            \qquad(v>t_q).
 \end{split}                                                       \tag{C19}
\]
第二分支使斜率在开启位置有统一的局部变化界。当 \(b\) 很小时，(C18) 使同段 \(W'\) 至多 \(P(L)b\)。所以即使转折点极靠近势顶，也有
\[
  |a_w'(t)|\le P(L)\sqrt t,\qquad
  \operatorname{Lip}_{(t_q,\pi/2)} a_w'\le P(L) h^{-1/4},\qquad
        \frac{a_w'(t)^2}{2c_i^2}\le W(t)-q
                          \quad(t_q<t<\pi/2).                      \tag{C20}
\]
确实第一分支被选时 \(W-q\ge b^2 h^{1/2}\)，第二分支的分母固定，跨连接处连续。只在两端同为活跃点时使用斜率的 Lipschitz 界。

给出对所有 \(w\ge0\) 一致的比较
\[
             2a_w(\pi/2)\ \ge\ S_i(E+w)-P(L)h^{7/10}.              \tag{C21}
\]
先只看 \(W\) 的精确正部根号。端点删去的作用至多 \(P(L)r_0^{3/2}\)。对 \(U>q\) 用
\(\sqrt{U-q}-\sqrt{(W-q)_+}\le (U-W)/\sqrt{U-q}\)。
常数项 \(h^{7/10}\) 的积分只需 \(T_i(q)\le T_i(0)\)。
另一个项需要
\[
 \int_{\{r_0\le t\le\pi/2,\ U(t)>q\}}
       \frac{dt}{\sin t\,\sqrt{U(t)-q}}\ \le\ P(L)r_0^{-1/2}.
\]
若 \(q\ge F(A)\)，积分为空。否则置 \(X=t(\pi-t),\ A=\pi^2/4,\ a=\max\{r_0(\pi-r_0),F^{-1}(q)\}\)。由 \(F'\ge1/P(L)\)，积分上端为
\[
   P(L)\int_a^A\frac{dX}{X\sqrt{(X-a)(A-X)}}
            =\frac{\pi P(L)}{\sqrt{Aa}} .
\]
故此项仅付 \(P(L)h^{53/75}\)。最后，对 (C19) 选中第二分支的区域，有 \(W-q\le b^2h^{1/2}\)，而 (C18) 给
\(W(t)-q\ge W(t)-W(t_q)\ge b(t-t_q)/P(L)\)。
故其长至多 \(P(L)b h^{1/2}\)，高度至多 \(P(L)b h^{1/4}\)，总损失 \(P(L)h^{3/4}\)。若 \(a_w\equiv0\)，只有前两项比较。这样证得 (C21)，没有 \(w\) 乘余项。

## 2　真谱配对

以 [第 77 轮 FRAME](../small-coulomb77/FRAME.md) 的平均绕圈角 \(b_i(X)\) 定义 \(s=\min(b_i,\pi-b_i)\)，取 \(\phi=a_w(s)\)。在 \(a_w(s)>0\) 的双活跃区，实对称倾斜核满足
\[
    \left\|1_{\{\phi>0\}}\mathcal B(X,Y)
       \cosh((\phi(X)-\phi(Y))/h)\,1_{\{\phi>0\}}\right\|
                 \le\Lambda e^{-E-w-c h^{7/10}} .                  \tag{C22}
\]
为核对其所需的尺度，用 [第 77 轮 SCHUR (S3)–(S8)](../small-coulomb77/SCHUR.md) 的同一最近平坦点、同一正权及 \(\delta=h^{99/100}\)。其中 (S3) 的斜率平方半数由 (C20) 控在 \(W(s)-E-w\)。在 (S4) 先只对两端的 \(s\) 用 (C20)，此步的二阶余量至多
\(P(L)h^{-1/4}\delta^2/h=P(L)h^{73/100}\)。
余下的整圈角微分误差仍乘 \(a'_w(s)\le P(L)\sqrt s\)，故 (S4) 中含 \(\|z\|\) 的项及其吸收完全不变。保留 \(\cosh\) 使穿过 \(b_i=\pi/2\) 也可只用 \(|s(X)-s(Y)|\le|b_i(X)-b_i(Y)|\)。于是 (S8) 的行对数上端改为
\[
       -F_0-E-w-h^{7/10}-h^{47/50}/\sin s
                     +P(L)(h^{73/100}+h^{97/100}/s).
\]
当活跃段非空时 \(w\le\max U_i\le CV\)，故域外极小尾仍可按相对 \(e^{-w}\) 吸收。其余忠实表示及标记的核比较与 [PAIR 第 1–2 节](../spatial-clock77/PAIR.md) 相同，因实际 \(\|\nabla\phi\|^2\le 2\max U_i\le CV\)，[TWIST (15)](../spatial-clock77/TWIST.md) 对此权适用。取充分大的固定标记阈值常数即可。(C22) 由此成立。

记平凡和 \(\chi\) 物理扇区的正本征值分别除以 \(\ell_0\) 后为 \(p_j,q_j\)，按非增排列，自 \(j=0\) 开始，缺项补零。此处 \(q_j\) 是谱值，区别于上面的能量 \(q\)。置
\(w_j=-\log\max(p_j,q_j)\)，同为零的项略去。则有
\[
  \boxed{\qquad
       |p_j-q_j|
        \le\exp\left(
          \frac{-S_*(E+w_j)+O_*(h^{7/10})}{h}\right).
       \qquad}                                                      \tag{C23}
\]
证明如下。若 \(E+w_j\ge\max U_{i_*}\)，右边可取至少一。其余值均有 \(w_j\le CV\)。对任一扇区的本征值至少 \(\ell_0 e^{-w_j}\) 的归一向量，先取单一本征向量。方程乘 \(e^{\phi/h}\) 后配对再取实部，利用 (C22) 和 \(\phi=0\) 区上的原质量上端一，得 \(\|e^{\phi/h}f\|\le h^{-1} e^{P(L)}\)。这里 \(\Lambda e^{-w_j}\ge e^{-CV}\)，且 (20) 的余项小于指数量 \(h^{7/10}\) 的固定小倍数。二步迹除以 \(\ell_0^2e^{-2w_j}\) 上控这一整张谱子空间的维数，至多 \(e^{O_*(1)}\)。因此其任一单位向量仍有
\(\|e^{\phi/h}f\|\le e^{O_*(1)}\)。

两侧中取第 \(j\) 项较大者的前 \(j+1\) 维谱空间。在该空间乘
\(\prod_{i\in{\cal I}_\chi}\operatorname{sgn}(\pi/2-b_i)\)
得到另一扇区的等维子空间。该函数模一几乎处处且规不变，按中心作用的符号恰变换为 \(\chi\)。改变 Rayleigh 商的核积分只在至少一轴变号时出现，此时
\(\phi(X)+\phi(Y)\ge2a_{w_j}(\pi/2)-P(L)\operatorname{dist}(X,Y)\)。
对积分取绝对值，用上述加权界及 [第 77 轮 CLOCK (5)](../spatial-clock77/CLOCK.md) 的电行和上端。对 \(B^+\) 仍有足够电价吸收距离因子。由 (C21) 和 (C17)，归一商的差至多为 (C23) 的右端。极小极大即得结论。即使 \(\mathcal B\) 有负谱，只有在所得下端为正时才需要另一侧也有 \(j+1\) 个正本征值。

## 3　任意格步的正扭转上端

用 [TWIST (12)](../spatial-clock77/TWIST.md) 的原 Gauss 投影和非负末缝，取任意整数 \(n\ge2\)，\(u=nh\)。置
\[
      I_\chi(u)=\min_{q\ge E}\{S_*(q)+(q-E)u\}.
\]
则有
\[
  0\le\frac{Z_\chi(\mathcal B)}{\ell_0^n}
       \le n\exp\left(\frac{-I_\chi(nh)+O_*(h^{7/10})}{h}\right).
                                                                    \tag{C24}
\]
确实在 \(SU(2)\) 中扭转迹就是两个扇区的迹差。取
\(W_*=1+\max_i\max U_i\)，可使标记负谱的绝对值除 \(\ell_0\) 后也不超过 \(e^{-W_*}\)，由 [TWIST (15)](../spatial-clock77/TWIST.md) 可见。二步迹给 \(w_j\le W_*\) 的总个数至多 \(e^{O_*(1)}\)。对这些值用
\[
    |p_j^n-q_j^n|\le n e^{-(n-1)w_j}|p_j-q_j|
        \le n e^{O_*(1)}
                  \exp\left(\frac{-I_\chi(nh)+O_*(h^{7/10})}{h}\right).
\]
其余正值和负谱用二步迹乘 \(e^{-(n-2)W_*}\)。取 \(q=\max U_{i_*}>E\) 得 \(I_\chi(u)\le u W_*\)，故亦符合上端。下端来自原路径非负性。对未标记核，因 \(Z_0(B)\ge\ell_0^n\)，(C24) 也上控 \(Z_\chi(B)/Z_0(B)\)。

由 (C15)–(C16)，最小点碰到 \(q=E\) 后 \(I_\chi(u)\) 恒等于 \(S_*(E)\)，在 \(u\ge T_*(E)\) 均如此。因此取最小值时须保留 \(q\ge E\)。此页对任意时长只证明上端。

## 4　缩短真分裂读出时间

对未标记核 \(B\)，令 \(\delta_\chi=-\log(\lambda_\chi/\lambda_0)\)。固定 \(0<\tau<1/30\)，取 \(n\) 不超过 \(1/h\) 的任一固定多项式，且
\[
          nh\ge(1+h^\tau)T_*(0).
\]
则对每个固定 \(M\) 有
\[
        \boxed{\qquad
            Z_\chi(B)/Z_0(B)
                = n\delta_\chi(1+O_M(h^M)).
        \qquad}                                                     \tag{C25}
\]
事实上 (C16) 给
\(S_*(E+w)\ge A_*-wT_*(0)\)，其中
\(A_*=S_*(0)-E T_*(0)\)。由 [PAIR (19)–(24)](../spatial-clock77/PAIR.md) 所用的真实下端及预先建立的真空分离，
\[
    \delta_\chi=\exp[(-A_*+O_*(h^{7/10}))/h],\qquad
                               w_j\ge c\kappa\quad(j\ge1).
\]
对 \(A_*\) 这里只须注意，若两周期严格不同，则 (C17) 给出零能作用差至少 \(1/P(L)\)，吸收全部 \(E T_i(0)\)。故 (C24) 证明中 \(w_j\le W_*,\,j\ge1\) 的部分和至多
\[
      n\exp\left(
          -A_*/h+O_*(h^{-3/10})-c\kappa T_*(0)h^{\tau-1}
               \right).
\]
最后损失的量级是 \(h^{-1/3+\tau+o(1)}\)，严格压过 \(O_*(h^{-3/10})\)。尾端因 \(S_*(0)\le T_*(0)\max U_{i_*}\) 而更小，该式由 (C16) 取势顶能量得到。只余 \(1-e^{-n\delta_\chi}\) 的首对，且 \(Z_0(B)/\lambda_0^n=1+O_M(h^M)\)，证明 (C25)。

标记核同样有 \(Z_\chi(B^+)/(\ell_0^+)^n\le n\exp[(-A_*+O_*(h^{7/10}))/h]\)。故在 (C25) 的最短指定时间，按 [PAIR (25)](../spatial-clock77/PAIR.md) 用标记矩和双向 Jensen 的所有相对精度也原样成立。这里只改变了可使用的路径长度以及保留了每个能量处的真实作用。
