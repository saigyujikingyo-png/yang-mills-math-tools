# 从实测热容读出负窗的位置和热权

沿 [主文](Transfer.md) 的同史和量词。记
\[
 \Delta=L+\big[C_\perp-(E_p\mu)^2\big]_+,\qquad
 C_\perp=\operatorname{Var}_p\mu .
\]
正部只为简化记号。原 [Heat (14)–(16)](Heat.md) 已证所取正部内的量至少 \(c_m L\)。以下不依赖这一严格下端。

## 1　结论

令 \(r_0=\sqrt{L\log L}\)。对每个 \(2\le r\le r_0\)，若 \(r=r_0\) 或 \(\Delta\le Lr\)，置
\[
 H_r=\sqrt{L\log r},\qquad W_r=Lr/H_r,\qquad H_r/W_r=\log r/r.
\]
同一张原 \(T,\ x=1\) 热表上有一批互不交的半开宽一窗，满足
\[
\begin{aligned}
 |\mathcal J_r|&\ge c_m H_r,\qquad \sum_{J\in\mathcal J_r}p(J)\ge c_m H_r/W_r,\\
 c_m H_r&\le -\mu-DL\le C_m W_r\quad(\mu\in J),\\
 p(J)&\ge c_m H_r/W_r^2,\qquad
 \#J\ge X^{1+D}\exp(c_m H_r)\quad(J\in\mathcal J_r).
\end{aligned} \tag{H1}
\]
不同 \(r\) 允许不同窗。\(r=r_0\) 给 [主文](Transfer.md) 的无附加条件版。若 \(\Delta=O_m(L)\)，可取有界 \(r\)，得 **\(c_m\sqrt L\) 格，每格原热概率至少 \(c_m/\sqrt L\)，这一批合计至少 \(c_m\)**。若 \(\Delta\lesssim_m L^{1+\alpha}\)，固定 \(0<\alpha<1/2\)，取 \(r=C_m L^\alpha\) 且 \(C_m\) 足够大，则 \(H_r\asymp_{m,\alpha}\sqrt{L\log L}\)，\(W_r\asymp_{m,\alpha}L^{1/2+\alpha}/\sqrt{\log L}\)，合计概率下端为 \(c_{m,\alpha}(\log L)L^{-\alpha}\)。
若采用主文的两向压强输入，(H1) 的位置和计重中可把 \(D\) 换成 \(B\)。具体地，先证明对 \(r\) 一致的 (H1)。再用 \((B-D)L\le C'_m\sqrt L\)，取固定 \(r_*\) 充分大使 \(c_m\sqrt{\log r_*}\ge2C'_m\)。把原 \(r\) 换为 \(\max(r,r_*)\) 后套用 (H1)，吸收位置余量与计重余量各一半。对 \(2\le r\le r_*\) 的各项变化均在依赖 \(m\) 的固定倍数内。这样处理即使 \(r\) 有界也够。

另有无需对 \(\Delta\) 加上端的推论
\[
 p\{\mu\le-DL-c_m\sqrt L\}
     \ \ge\ c'_m\max\left\{
        \sqrt{\frac{\log L}L},
        \frac{\log(2+\Delta/L)}{2+\Delta/L}
             \right\}.                                           \tag{H2}
\]
取 \(r=r_0\) 及 \(r=\min(r_0,2+\Delta/L)\)，利用 \(\log r/r\) 在 \(r\ge e\) 上递减即可。

## 2　保留 \(O(L)\) 精度的二阶估计

沿主文的任一反例列先取首簇子列。用 [Negative L2](Negative.md) 与 [PK11](../physical-peak142/README.md)，记 \(H_n(z)\) 为在实轴厄米、次数与系数一致有界的 \(d\) 阶矩阵多项式。令
\[
 H_0=H_n(0),\quad J=H_n'(0),\quad
 \sigma=e^{T H_0}/\operatorname{Tr}e^{T H_0},\quad
 \ell=\operatorname{Tr}(\sigma J),\quad N=J-\ell I,\quad Y=\mu/T .
\]
在固定复盘 \(|s|\le2\) 有一致估计
\[
 E_p e^{sY}
   =\tfrac12\left(1+\operatorname{Tr}\exp(\log\sigma+sJ)\right)+O_m(1/T).
                                                                    \tag{H3}
\]
因 \(h_n=X+O_m(1), Z(T,1)=2X+O_m(T), Ta=L+O_m(1)\)，平台和首簇各占 \(1/2+O_m(e^{-cT})\)，这里 \(c>0\) 可依子列。PK11 在 \(z=s/T\) 的根组配对误差 \(O(T^{-4})\) 乘 \(T\) 后为 \(O(T^{-3})\)。矩阵 \(T H_n(s/T)\) 的厄米部分至多 \((Ta+C)I\)，故各特征值指数的误差除以 \(\operatorname{Tr}e^{TH_0}\ge e^{Ta}\) 后是 \(O(T^{-3})\)。再把矩阵指数中的 \(T H_n(s/T)\) 换成 \(TH_0+sJ\)，矩阵之差为 \(O(1/T)\)。沿
\[
 e^A-e^B=\int_0^1e^{(1-u)A}(A-B)e^{uB}\,du
\]
及 \(\|e^{uA}\|\le e^{u\lambda_{\max}((A+A^*)/2)}\) 即得 (H3)。后者由 \(\|e^{uA}f\|^2\) 的导数得到。因两边全纯，前四阶导也有 \(O_m(1/T)\) 精度。只以四阶配对误差断言四阶导数完全相同会漏掉该误差。

写
\[
 M(s)=\operatorname{Tr} e^{\log\sigma+sN},\qquad
 \mathcal W=M''(0)=\sum_{i,j}|N_{ij}|^2
              \int_0^1 p_i^{1-u}p_j^u\,du,\qquad p_i=\sigma_{ii}
\]
其中基底使 \(\sigma\) 对角，\(p_i\) 是簇内概率，本文不把它与换轴概率 \(p\) 混同。由 \(M'(0)=0\)，(H3) 给
\[
 2E_p Y=\ell+O_m(1/T),\quad
 \frac{C_\perp-(E_p\mu)^2}{T^2}
       =E_pY^2-2(E_pY)^2=\tfrac12\mathcal W+O_m(1/T).
                                                                    \tag{H4}
\]

**三阶和四阶的控制。** 对 \(d\) 固定，\(a=3,4\) 有
\[
       |M^{(a)}(0)|\le C_{a,d}\|N\|^{a-2}\mathcal W .              \tag{H5}
\]
将矩阵指数的 \(a\) 阶导展开，取迹后合并首尾等待时间，得到
\[
 a!\sum_{i_1,\ldots,i_a}
       N_{i_1i_2}\cdots N_{i_ai_1}
       \int_{\sum t_j=1,\ t_j\ge0}
                  t_1\prod_{j=1}^a p_{i_j}^{t_j}\,dt_1\cdots dt_{a-1}.
\]
可以从指数的幂级数按 \(N\) 出现位置分组，逐个单项式作单纯形积分得到该式。\(a=2\) 时交换两下标取平均就给上式的 \(\mathcal W\)。在每条循环上选 \(h\) 使 \(p_{i_h}\) 最大。两个与 \(h\) 邻接的因子乘积的模至多其模平方的平均，其余用 \(\|N\|\)。对任一邻位 \(b=h\pm1\) 循环取标有
\[
 \int t_1\prod p_{i_j}^{t_j}\,dt
 \le \int_0^1 p_{i_h}^{1-u}p_{i_b}^{u}
          \frac{(1-u)^{a-2}}{(a-2)!}\,du .
\]
这是先固定 \(u=t_b\) 再对其余积分，使用 \(t_1\le1\)。让两个平方项各用相应的邻位，即逐条被 \(\mathcal W\) 的项控制。循环数至多 \(d^a\)。此处没有把极小的簇内概率换成零。

在 (H3) 作用多项式 \(Y^2(Y-\ell)^2\) 的矩。平台因 \(Y^2\) 消掉，活动项由 \(e^{s\ell}M(s)\) 得
\[
 E_p[Y^2(Y-\ell)^2]
    =\tfrac12\bigl(\ell^2\mathcal W+2\ell M'''(0)+M^{(4)}(0)\bigr)
        +O_m(1/T)\le C_m(\mathcal W+1/T).
\]
在 \(S=\{1/16\le V\le Km\}\) 上，\(|Y|\ge c_m\)，由 (H4) 有 \(U=-T(Y-\ell)+O_m(1)\)。所以
\[
                 E_p[U^2\mathbf1_S]\le C_m\Delta .               \tag{H6}
\]
该估计仅控制离开平台的目标带。原换轴热概率整体未在此处按一个均值集中。以上常数先依子列，统一性用主文相同的逐列反证。

## 3　调整平滑阶数

沿反例列取子列，使 \(r\) 有界或 \(r\to\infty\)。有界时 \(\Delta\le Lr\)，(H6) 给 \(E_p[U^2\mathbf1_S]\le C_m L\)。[Negative L1](Negative.md) 对 \(S\) 内每格给 \(p(J)\le C_m/\sqrt L\)。主文 (SA2) 及删去 \(|U|\le b_m\sqrt L\) 后仍留固定质量，给 \(M_+\ge c_m\sqrt L\)。这里先取 \(b_m\) 充分小。再删去 \(0<U<a_m\sqrt L\) 及 \(U>A_m\sqrt L\)，前者的矩至多 \(C_m a_m\sqrt L\)，后者由 (H6) 至多 \(C_m\sqrt L/A_m\)。故所余带内质量有正常数下端。它只接触 \(O_m(\sqrt L)\) 格。删去质量小于 \(c'_m/\sqrt L\) 的格后，仍留固定质量，L1 给剩余格数至少 \(c''_m\sqrt L\)。这证明有界情形。

以下令 \(r\to\infty\)，省略下标写 \(H=H_r,W=W_r\)。有 \(W/H=r/\log r,\ W\le C L\)。主文 (SA3) 有下列可变参数版
\[
\begin{split}
 &k=\lfloor\eta\log r\rfloor,\qquad h=\xi\sqrt{Tk}\asymp_m H,\qquad
 A=H\ \text{或}\ W,\\
 &p(J_0)\ge c_m/A\quad\Longrightarrow\quad
   \text{左半段附近至少 }c'_m h\text{ 个整格有 }
                            p(J)\ge c'_m r^{-1/4}/A .
\end{split}                                                      \tag{H7}
\]
位置和负紧带余量与 (SA3) 相同。核仍为 W7。为使较小 \(k\) 也能使用，须补查三处。

1. W8 的弧上积分界和竖段阶乘界对 \(1\le k\le\log T\) 一致。以 \(k=\lfloor\eta\log r\rfloor\) 取 Taylor 多项式，固定 \(\xi>0\) 充分小，误差 \(\le T^{-1/2}r^{-5}\)。因为 \(W/\sqrt L=r/\sqrt{\log r}\)，此误差为 \(o(r^{-1/4}/A)\)。用 \(\lambda=r^{-1/4}/A\) 和 \(64^k\le r^{1/8}\) 完成外推。
2. 在所用负带内 \(f(w)\le C_m/\sqrt T\)。扩大负带留余量后，内侧整格用 L1 和 W7 的 \(C/(1+z^2)\) 求和，外侧只付 \(O_m(T^{-2})\)。因而从 \(\lambda\) 到 \(\sup P\) 只需 \(O_m(\log r)\) 层，修边总损失 \(O_m(k^2\log r)=o(h)\)。
3. 远于 \(C_1 k\) 的尾部先在扩大负带内逐格用 L1 和 W7 求和，至多为
   \[
     \frac{C_m}{\sqrt T}\sum_{j\ge C_1 k-2}(C k/j)^{2k}
        \le \frac{C_m}{\sqrt T}\,r^{-5}.
   \]
   固定足够大的 \(C_1\) 即可，首项加幂尾积分给界。带外的 \(O_m(T^{-2})\) 也为 \(o(r^{-1/4}/W)\)。随后局部还原整格与 (SA3) 相同。只用全概率一和 \(r^{-5}\) 的乘积，在 \(r\) 增长很慢时未必足够。

## 4　按偏差截出宽度 \(W\)

主文小偏差支直接用 (H7) 的 \(A=H\)。总质量下端 \(c_m r^{-1/4}\gg H/W\)，逐格也够。大偏差支仍有 \(M_+>\theta_m h\)。删去 \(0<U<\alpha_mh\)，再删去 \(U>A_m W\)。若 \(r=r_0\)，\(W\asymp L\)，取 \(A_m\) 大可覆盖整个 \(S\) 的正侧。其余情形由 (H6) 和 \(\Delta\le Lr\)，后一次删去的矩至多
\[
       C_m Lr/(A_m W)=C_m H/A_m .
\]
先定 \(\theta_m,\alpha_m\)，再定 \(A_m\) 足够大，留下正的 \(c_m H\) 量级的矩。该带内 \(U_+g\le C_m W\)，故有 \(c_m H/W\) 的概率下端。带只接触 \(O_m(W)\) 格，删去格质量小于 \(a_m H/W^2\) 的格后总质量仍有同阶下端。若所余不足 \(H\) 格，某格有质量 \(\ge c'_m/W\)。以 \(A=W\) 用 (H7)，新增各格满足
\[
                r^{-1/4}/W\gg H/W^2 .
\]
把新增格与保留格去重取并，位置仍有 \(c_m H\le U\le C_m W\)。以主文同法读整数计重。每条反例列都有相应子列，故正常数可统一到固定 \(m\) 并同时覆盖允许的全部 \(r\)。实际格回传仍只用预先固定的有限批次。
