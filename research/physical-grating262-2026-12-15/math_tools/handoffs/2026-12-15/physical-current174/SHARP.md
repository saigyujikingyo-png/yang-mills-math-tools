# 两个端点的固定高谱带，可保留完整中段

2026-12-17，JC105–116。沿 [JC81–96](GAUSS.md)。本页始终用原单份平稳辅助扩散及 \(Y_*=Y/\sqrt V\)。得到一道严格的反查。如果真失配条件下首末作用差除以 \(L^2\) 在任意固定宽度的区间里都抓不住正比例，则对每个固定的低辅助谱截断也必须如此。这一步允许保留中段的全部场。它不将端点替换嵌入真实保和核。后续 [JC117–130](BANDS.md) 另以梯度矩阵局部求逆，给出保留低谱实数槽的多带联合全变差。

## 1　结论

固定 \(0<\delta<32\)，用原标量谱作切分
\[
 L_\delta=\mathbf1_{[0,\delta)}(H)Y_*,\qquad
 T_\delta=\mathbf1_{[\delta,\infty)}(H)Y_*,\qquad
 \sigma_\delta^2=\tfrac92\big\langle\mathbf1_{2\lambda\ge\delta}\big\rangle_{\rm B}.
 \tag{JC105}
\]
\(\sigma_\delta\) 在本页按谱阈值记，区别于 JC81 的时间参数。任意事先给定 \(t_L\to\infty,\ 2t_L\le m=m_A\)，记
\[
 \mathcal H=(A(U_0),A(U_m),(U_t)_{t_L\le t\le m-t_L}),\quad
 L^{(2)}=(L_\delta(U_0),L_\delta(U_m)),\quad
 T^{(2)}=(T_\delta(U_0),T_\delta(U_m)).
\]
\(G^{(2)}\) 为两只相互独立且独立于全部原场的标准高斯。对下面两个结论均允许条件于任何 \(\mathcal H\) 事件，只需其概率有固定正下端，例如真首末硬号失配。
\[
 \boxed{\begin{split}
 \left\|\mathcal L(\mathcal H,L^{(2)},T^{(2)})-
           \mathcal L(\mathcal H,L^{(2)},\sigma_\delta G^{(2)})\right\|_{\rm BL}
      &\longrightarrow0,\\
 \left\|\mathcal L(\mathcal H,L^{(2)}+T^{(2)})-
           \mathcal L(\mathcal H,L^{(2)}+\sigma_\delta G^{(2)})\right\|_{\rm TV}
      &\longrightarrow0 .
 \end{split}}                                                       \tag{JC106}
\]
首行 BL 取模至多一且仅对四个实数槽共同 Lipschitz 常数至多一的测试上确界，\(\mathcal H\) 槽可任意 Borel。次行 TV 对所有有界测试，**不再保留**独立列出的低谱实数槽。没有假定低谱槽有密度或紧。固定阈值处高斯方差严格正，\(\delta\downarrow0\) 时增长到 \(9/2\)。若取 \(\delta\) 依格变化，下面的逼近没有统一误差保证。

## 2　原作用的谱测度

令
\[
   \rho_V^H(dx)=x\,d\langle Y_*,\mathbf1_{(-\infty,x]}(H)Y_*\rangle .
\]
此测度用 \(x\) 加权，去掉全部常数。任意固定整数 \(j\ge0\)，由 [JC16、17、23、26](FILTER.md)
\[
 \int x^j\,d\rho_V^H(x)=\frac1V\langle DY,D H^jY\rangle
              \longrightarrow9\langle\lambda(2\lambda)^j\rangle_{\rm B}.
 \tag{JC107}
\]
JC17 的多项式导数界对 \(x^j\) 本身仍成立。逐行误差合计后除体积用 JC23 和 Cauchy，坏集积分由 \(C_j(1+Y/V)\) 与 JC22 支付。各矩一致有界，首矩给无穷端紧，更高矩保证任意固定次数的一致可积。任何子列弱极限的矩由 JC107 给出。其质量在 \([0,32]\) 之外为零，因为 \(j\) 次矩至多 \(72\cdot32^j\)，故由紧区间多项式逼近唯一。由此对除正数处有限个跳跃外连续、至多固定多项式增长且在零附近为 \(O(x^2)\) 的 \(F\)，若 \(F(x)/x\) 在那些开区间连续，
\[
 \langle Y_*, F(H)Y_*\rangle\longrightarrow
                       \tfrac92\langle F(2\lambda)\rangle_{\rm B}.
 \tag{JC108}
\]
用 \(F(0)=0\)，\(F(x)/x\) 在零取零。极限无任何正点原子，因为固定三个角后，第四角给任意指定 \(\lambda\) 的解只有有限个。特别 \(E T_\delta^2\to\sigma_\delta^2\) 且 \(E T_\delta=0\)。这没有给 \(\rho_V^H(dx)/x\) 在零端的统一可积性。

## 3　带未来参数的两个实数槽

先取固定允许多项式 \(P\)，用本页归一
\[
 B'=\frac{D Q(H)Y}{\sqrt V},\quad z'=\delta B',\quad
 c'=D_{B'}Y_*,\quad v'=D_{B'}z',\quad
 c_*=\frac{c_0}{256},\quad v_*=\frac{v_0}{256},\quad
 a=c_*/v_*,\quad r=Y_*-a z',\quad w=a z'.
 \tag{JC109}
\]
JC14–15、22、24 给 \(E|c'-c_*|+E|v'-v_*|=o(1)\)，且 \(\|B'\|_2+\|z'\|_2\le C_P\)。对任意 \(t\to\infty\)，任意固定 \(P\) 有
\[
 \left\|\mathcal L(U_t,r(U_0),w(U_0))-
       \mathcal L(U_t,r(U_0),a\sqrt{v_*}G)\right\|_{\rm BL}\longrightarrow0 .
 \tag{JC110}
\]
\(G\) 独立于原场。BL 仍只限制两个实数槽。

令测试为 \(\Phi(Z,\xi,\zeta)\)，\(Z=U_t\)。先在 \(|\xi-Y_*(Z)|\le A\sqrt t,\ |\zeta|\le A\) 截断，取在双倍阈值外为零的光滑乘子，\(A\ge1,\ t\ge1\)。由 JC85、109 和 Chebyshev，在两种律上合计只差 \(C_P/A^2\)。对两实数槽作半径 \(\epsilon\le1\) 的光滑卷积，另付 \(C\epsilon\)。仍记结果为 \(\Phi\)。对 \(0\le u\le1\)，置
\[
 \Phi_u(Z,\xi,\zeta)=E_G\Phi(Z,\xi,\zeta+a\sqrt{v_*(1-u^2)}G).
\]
所有固定阶实参数导数有共同上端，允许依赖 \(P,\epsilon\)。对每个 \(Z\)，这些导数在 \(d\xi d\zeta\) 下的平方积分至多 \(C_{P,A,\epsilon}\sqrt t\)。卷积前支撑面积是 \(O_A(\sqrt t)\)，第一道卷积导数用 \(L^1\) 核范数，第二道高斯卷积由二范收缩，含 \(u=1\)。

对 \(\xi=r(U),\ \zeta=u w(U)\) 代入的
\(E_\rho[P_t\Phi_u(\cdot,\xi,\zeta)]\)，先微分 \(u\)，再把 \(z'=\delta B'\) 分部，得
\[
 a E_\rho\left[
  (c'-a v')P_t\partial_{\xi\zeta}\Phi_u+
  a u(v'-v_*)P_t\partial_{\zeta\zeta}\Phi_u+
  B'\cdot D P_t\partial_\zeta\Phi_u
                 \right]_{\xi=r,\ \zeta=u w}.
 \tag{JC111}
\]
此处 \(D\) 只对热流输出场求导，两个固定实参数暂不代入。前两项按 JC109 为 \(o(1)\)。令 \(F=D P_t\partial_\zeta\Phi_u\)，由谱演算和两参数 Sobolev 估计
\[
 E_\rho\sup_{\xi,\zeta}|F|^2
 \le C\sum_{j,k=0}^1\int\|\partial_\xi^j\partial_\zeta^k F\|_2^2\,d\xi d\zeta
 \le C_{P,A,\epsilon}\,\frac{\sqrt t}{t}.
 \tag{JC112}
\]
第一步可直接在两个实参数先后用一维 \(H^1\) 的上确界估计。第二步每项用 \(\|D P_t f\|^2\le C t^{-1}\|f\|^2\)，以及上段对输入导数的平方积分。故最后一项用 \(\|B'\|_2\) 后也趋零。对 \(u\) 积分，再送 \(\epsilon\downarrow0,\ A\uparrow\infty\)，得 JC110。这里 \(t\) 可以随格任意缓慢增长，借未来场的作用作移动中心后没有体积因子。

## 4　逼近固定谱切口，保留两个端点

对 \(0<\delta<32\) 取
\[
 P_n(x)=\sum_{0\le j<n\delta/32}\binom n j
                (x/32)^j(1-x/32)^{n-j}.
 \tag{JC113}
\]
在 \([0,32]\) 上 \(0\le P_n\le1,\ P_n(0)=1\)，每个固定 \(n\) 都可用 JC110。由二项方差及 Chebyshev，在 \(x\ne\delta\) 时趋向 \(\mathbf1_{x<\delta}\)。故 JC109 的 \(a_n\to1,\ a_n^2 v_{*,n}\to\sigma_\delta^2\)。在 JC108 里取
\(F_n(x)=[a_n(1-P_n(x))-\mathbf1_{x\ge\delta}]^2\)，得到
\[
 \lim_{n\to\infty}\limsup\big(\|w_n-T_\delta\|_2^2+
                                    \|r_n-L_\delta\|_2^2\big)=0 .
 \tag{JC114}
\]
这里 \(F_n=O_n(x^2)\) 在零成立，固定 \(n\) 后才对增大格数使用矩界。因测试在两实数槽有一致 Lipschitz 上端，按平稳边缘替换即得 JC110 的尖截版。没有用到谱投影的逐场正性。

取 \(t=\min(t_L,\sqrt X)\)，则 \(t\to\infty,\ p_h(t)\le(1+t)p_h(1)=o(1)\)。两号可换为 \(A(U_t),A(U_{m-t})\)。给 \(U_t\) 后未来与首端条件独立，因此可以附加从 \(t\) 到 \(m\) 的全部路径后对第一端用 JC110 的尖截版。确实把未来测试作条件期望只会降低模和两实数槽的 Lipschitz 常数。再按时间反演处理另一端，用新的独立高斯。还原两号及限制到 \([t_L,m-t_L]\) 后得 JC106 第一行。

为证次行，先把测试改为只读两只**和**。对这两个和作小半径卷积后，有依卷积半径的共同 Lipschitz 上端，可以用第一行。实际和的律由 [JC88](GAUSS.md) 取固定 \(s=1\) 后限制中段得到两只条件独立高斯卷积加 \(o_{\rm TV}(1)\)，因为 \(t_L\ge1\) 最终成立。故实和槽被再平滑半径 \(\epsilon\) 的费用至多 \(C\epsilon+o(1)\)。目标律本身是独立高斯卷积，费用至多 \(C_\delta\epsilon\)。令 \(\epsilon\downarrow0\) 即得次行。此证明未用 [JC123](BANDS.md) 对低槽的正则性。

两个直接推论是
\[
 \begin{split}
 \limsup\Pr\{|Y_*(U_m)-Y_*(U_0)-b(\mathcal H)|\le a\mid A_0\ne A_m\}
     &\le 2\Phi_{\rm N}(a/3)-1,\qquad a>0,\\
 \operatorname{Var}_\rho Y_* -\operatorname{Var}_\rho L_\delta
     &\longrightarrow \sigma_\delta^2 .
 \end{split}                                                      \tag{JC115}
\]
第一式允许任意逐格选取的中段中心，先用方差 \(2\sigma_\delta^2\)，再送 \(\delta\downarrow0\)。第二式直接来自正交和 JC108。若记 \(\Pr'\) 为条件于真失配，\(\Delta Y_*,\Delta L_\delta\) 都取首末差，则
\[
 \begin{split}
 &\forall a<\infty,\quad \Pr'\{|\Delta Y_*|\le a\}\to0\\
 &\hspace{12mm}\Longleftrightarrow\quad
    \forall a<\infty,\quad \Pr'\{|\Delta L_\delta|\le a\}\to0 .
 \end{split}                                                       \tag{JC116}
\]
对每个固定 \(\delta\) 成立。加独立高斯后，一边用固定阈值的正小球概率，另一边先截去高斯远尾再放宽带宽。这个等价只涉及真实单份扩散**端点**，不推出 JC46 或 JC68 所需的流线控制。
