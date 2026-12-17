# 正能谱迫使原方体的两片互信息逐步下降

沿用 [WINDOW](WINDOW.md) 的十月相和提取，\(a=d_N^{-1}\)。以下所有 \(X_s\) 都是时间 \(s\) 上完整的原始空间边，允许原概率的 Gauss 冗余。写
\[
   I_s=I(X_0:X_s),\quad D_s=I_s-I_{s+1},\quad
   c_s=I(X_0:X_s\mid X_{-1}).
\]
三项都在同一原方体上取值。

**结论。** 若一支撑相在 \((0,g)\) 有非零物理谱投影，沿提取对一切充分大的 \(R\)，再对该盒的一切充分细格，整数 \(3\le s\le R/4+2\) 同时有
\[
 \boxed{\qquad c_s\ \ge\ D_s\ \ge\ c_g R^3 e^{-2g s}.\qquad}      \tag{A34}
\]
常数 \(c_g>0\) 可依赖见证及提取。令 \(d_*(s)=\liminf_R\liminf_N D_s/R^3\)，也可等价地用 \(c_s\)。则 \(d_*(s)\) 非负、递减、可和，\(s d_*(s)\to0\)。同时对全部支撑相
\[
      \Delta_\xi\ \ge\
          \limsup_{s\to\infty,\ s\in\mathbb N}
                      \frac{\log(1/d_*(s))}{2s}.                 \tag{A35}
\]
零值按 \(+\infty\) 解释。可和性没有推出正指数。(A34) 中的互信息差精确消去了任何关于 \(s\) 不变的部分。它不需比较 \(R\) 与 \(2R\) 处未消掉的真空重数。

## 1　同一圆的反向费用

沿 [PRESSURE (17)](../relative-pressure61/PRESSURE.md) 和 [C7](../physical-codim84/THEOREM.md)，取对称时间转移按最大特征值归一，\(K_l=T^{l/a}\)，\(S(l)=\log\operatorname{Tr}K_l\)，\(m_R=-S'(R)\)。原圆端片律与两片律相对概率 Haar 的密度为
\[
 \pi(x)=e^{-S(R)}K_R(x,x),\qquad
 p_l(x,y)= e^{-S(R)}K_l(x,y)K_{R-l}(x,y).
\]
对齐格点 \(0<l<R\)，令
\[
  h_l=\int p_l(x,y)
                 \log\frac{K_l(x,y)}{\sqrt{\pi(x)\pi(y)}}.
\]
有
\[
 \begin{split}
   I_l&=h_l+h_{R-l}-S(R),\\
   S(R)&\le h_l\le S(l),\\
   h_l-h_{R-l}&\le S(2l)-S(R).                                    \tag{A36}
 \end{split}
\]
下界是 \(p_l\) 对 \(\sqrt{\pi(x)\pi(y)}K_{R-l}(x,y)\) 的散度，后者的质量至多一。上界用正定核
\(K_l(x,y)\le\sqrt{K_l(x,x)K_l(y,y)}\)
再对 \(\pi\) 用 Jensen。末式是对归一化的 \(K_l^2\) **逐点平方**密度的散度。

任意正格步 \(b,l\) 满足 \(l+b<R\) 时，
\[
 h_l-h_{l+b}
    =I(X_0:X_l\mid X_{l+b})+h_{R-b}-S(R).                         \tag{A37}
\]
给定 \(X_0=x,X_{l+b}=z\) 时中间点的条件密度是
\(K_l(x,y)K_b(y,z)/K_{l+b}(x,z)\)，给定 \(z\) 时为 \(p_b(y,z)/\pi(z)\)。相除后积分即得。按平移反射，第一个信息等于 \(I(X_0:X_l\mid X_{-b})\)，钉一原片后余弧是开链，故随 \(l\) 递减。这给 \(h_l\) 单调递减且离散凸，\(I_l\) 离散凸且对称。特别地
\(D_s=c_s-c_{R-s-1}\ge0\)
且随 \(s\) 递减至半圈之前。由 [C1](../physical-codim84/THEOREM.md) 或 (A36) 连同 [A13](ALL.md)，\(I_1\le CR^3\)。望远镜给任意有限段从 \(s=1\) 到 \(2s+2\le R\) 的 \(D_s\) 之和至多 \(CR^3\)。固定有限段依次取两重下极限，继而放大有限段，得 (A35) 前的可和与 \(o(s^{-1})\)。

新要点是反向费用有一个带精确系数的上端。令 \(u=R/2\)，用凸性和 (A36) 得
\[
 2(h_u-h_{u+a})\le h_{u-a}-h_{u+a}
           \le S(R-2a)-S(R)=2a m_R+O_R(a^2).
\]
这里及以下 \(O_R\) 对固定 \(R\) 上全部充分细格一致。[A13](ALL.md) 或 [V5](../physical-axis84/AREA.md) 给正紧时间上的一致热迹上界，因而 \(S''\) 在 \(R\) 附近有界。对任意 \(v\ge R/2,\ v+b<R\)，凸性给
\[
 0\le h_v-h_{v+b}\le b\,[m_R+O_R(a)].                              \tag{A38}
\]
尤其 \(c_{R-s-1}\le m_R+O_R(a)\)，而 \(m_R\le H(R)/R\le CR^2\)。故 \(c_s\) 和 \(D_s\) 的面积归一双极限误差为零。

## 2　保留弧对调的首末对数

采用 [ARC (1)–(6)](../arc-pressure62/ARC.md) 的原谱插值和截断证明。在周期 \(r\) 上令
\[
 B_l^r=e^{m_r(l-r/2)-S(r)/2}K_l,\qquad
 g_l^r=\int B_l^r B_{r-l}^r\log(B_l^r/B_{r-l}^r).
\]
原圆有 \(g_l^R=h_l-h_{R-l}+(2l-R)m_R\)。因此 (A38) 给
\[
 \begin{split}
 g_s^R-g_{s+1}^R
   &=D_s+2(h_{R-s-1}-h_{R-s}-m_R)\\
   &\le D_s+O_R(a),\qquad s+1\le R/2.                            \tag{A39}
 \end{split}
\]
这里不能先把两个 \(g\) 分别用热迹的相对熵上端替掉。

取 \(t=2s-4\)，故 \(s=2+a\lceil t/(2a)\rceil\) 精确成立。对 \(i,j=0,1\) 及正格步 \(\sigma\le1/4\)，记
\(r=R+(i+j-1)\sigma,\ l=s+i\sigma\)。先在这个分支的 \([l,l+1]\) 上对调三片。由 ARC §3 在使用末尾两条熵不等式**之前**的式子，
\[
  \sum H_{\rm branch}^2
       \le \tfrac12(g_l^r-g_{l+1}^r)+O_R(a(1+|\log a|)).
\]
这里 \(H^2\) 用两个平方根之差的平方积分，不另除以二。因 \(3\le s\le R/4+2\)，两边谱幂均有固定正余量，ARC 所需的 \(J_R(t)\) 上端现在直接由正时热迹界给出。

还须把分支的 \(g\) 换回原圆。对 \(k=0,1\)，
\[
          |g_{l+k}^r-g_{s+k}^R|\le C_R\sqrt{\sigma}.              \tag{A40}
\]
确实，\(B\) 和补长的 \(B\) 在 Hilbert–Schmidt 范数中均有界，变化量至多 \(C_R\sigma\)。这由正时间谱幂导数及 \(S',S''\) 一致有界得到。对非负数令 \(\phi(x,y)=xy\log(x/y)\)，在坐标轴延拓为零。由单位方形上的 \(x\log x\) 的 \(1/2\)-Hölder 性和二次齐次性，
\[
 |\phi(x,y)-\phi(x',y')|\le C(x+y+x'+y')^{3/2}
                          (|x-x'|+|y-y'|)^{1/2}.
\]
积分用 Hölder 即得。这里只在真实网格上用核逐点非负。

四个分支的混合权与对调位置无关，故由联合凸性，对 [FISHER (F3)](../innovations62/FISHER.md) 的混合三片有
\[
       \mathcal D=\sum H_l^2\le\tfrac12D_s+
             O_R\!\left(\sqrt\sigma+a(1+|\log a|)\right).         \tag{A41}
\]
在 (F15) 使用此上端。由 \(D_s\le I_1\)，根号误差在固定盒、固定目标正步长下趋零。(F6)、(F7) 给对两个合法空弧 \(s+1\le b\le d\)
\[
      A_b+A_d-2B_\sigma\le
                 D_s+O_R(\sqrt\sigma)+o_{R,\sigma}(1).
\]
故 [DOUBLE (D4)](../innovations62/DOUBLE.md) 最后一括号可以换成这个右端，混合归一仍为 \(1+O_R(\sigma^2)\)。

## 3　正谱见证与全部整数时距

按 [WINDOW §1–2](WINDOW.md)，存在 \(0<g_1<g\) 和统一有界的实带源。对 \(b=s+1,s+2\) 至少一处有
\(\big|Q_{b+\sigma}-Q_b\big|/\sigma\ge c e^{-g_1(s+1)}\)。
这是有正负跃迁时第二差分的结论。若 \(s\le K\log R\)，使用 WINDOW §4 的 \(M=(R/2)^3\) 个空间平移和 \((1-\tau_{-H})^2\) 作两个固定副本。斜环费用此处直接有
\(\Gamma\le2S(R/2)\le CR^3\)。
因而同一布局的二矩至多 \(CM(1+s)^3\)，求和信号下端乘 \(M\)。代入改过的 (D4)，得
\[
       D_s\ \ge\ c R^3(1+s)^{-3} e^{-2g_1s}.
\]
对 \(K\log R<s\le R/4+2\)，仅用一个乘积，二矩至多一，另一空弧 \(d\ge b\)，(F8) 与 (D3) 的时间余量仍成立。因此 \(D_s\ge c e^{-2g_1s}\)。两段每盒都只有有限个整数时距，每个下端严格正。先按盒选足够小的目标 \(\sigma\)，再向下对齐取充分细格，即可同时吸收所有误差，常数可统一折半。取 \(2K(g-g_1)>3\)，在长段吸收 \(R^3\)，在短段吸收多项式，得 (A34)。任取 \(g>\Delta_\xi\) 使用 (A34)，最后令 \(g\downarrow\Delta_\xi\) 即得 (A35)。

## 4　只留一层原方体上的两次普通互信息

取 [C2](../physical-codim84/THEOREM.md) 在整数中心 \(x\) 对原片扩大到固定第 \(m\) 层的带 \(W_m(x)\)。可将其统一扩大到与 \(N\ge m\) 无关的格步宽度。增大 \(m_0\) 后，带及其全部读取与独立种子锥局限在 \([x-1/8,x+1/8]\)。这用 \(O(b_m^{550}/d_m)\) 的扩带和 [CELLS §1](../physical-rg83/CELLS.md) 的读锥。写
\[
     i_m(s)=I(W_m(0):W_m(s)),\qquad
     w_m(s)=R^{-3}[i_m(s)-i_m(s+2)]_+ .
\]
对所有充分大的盒、充分细格及前述 \(s\) 有
\[
  R^{-3}D_s \le w_m(s)+C(e^{-c b_m^2}+R^{-1})+o_R(1).              \tag{A42}
\]
其中 \(o_R(1)\) 是固定 \(R\)、细格趋细的误差。第一项用 \(I_s\le i_m(s)+CR^3 e^{-c b_m^2}\)。第二项需要相反方向的上端。

取 \(h=a\lfloor 1/(4a)\rfloor\ge1/8\)。把两条粗带同时换成中心为 \(0,s+2\) 的两段半宽 \(h\) 的完整原路径，含端片。因两端种子独立，数据处理给 \(i_m(s+2)\) 不超过这两段的互信息。以 \(v=s+2-2h\) 及 \(v'=R-s-2-2h\) 表示两条真空弧，完整路径互信息精确为
\[
                h_v+h_{v'}-2h_{R-2h}+S(R).
\]
这是把两条路径边缘乘积从联合密度约掉后，只留下两空弧核与两个长补弧核。以 (A36) 下界处理 \(h_{R-2h}\)，得上端
\[
             I_v+h_{v'}-h_{v'+4h}
                \le I_{s+1}+4h\,[m_R+O_R(a)] .
\]
这里 \(s+1\le v\le R/2,\ v'\ge R/2\) 在所定范围成立。用 (A38) 和 \(m_R\le CR^2\) 即得 (A42)。没有假定粗带的互信息递减。

取 \(m(s)\ge m_0\) 为首次满足 \(b_m\ge K\sqrt{s}\) 的层，\(d_m\le\exp(C_K(1+\sqrt{s}))\)。令
\(w_*(s)=\liminf_R\liminf_N w_{m(s)}(s)\)。
对任意固定 \(K>0\)，
\[
   \boxed{\quad
    \Delta_\xi\ge\tfrac12\min\!\left\{c K^2,\
           \limsup_{s\to\infty,\ s\in\mathbb N}
               \frac{\log(1/w_*(s))}{s}\right\}.
    \quad}                                                       \tag{A43}
\]
(A42) 中两种互信息使用同层同宽度，先在同一盒相减，才取下极限。这里没有诉诸重复弧的指数矩，也没有证明 (A43) 的右端严格为正。

## 5　相邻粗带的双向比较，保留原来的指数

令 \(h\) 是任意覆盖两端读锥半宽的正格步且 \(h\le1/4\)。上节的选法已够。也可取向上对齐的 \(C b_m^{550}/d_m\)，增大 \(m_0\) 后仍满足要求。对 \(u=s,s+1\)，上一节完整路径公式给
\[
   I_u-CR^3e^{-c b_m^2}\le i_m(u)
      \le I_{u-2h}+4h[m_R+O_R(a)]
      \le I_u+2hD_{u-1}+4h[m_R+O_R(a)] .
\]
最后一步是 \(I\) 的离散凸性。令 \(q_m(s)=R^{-3}[i_m(s)-i_m(s+1)]_+\)。利用 \(0\le D_s\le D_{s-1}\)，得
\[
 \boxed{\quad
     (1-2h)R^{-3}D_s-\varepsilon
         \le q_m(s)
         \le (1+2h)R^{-3}D_{s-1}+\varepsilon,\qquad
  \varepsilon=C(e^{-c b_m^2}+h/R)+h\,o_R(1).
 \quad}                                                           \tag{A51}
\]
下界只用 \(D_s\)，从而即使有很大的相邻比也不会丢失单步信号。

取 \(m(s)\) 为首次满足 \(m\ge m_0,\ b_m\ge \sqrt{s}\log(2+s)\) 的层。按十月时钟
\(d_{m(s)}\le\exp(C\sqrt{s}\log(2+s))\)。
记 \(q_*(s)=\liminf_R\liminf_N q_{m(s)}(s)\)。固定 \(s\) 先取两重下极限，(A51) 就给
\[
    \tfrac12 d_*(s)-\epsilon_s\le q_*(s)
         \le\tfrac32 d_*(s-1)+\epsilon_s,\qquad
    \epsilon_s=C e^{-c s\log^2(2+s)} .
\]
故 \(\sum_s q_*(s)<\infty,\ s q_*(s)\to0\)，并且
\[
  \boxed{\quad
   \limsup_s\frac{-\log q_*(s)}s=\limsup_s\frac{-\log d_*(s)}s,
   \qquad
   \liminf_s\frac{-\log q_*(s)}s=\liminf_s\frac{-\log d_*(s)}s .
   \quad}                                                         \tag{A52}
\]
证明只需注意加上超指数小的 \(\epsilon_s\) 不改变非负有界列的这两种速率，移位一位也不改变。可先把速率截到任意给定有限上端，再送上端至无穷。(A35) 因而可直接用 \(q_*\) 替换 \(d_*\)，保留 \(1/2\) 系数和全部衰减指数。
