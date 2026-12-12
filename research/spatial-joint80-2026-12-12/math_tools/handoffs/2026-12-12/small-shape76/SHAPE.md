# 任意长宽比的轴势、一致尺度和严格排序

用 [同轮 AXIS (1)–(3)](../spatial-flux76/AXIS.md) 的 \(\omega(s)=2\operatorname{arsinh}(\sqrt s/2)\)，空间周期 \(L_i\ge4,\ L=\max L_i,\ V=\prod L_i\)。原矩阵 \(\Delta_X\) 带伴随平移，\({\cal D}(X)=\operatorname{Tr}\omega(\Delta_X)-(\dim G)\sum_p\omega(\ell(p))\)。该页 (2) 的 Golden–Thompson 证明和 (3) 的行列式公式逐个有限格成立，均无长宽比代价。

固定方向 \(i\)，写 \(j,k\) 为另两方向，令
\[
 \begin{split}
 n&=L_i,\quad M=V/n,\quad a=L_j/n,\quad b=L_k/n,\quad
 P=(1+a)(1+b),\quad \sigma=P/n,\\
 \ell_*&=\sqrt V/n,\qquad A_i=\ell_*\sqrt{\sigma}
                  =\frac{\sqrt{M P}}{n},\qquad
 T_*=\ell_*/\sqrt{\sigma}=\sqrt{M/P}.
 \end{split}                                                       \tag{1222}
\]
\(P\) 是一个正数。下文不用它表示物理 Gauss 投影。三轴的 \(A_i,\sigma\) 可相差多个量级。总有
\[
   c/L\le A_i\le C L^2,\quad
   2\le T_*\le n,\quad
   \frac{T_*}{A_i}=\frac1\sigma\le n,\quad
   \frac{\sigma}{M}\ge n^{-3},\quad
   \frac{A_i n}{M}=\sqrt{P/M}\le\tfrac12 .
                                                                    \tag{1223}
\]
由 \(P/M=(1/L_j+1/n)(1/L_k+1/n)\) 立即得到。

## 1　每个轴势的统一归一

令 \(d_{\mathbb T}(\theta)=\operatorname{dist}(\theta,2\pi\mathbb Z)\)，\(\ell(t)=2-2\cos t\)。单色扭转势和群势为
\[
 \begin{split}
 \Phi_i(\theta)&=\sum_{p_j,p_k}
   \int_{-\pi}^{\pi} f_\theta\!\left(
     n\omega(\ell(p_j)+\ell(p_k)+\ell(t))\right)\frac{dt}{2\pi},\\
 f_\theta(w)&=\log\left(1+\frac{\sin^2(\theta/2)}{\sinh^2(w/2)}\right),\qquad
 U_i(g)=\sum_{\operatorname{Ad}g\ {\rm angles}\ \theta}\Phi_i(\theta).
 \end{split}                                                       \tag{1224}
\]
每个横动量为 \(2\pi m/L_j\) 或 \(2\pi m/L_k\)，按重数遍历，复本征角也按重数。零点瑕积分按连续极限。取群距离为给定不变内积的测地距离，中心为 \(Z\)。对所有周期有
\[
 \boxed{\begin{split}
  c\,d_{\mathbb T}(\theta)^2
   &\le \Phi_i(\theta)/\sigma\le C\,d_{\mathbb T}(\theta),
       \qquad \operatorname{Lip}(\Phi_i/\sigma)\le C,\\
  c_G\operatorname{dist}(g,Z)^2
   &\le U_i(g)/\sigma\le C_G\operatorname{dist}(g,Z),
       \qquad \operatorname{Lip}(U_i/\sigma)\le C_G .
 \end{split}}                                                       \tag{1225}
\]
下端只取 \(|nt|\le1\)，横向频标 \(|m_j|\le a/4,\ |m_k|\le b/4\)。这样的对至少 \(cP\) 个，每个 \(n\omega\) 有绝对上界，故对数至少为 \(c\sin^2(\theta/2)\)。上端将横标取最短代表，\(|\theta|\le\pi\) 时，
\[
 \begin{split}
 w=n\omega(\ell(p_j)+\ell(p_k)+\ell(t))
       &\ge c(n|t|+|m_j|/a+|m_k|/b),\\
 |\partial_\theta f_\theta(w)|
       &\le C\frac{|\theta|}{(nt)^2+\theta^2}\,
                          \exp[-c'(|m_j|/a+|m_k|/b)] .
 \end{split}
\]
第二行直接对 (1224) 微分，分别用 \(w\le1\) 的二次及 \(w\ge1\) 的指数下端。对 \(t\) 积分得 \(O(1/n)\)，横标指数和为 \(O(P)\)。在零角按连续性延拓，或对非负角导数先用 Tonelli 积到零角，均得 Lipschitz 界。

群下端用 \(\|\operatorname{Ad}g-I\|_{\rm HS}\asymp_G\operatorname{dist}(g,Z)\)，由中心有限、伴随核恰为中心及单位处导数单射。上端和 Lipschitz 用正规矩阵的本征角匹配。具体将两套正交本征基的重叠模方作双随机权，弦距平方和的该权平均正好是两矩阵 Hilbert–Schmidt 差平方，故至少有一份置换匹配不超过它。

定义单轴几何尺度的实际系数
\[
       W_i=\frac{\sqrt V}{L_i}\int_0^{2\pi}\sqrt{2\Phi_i(\theta)}\,d\theta .
\]
由 (1225)，\(W_i\asymp A_i\)。按 \(L_1\le L_2\le L_3\) 排序时
\[
  W_1\asymp L_2 L_3/L_1^2,\qquad
  W_2\asymp\sqrt{L_1/L_2}\,L_3/L_2,\qquad
  W_3\asymp\sqrt{L_1 L_2}/L_3 .
                                                                    \tag{1226}
\]
这组比较允许只有一条边趋向无穷。若整个盒同比例放大，两端均有界。若 \(L_3/L_1\to\infty\)，则 \(W_1\to\infty,\ W_3\to0\)。

## 2　任意有限盒的严格排序

事实上对 \(4\le L_i<L_j\)，任意非零角均有
\[
 \boxed{\qquad
       L_i\Phi_i(\theta)>L_j\Phi_j(\theta),\qquad
       \frac{W_i}{W_j}>\left(\frac{L_j}{L_i}\right)^{3/2}.
       \qquad}                                                     \tag{1227}
\]
等长时完全相同。下面给一份不经连续极限的证明。

由 \(f_\theta(w)=2\sum_{m\ge1}(1-\cos m\theta)e^{-mw}/m\)，各项非负。固定一个横符号 \(u\ge0\)，设
\[
        J_s(u)=s\int_0^\pi
                e^{-s\omega(u+\ell(t))}\,dt .
\]
先证 \(s\ge4\) 时 \(J_s(u)\) 严格递减。令 \(w=\omega(\ell(t))\)，
\(R=2\operatorname{arsinh}1\in(7/4,2)\)。
\[
      \frac{dt}{dw}=j(w)=
        \frac{\cosh(w/2)}{\sqrt{1-\sinh^2(w/2)}} ,\qquad
      
       \partial_s J_s(0)=\int_0^R(1-sw)e^{-sw} j(w)\,dw.
\]
\(g(w)=j(w)-1-w^2/4\) 非负递增。确实以 \(x=\sinh^2(w/2)\) 写
\(j=(1+x)(1-x^2)^{-1/2}\)，减去 \(1+x\) 后为非负递增量，\(x-w^2/4\) 也递增。因 \(1-sw\) 只变一次号，积分中的 \(g(w)\) 可以 \(g(1/s)\) 从上替换。对 \(1+w^2/4\) 直接积分，得
\[
 \begin{split}
  \partial_s J_s(0)
   &\le -s^{-3}+e^{-sR}
       \left[Rj(1/s)+R^3/4+R^2/(2s)+R/s^2+s^{-3}\right]\\
   &\le -s^{-3}+7e^{-7s/4}<0 .
 \end{split}                                                       \tag{1228}
\]
这里 \(j(1/s)<2,\ 7s^3e^{-7s/4}\le448e^{-7}<1\)。端点 \(w=R\) 的平方根奇性可积。

对 \(u>0\) 置 \(q(w)=\omega(u+\ell(t(w)))-w\)。它非负且随 \(w\) 递减，由 \(\omega'\) 递减。在 \(\partial_s J_s(u)\) 的积分中，先用 \(1-sw\) 放大 \(1-s(w+q)\)，再用一次变号将递增的 \(e^{-s q(w)}\) 替成 \(e^{-s q(1/s)}\)。结果不超过 \(e^{-s q(1/s)}\partial_s J_s(0)<0\)。

所以固定横环时，(1224) 中乘 \(n\) 后每个非零 Fourier 权都随 \(n\ge4\) 严格下降，因它是 \(J_{mn}(u)\) 乘正的固定因子。另将某条横环从 \(L_i\) 增至 \(L_j\)，按相同的最短频标把短表嵌入长表，所有已有 \(\ell(p)\) 均不增且加入额外正项。合并这两次变化，即从方向 \(j\) 改到方向 \(i\)，得到 (1227)。
