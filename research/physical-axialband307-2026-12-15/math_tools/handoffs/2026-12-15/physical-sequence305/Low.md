# 低熵端的双翻号修正与间隔分布

用 [Capacity C1、C5](Capacity.md) 的固定横距核。记
\[
 B=\sum_{j\ge1}j\delta_j,\quad T_r=\sum_{j>r}(j-r)\delta_j,\quad
 d_r=2T_r/B,\quad \alpha_r=2-d_r,\quad \alpha=\alpha_1 .
\]
这里 \(3/2<\alpha<\alpha_2<\cdots\uparrow 2\)，证明在第 5 节。写 \(p=p_R\in(0,1/2)\) 满足 \(h_2(p)=R\)，\(L_p=\log(1/p)\)。则 \(R\downarrow0\) 时有
\[
 \boxed{\frac{D_{\rm const}-F(R)}4
     = Bp-\frac{B}{L_p}\sum_{r\ge1}\big(p^{\alpha_r}-p^2\big)
                         +O(p^{2\alpha-1}).}                      \tag{L1}
\]
和式收敛，且余项是 \(o(p^2/L_p)\)。特别首个修正严格为
\[
  F(R)=D_{\rm const}-4Bp+\frac{4B p^\alpha}{\log(1/p)}(1+o(1)),
    \qquad \alpha=\frac{2\sum_{j\ge1}\delta_j}{\sum_{j\ge1}j\delta_j}.
\]
必须先保留精确 \(p_R\)。若在主项中只用 \(R/\log(1/R)\)，产生的反演误差会盖住双翻号修正。

记 \(Y_i=1_{\sigma_i\ne\sigma_{i+1}}\)。对任何最优过程，逐固定 \(r\ge1\) 有
\[
 \Pr(Y_0=1)\sim p,\qquad
 \Pr(Y_0=Y_r=1,\ Y_1=\cdots=Y_{r-1}=0)\sim p^{\alpha_r}.         \tag{L2}
\]
这只是在已取原场极限的平稳变分问题上求端点。

## 1　按相继翻号间距夹住能量

平稳符号到翻号序列的映射保持熵率，因为整段只差一个初始符号。任意平稳翻号序列也可加一个独立公平的初始符号，向左右递推还原成平稳符号。因此改用任意平稳 \(Y\)，设
\[
 e(Y)=\sum_{j\ge1}\delta_j\Pr\bigg(\sum_{i=0}^{j-1}Y_i\text{ 为奇数}\bigg),
 \qquad e_*(R)=\inf_{h(Y)\ge R}e(Y)=\frac{D_{\rm const}-F(R)}4 .
\]
写 \(y=\Pr(Y_0=1)>0\)，在 \(Y_0=1\) 条件下的期望记为 \(E^*\)，以下两个相继的间距记为 \(G_1,G_2\)。它们几乎处处有限，因为某一位置是最末翻号的各平移事件互斥。对非负整数 \(n\) 有
\[
 0\le 1_{\{n\ {\rm odd}\}}-n+2(n-1)_+\le 2(n-2)_+.
\]
长 \(j\) 窗口含 \(n\) 个翻号时，其中连续两点和连续三点的组数分别为 \((n-1)_+,(n-2)_+\)。按第一点的位置求期望，得到
\[
 0\le e(Y)-y\{B-2E^* T_{G_1}\}
                  \le 2y E^* T_{G_1+G_2}.                       \tag{L3}
\]
单个孤立翻号付 \(B\)，两个相隔 \(r\) 的翻号合计付 \(2B-2T_r=B\alpha_r\)。式 (L3) 对有任意长连续翻号串的过程也成立。

令 \(f_r=\Pr^*(G_1=r)\)，\(S_r=\sum_{j\ge r} f_j\)。时间零前最近一次翻号在 \(-r\) 的概率为 \(yS_r\)，在该条件下 \(Y_0=1\) 的概率为 \(f_r/S_r\)。无过去翻号的事件上 \(Y_0=1\) 的概率为零。故
\[
 y\sum r f_r\le1,\qquad
 h(Y)\le y\sum_{r\ge1} S_r h_2(f_r/S_r)=y H(f).                  \tag{L4}
\]
第一式允许全空分量。第二式将完整过去缩成最近一次翻号的位置，再用熵的链式展开。有限均值保证 \(H(f)<\infty\)，可直接与几何律作相对熵比较。

## 2　一个由间距生成的压力

设
\[
 P(\lambda)=\sup_Y\{h(Y)-\lambda e(Y)\},\qquad
 x=e^{-\lambda B},\quad L=\log(1/x),\quad \lambda>0 .
\]
令 \(z>0\) 为唯一满足
\[
              \sum_{r\ge1}x^{1-d_r} e^{-zr}=1                   \tag{L5}
\]
的数，左边各项记为 \(g_r\)。存在唯一性由单调性和两端极限得到。由 (L3)、(L4) 及 \(\log g_r=-\lambda(B-2T_r)-zr\)，
\[
  h(Y)-\lambda e(Y)\le z-y\,{\rm KL}(f\|g).                     \tag{L6}
\]
当 \(y=0\)，左边为零。反向取间距独立同分布为 \(g\) 的平稳更新过程。具体令年龄 \(r\ge1\) 以概率 \(g_r/\sum_{j\ge r}g_j\) 出号 1 并重置为 1，否则出号 0 并递增。年龄平稳概率为 \((\sum_{j\ge r}g_j)/\sum jg_j\)，直接代回可验。此时 (L4) 两式都取等，\(y_g=1/\sum jg_j\)，且给定翻号后，两个间距独立同律。由 (L3)
\[
                 0\le z-P(\lambda)
                \le 2\lambda y_g\sum_{r,s\ge1}g_rg_s T_{r+s}.     \tag{L7}
\]

由 [Alternating §1](../physical-alternating304/Alternating.md)，\(\delta_j=O(j^{-8})\)，故 \(\sum rT_r<\infty\)。设
\[
 A(z)=\sum_{r\ge1}(x^{-d_r}-1)e^{-zr},\qquad
 J(x)=x^2 A(0)=\sum_{r\ge1}(x^{\alpha_r}-x^2).
\]
凸性给 \(x^{-d_r}-1\le(d_r/d_1)(x^{-d_1}-1)\)，因此 \(A(z)+|A'(z)|=O(x^{-d_1})\) 对 \(z\ge0\) 一致。由 (L5)
\[
 \frac{x}{e^z-1}+xA(z)=1,\qquad
 z=\log\Big(1+\frac{x}{1-xA(z)}\Big)
   =\log(1+x)+J(x)+O(x^{3-2d_1}).
\]
这里先得 \(z\sim x\)，再以 \(A(0)\) 替换 \(A(z)\)。由 \(g_r\ge x e^{-zr}\)，\(y_g\le Cx\)。又 \(g_r\le x^{1-d_1}\)，故 (L7) 至多 \(CLx^{3-2d_1}\)。综得
\[
 P(\lambda)=P_0(\lambda)+J(x)+O(Lx^{2\alpha-1}),\qquad
 P_0(\lambda)=\log(1+x).                                       \tag{L8}
\]
对任意 \(\lambda>0\) 都有 \(P\ge P_0\)，只需用独立翻号率 \(x/(1+x)\) 并注意 \(e(Y)\le By\)。

## 3　回到固定熵率

\(e_*(R)\) 凸且非减，因为平稳混合的能量线性，熵率凹。最小值在平稳过程的紧空间上达到，熵率上半连续。又 \(e_*(0)=0\)，\(e_*(R)\ge\delta_1 p>0\)，后式由 \(h(Y)\le h_2(y)\) 得到。在每一内部点任选支撑斜率 \(s\)，则 \(s\ge e_*(R)/R>0\)。取 \(\lambda_*=1/s\)。对任意 \(Y\)，
\[
 e(Y)\ge e_*(h(Y))\ge e_*(R)+s(h(Y)-R).
\]
所以 \(P(\lambda_*)=R-\lambda_*e_*(R)\)，所有最优过程的熵率恰为 \(R\)。设 \(q=x/(1+x)\)，\({\rm kl}\) 指参数为成功概率的二元相对熵。由此得到精确恒等式
\[
 \Delta:=Bp-e_*(R)
   =\min_{\lambda>0}
       \frac{{\rm kl}(p\|q)+P(\lambda)-P_0(\lambda)}{\lambda}.     \tag{L9}
\]
这是因为 \({\rm kl}(p\|q)=\lambda Bp-R+P_0(\lambda)\)。

先在 \(x_0=p/(1-p),\ \lambda_0=\log(1/x_0)/B\) 处测试，以 (L8) 得
\(\Delta=O(p^\alpha/L_p)\)。在取等点 \(\lambda_*\le R/e_*(R)=(1+o(1))\lambda_0\)，故 \({\rm kl}(p\|q_*)=O(p^\alpha)=o(p)\)。由
\[
 {\rm kl}(p\|q)\ \ge\ p\log(p/q)+q-p
\]
得 \(q_*/p\to1\)，即 \(v=\log(x_*/x_0)=o(1)\)。

在 \(|v|\le 1/2\) 上，\({\rm kl}(p\|q)\) 对 \(v\) 的二阶导数为 \(q(1-q)\ge c p\)，在零点取零且斜率为零。同时 \(xJ'(x)=2J(x)-x^2\sum_r d_r x^{-d_r}=O(x^\alpha)\)。因而在 (L9) 的最小点有
\[
 \Delta\ \ge\ \frac{J(x_0)}{\lambda_0}
      +\frac{c p v^2-C p^\alpha |v|}{\lambda_*}
      -C p^{2\alpha-1}.
\]
这里用 \(\lambda_*=\lambda_0-v/B\) 把分母变化计入线性误差。配方吸收该误差，在 \(\lambda_0\) 测试又给相同精度的上端。最后 \(J(x_0)=J(p)+O(p^{\alpha+1})\)，\(\lambda_0=(L_p+O(p))/B\)，得 (L1)。对任一固定 \(k\) 用凸性界估计 \(r>k\) 的尾和，可得 \(J(p)-\sum_{r=1}^{k}(p^{\alpha_r}-p^2)=O_k(p^{\alpha_{k+1}})\)。因此和式包含所有固定间距的分数幂。

## 4　最优过程的翻号间隔

在取等 \(\lambda_*\) 处，\(e(Y)\ge\delta_1 y\)、\(h(Y)\le h_2(y)\) 给 \(p\le y=O(p)\)。(L6)、(L7) 则给
\[
 {\rm KL}(f\|g)\le\frac{z-P(\lambda_*)}{y}
                         =O(L_p p^{2\alpha-2})=o(p).
\]
对固定 \(r\)，\(g_r\sim p^{1-d_r}\)，故对事件 \(\{G_1=r\}\) 的二元相对熵为 \(o(g_r)\)。用 (L9) 后方的二元不等式即得 \(f_r/g_r\to1\)。因此 \(E^*T_{G_1}\to0\)，因为 \(T_r\downarrow0\) 且任一有限前缀的质量趋零。由 (L3) 和 \(e_*(R)\sim Bp\) 得 \(y\sim p\)。所求概率为 \(y f_r\)，这证明了 (L2)。平稳更新过程在这里用于夹逼，无需假设原最优过程的相邻间距独立。

## 5　所需四维常数

原稿 (C7) 已有 \(\delta_1/(hh')>.00389\)。同一 \(m=24\) 的多项式再取横频归零、纵滞后为二的系数，得
\[
    .123<H_1<.125,\qquad .027<H_2<.028 .
\]
见 [entropy.py](entropy.py) 的有理数重算。由 [Width W2、W4](../physical-alternating304/Width.md)，\(H_j\) 递减、\(\sum_{j>0}H_j=1/6\)，且 \(\delta_j/(hh')\le H_j^2\)。对 \(j\ge3\)，\(3j-4\le5(j-2)\)，\((j-2)H_j\le\sum_{l=3}^j H_l\)。故
\[
 \frac{\sum_{j\ge2}(3j-4)\delta_j}{hh'}
 \le 2H_2^2+5(1/6-H_1-H_2)^2
 < 2(.028)^2+5(1/6-.123-.027)^2<.003 .
\]
于是 \(4\sum\delta_j-3B>0\)，即 \(\alpha>3/2\)。各 \(\delta_j>0\) 且 \(\sum j\delta_j<\infty\)，所以 \(\alpha_r\) 严格增加且趋二。

