# 整圈不重访

沿 [首页](Visits.md)。给出直接在真实补弧迹里的有限格证明。之前 [LR9](Runs.md) 在较短开窗里比较同号及全连号，归一误差不足以在所有位置对上求并。以下两条余弧同时扣掉全同号项，不采用平稳开链或带正端权的近似。

## 1　输入和一个一次项

沿 [SR4](Time.md)，记 \(W=W_a,\ z=\|W\|=e^{ca}\ge1,\ F(t)=\operatorname{Tr}W_t\)。有
\[
 W_v W_w=W_{v+w},\quad W_v(x,y)\ge0,\quad W_v\succeq0,\quad
 F(T)\asymp X,\quad z^n\le F(T),\quad n=L^{O(1)}.
\]
在 \(I_a\) 上取同一对称两端色，\(Q_i=W\circ h_i\)，\(\circ\) 为核逐点乘法。写
\[
 Q_i=\rho_i G_i+Z_i,\quad G_i=g_i\otimes g_i,\quad g_i\ge0,\ 
 \|g_i\|=1,\ G_i Z_i=Z_i G_i=0,\quad
 \alpha_i=d_i+\|(W-Q_i)g_i\|,
 \quad |\rho_i-1|,\ \|Z_i\|_2\le d_i\le1/(4n).
\]
核二范数指 HS。\(Q_i\) 只需逐点非负、自伴，可能有负根。由 [B1](../physical-bands140/README.md) 与 SR4 证明，
\[
 D_L:=1+\big||I_a|-X\big|+|F(3a)-X|
   +\left|\sum_{I_a}\rho_i^2-X\right|+\sum_{I_a}\alpha_i^2
     \le C n^2 e^{Cq^3}=X^{o(1)} .                              \tag{CT1}
\]
长度超出 B1 原窗的固定紧端用 [A277.2–3](../physical-peakrelay277/README.md)。原始正色数为 \(X+O(1)\)，去掉 \(d_i>1/(4n)\) 的个数和核平方和均为 \(O(n^2e^{Cq^3})\)。因此 CT1 中的 \(\sum\rho_i^2\) 也可由 \(F(2a)=\sum_{\rm all}\|Q_i\|_2^2\) 直接读出。

令 \(b_i=\langle g_i,(W-Q_i)g_i\rangle\)。有
\[
 0\le b_i\le\alpha_i,\qquad \sum_{I_a} b_i\le C D_L.             \tag{CT2}
\]
确实，所有三弧色字的迹非负，故
\[
 \sum_{I_a}\operatorname{Tr}((W-Q_i)Q_i^2)
 \le F(3a)-\sum_{I_a}\operatorname{Tr}Q_i^3\le C D_L .
\]
末步用 \(\rho_i^3\ge(3\rho_i^2-1)/2\)、\(|\operatorname{Tr}Z_i^3|\le d_i^3\)。而 \(0\le W-Q_i\le W\) 逐点，算子范至多 \(z=O(1)\)，所以每个左项至少为 \(\rho_i^2 b_i-zd_i^2\)。只用 \(\sum\alpha_i^2\) 而丢掉 CT2 会损失下述指数。

## 2　非全同号余弧

令 \(D_i(r)=W^r-Q_i^r\)，\(r\ge1\)，这是在一条 \(r\) 步真余弧上要求至少一次异号的逐点非负开核，算子范至多 \(z^r\)。由幂差和实谱计算，
\[
 \begin{split}
 \|D_i(r)g_i\|&\le r z^{r-1}\alpha_i,\\
 0\le d_i'(r):=\langle g_i,D_i(r)g_i\rangle
       &\le r\rho_i^{r-1} b_i+\tfrac12r(r-1)z^{r-2}\alpha_i^2
        \le C(n b_i+n^2 z^r\alpha_i^2),\qquad r\le n.           \tag{CT3}
 \end{split}
\]
第二行在 \([0,z]\) 把 \(t^r\) 展开到 \(\rho_i\) 处一次项，然后对 \(W\) 和 \(g_i\) 的谱测度积分。\((W-\rho_i)g_i=(W-Q_i)g_i\)，且 \(\rho_i^{r-1}\le e^{1/4}\)。首步 \(r=1\) 的二次项取零。此处没有逐点比较不同时间的谱幂。

取 \(K_\sigma=\{i\in I_a:\alpha_i\le\sigma\}\)，\(0<\sigma\le1\)。对 \(r,v\ge1,\ r+v\le n\)，CT2–3 给
\[
 \sum_{K_\sigma}d_i'(r)d_i'(v)
 \le C n^4D_L(1+z^n\sigma^2).                                   \tag{CT4}
\]
确实 \(\sum b_i^2\le D_L,\ \sum b_i\alpha_i^2\le C\sigma^2 D_L,\ \sum\alpha_i^4\le\sigma^2D_L\)。\(z^n\) 只出现一次，来自两条真余弧的总时长。

## 3　原色两步

设事件 \(B_2\) 为某 \(i\in K_\sigma\) 有两段不同的极大同色段，各长至少二，按圆周计。固定两处见 \(ii\)，两道缝的步数分别为 \(r,v\ge1,\ r+v=n-4\)，并要求每道缝都至少一次异号。对指定 \(i\) 这件事的真概率乘 \(F(T)\) 正是
\[
 \operatorname{Tr}\!\left(Q_i^2D_i(r)Q_i^2D_i(v)\right).          \tag{CT5}
\]
不存在不同圆之间端点密度相除。原时间键和其余片只在各真弧内积分。

把两处 \(Q_i^2\) 各写成 \(\rho_i^2G_i+Z_i^2\)。首项为 \(\rho_i^4 d_i'(r)d_i'(v)\)。每个混合项绝对值至多
\(C d_i^2\|D_i(r)g_i\|\|D_i(v)g_i\|\le Cn^2z^n d_i^2\alpha_i^2\)。
双余项绝对值至多 \(d_i^4 z^n\)，由两份 HS 范数。故按 \(i\) 合计、除 \(F(T)\)、对所有位置对求并，
\[
 \boxed{\quad \mu_T(B_2)
 \le C n^6 D_L\big(F(T)^{-1}+\sigma^2\big).\quad}                 \tag{CT6}
\]
只切两弧使混合项保留两份 \(\alpha_i\)。若只对一弧使用这个展开，双余项的直接界是 \(d_i^2 z^n\)，CT1 不保证归一后消失。

## 4　可单步判号的版本

在原色 \(i\in K_\sigma\) 上再要求 \(W(x,y)\le2g_i(x)g_i(y)\)，否则报空。以 \(\widehat Q_i\) 为通过核，\(R_i=Q_i-\widehat Q_i\)。由 \(\|Q_i-G_i\|_2\le2d_i\)，
\[
 0\le\widehat Q_i\le2G_i\ \text{逐点},\quad
 \|R_i\|_2\le4d_i,\quad \langle g_i,R_i g_i\rangle\le 8d_i^2 .
\]
在舍弃处 \(Q_i>2G_i\)，故 \(Q_i\le2|Q_i-G_i|\) 且 \(Q_iG_i\le Q_i^2/2\)，后者为逐点乘积。用 \(0\le\widehat Q_i\le Q_i\) 逐点和幂差得
\[
 \langle g_i,(Q_i^r-\widehat Q_i^r)g_i\rangle
 \le r\rho_i^{r-1}\langle g_i,R_i g_i\rangle\le C n d_i^2.        \tag{CT7}
\]
因此以 \(W^r-\widehat Q_i^r\) 替代 \(D_i(r)\)，CT3 第二行、CT4 仍成立。令 \(B_1\) 为某个通过号在圈上有两段。两处只要求一弧，余弧均有未通过此号者。将 CT5 两只 \(Q_i^2\) 换成 \(\widehat Q_i\)，两道缝也换成新非全同号核。四个核逐点非负，故两只 \(\widehat Q_i\) 各可用 \(2G_i\) 上控。直接由 CT4 得
\[
 \boxed{\quad\mu_T(B_1)\le C n^6 D_L(F(T)^{-1}+\sigma^2).\quad}   \tag{CT8}
\]
对原来**整圈**全报 \(i\in K_\sigma\) 的样本，改读数损失至多
\[
 \frac n{F(T)}\sum_{K_\sigma}\operatorname{Tr}(R_i Q_i^{n-1})
 \le C n D_L/F(T),
\]
由首项和 \(\|Z_i^{n-1}\|_2\le d_i^{n-1}\) 得到。对同空间的普通 \(8a\) 圆把上式 \(n,F(T)\) 换成 \(8,F(8a)\)。没有断言空号支的所有单弧都不受筛选影响。

## 5　名单及量词

[SR4](Time.md) 的 \(K\) 正是 \(\sigma=\exp[-\sqrt{L(1+q^3)}]\) 的 \(K_\sigma\)。由 \(q^3=o(L)\)，CT6、CT8 的右端均为 \(O_\infty\)，具体可取
\[
 \exp\{-2\sqrt{L(1+q^3)}+O(q^3+\log L)\}.
\]
由于空号、非空号各有 \(1/2+o(1)\) 质量，这两条概率界在两支也成立。若再选 \(\sigma=X^{-\gamma},\ 0<\gamma<1/2\)，相对原 \(K\) 多删至多 \(D_L X^{2\gamma}\) 个号，由 [B277.3](../physical-peakrelay277/BRIDGES.md) 逐个整号质量上端，
\[
 \mu_T(B_1\cup B_2)\le X^{-2\gamma+o(1)},\qquad
 \mu_T\{\text{整号改动}\}\le X^{-1+2\gamma+o(1)}.               \tag{CT9}
\]
这里整号可与原 \(G=J_F\) 比，另付 SR4 的 \(X^{-1+o(1)}\)。取 \(\gamma=1/4\) 或 \((1-\epsilon)/2\)，后者要求 \(0<\epsilon<1\)。这项删号对空号支的驻留先验未必廉价。

每次求并只跨预先选定的一套 \(n\) 点物理网，不外推到所有裸格时移。任意 \(L^{O(1)}\) 套预定平移可同时用。所有核的乘法始终在同一空间、同一正格和同一套两端函数上。
