# 以新截面接上双轴凸性

本节单独使用主稿 [Window W5–8](../physical-tube288/Window.md) 的凸性方案。独立剖分结果仍见 [Wider](Wider.md)。取 \(n\asymp\beta^{1/6}\) 为该页的奇数，\(h=\lfloor\beta\rfloor\)。设 \(x,y\ge2h\) 为可在原四维周期格上提升的整数边长，\(N_{\min}\ge4\max(x,y)\)。记 \(U=x/\beta,V=y/\beta\)，则
\[
 -C UV/n\le \log E\Re H(x,y)+3g(x+y)/\beta\le C(U+V)/n .           \tag{B1}
\]
两边允许任意大。方形上 \(1\ll\tau=o(\beta^{1/6})\) 即有 \(E\Re H=\exp[-(6g+o(1))\tau]\)。当 \(1\ll\tau=o(\beta^{1/12})\) 则有相对误差 \(O(\tau^2\beta^{-1/6})\)，主稿 W1–4 临界比较可使用这一范围。这里只提升充要精度所需的小胞估计和上端，凸性推法出自主稿。

## 1　电势平方和只付一个半径

长边与短边均按主稿的短端方案取管，半宽取 \(R=\lfloor n/32\rfloor\)，首尾各留 \(2R+4\) 根。沿 [Long LQ3](../physical-tube288/Long.md)，
\[
 \sum_{\{i,j\}}|\phi_i\phi_j|\le3\sum_i\phi_i^2\le C n .
\]
确实 \(G_{D_R}(0,0)\ge1/6\)，而 \(0\le G_{D_R}(i,0)\le C/(1+|i|)\)。下片树规每根横键由至多常数个单位宽、长 \(O(n)\) 横矩形的共轭积给出。称它们的弦距都 \(\le n/\sqrt\beta\) 的纵步为好步。好步 LQ3 的变分上端至多
\[
 \beta\{G_{D_R}(0,0)^{-1}+C n^2/\sqrt\beta\}
       \le \beta(g^{-1}+C/n).
\]
因 \(n^3\le\sqrt\beta\)，这给主稿 W5 的 \(a_0=1/n\)。每步坏概率至多 \(C n^3 e^{-cn}\)，由 [Time §1](../physical-tube288/Time.md) 的窄条双曲余弦界。若只求 \(U+V=o(n)\)，或临界窗口 \(\tau=o(\sqrt n)\)，在每个所需环或窗口的全表作并集，直接得到所需上端。窗口全表坏概率至多 \(CN b n^3 e^{-cn}\)，给主稿 W11 的坏集贡献仍趋零。

## 2　任意长边也有相同对数上端

本节只在需要 B1 无长度上限时使用。固定一条边，指定不同的 \(k\) 步，每步选一只见证坏步的单位宽横矩形，长度 \(1\le l_i\le C n\)。按短边轴作时间方向，长边读直路，使用 [Twist S5](../physical-tube288/Twist.md)，\(\sigma_i^2=l_i\)，权全一。所选矩形全部在各自下片，彼此在纵坐标上不同。每个时间方向的行 \((j,e)\) 支撑因而互不相交，单轴 Gram 为单位阵，四轴合并仍可取 \(M=1\)。无需纵步间的概率独立性。故
\[
 \Pr(\text{所选 }k\text{ 步全坏})
  \le (Cn^3)^k \exp(Ck-cnk)\le e^{-c'nk}.
\]
给定指定步先枚举每步的 \(O(n^3)\) 个见证候选。若该边有 \(m\) 个活动步，坏步数为 \(B\)，展开指标乘积得每个固定 \(t\ge0\)
\[
 E e^{tB/\beta}\le[1+(e^{t/\beta}-1)e^{-c'n}]^m
                    \le \exp(C_t m e^{-c'n}/\beta).
\]
条件基本表示在每个好步收缩 \(\le \exp[-(3g/2-C/n)/\beta]\)，坏步仅用一。四边的坏步指数按 Hölder 分开用上式，少去的 \(O(n)\) 个端步只付 \(O(n/\beta)\)。得到
\[
 E|E[\Re H(x,y)\mid\mathcal A]|\le
   \exp[-3g(x+y)/\beta+C(U+V)/n] .
\]
同式允许其中一边为 \(h\)。

## 3　下端与临界窗口

[Wider §3](Wider.md) 的小胞估计在 \((2h,2h)\) 给
\(F(2h,2h)\ge-C/n\)，其中 \(F(x,y)=\log E\Re H(x,y)+3g(x+y)/\beta\)。主稿 W7 的真实余弧迹展开先给每个内部矩形正性和逐轴离散凸性。固定 \(y=2h\)，割线外推只需 \(F(h,2h)\le C/n\)，得 \(F(x,2h)\ge-CU/n\)。固定 \(x\)，用 \(F(x,h)\le CU/n\)，即得 B1。

当 \(\tau=o(\sqrt n)\)，主稿 W6–8 的相对偏差变为 \(C\tau^2/n=o(1)\)，其余 W9–12 不变。若保持原来的短端记录距离 \(10\lceil\beta^{1/12}\rceil\)，W4 可单独用原半宽 \(r\asymp\beta^{1/12}\) 得 \(O(\tau/r)+O(\tau^2/n)=o(1)\)，下端仍由 B1 提供。若使用新横盒，则远处的例子须把距离改为 \(10n\)。两种记录均不等于 LQ6 的长端留白记录。
