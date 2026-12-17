# 热时间转动后，谱与外边界之间有间隔

本页独立检查 [TRIANGLE (T9)](../physical-spectral92/TRIANGLE.md) 附近的谱极点。结论针对单个谱的位置。它没有给带符号的整个预解式新的指数上端。

## 1　陈述与物理参数

取 \(1\le c\le4,\ r=1/(1+c),\ s>0\)。考虑热时间单位化以后的复参数 \(T\)。按普通换轴在另一根长度 \(x\) 上写
\[
                         P(T,x)=\sum_i\exp(\ell x\lambda_i(T)).
\]
此式先在实 \(T,x>0\) 使用。沿用 [ROOTS](../../2026-12-12/physical-thermal85/ROOTS.md) 的整行列式、时间切分、实形状实谱及共同面积减法。假定在预定长度的正实对数区间内
\[
                      \lambda_i(T)\le s T^{-c} .                  \tag{P1}
\]
实轴首指数非增，因而可用区间内任意左端上控其右边全部实点。

以 \(\xi=\log T\) 记主支，写 \(\Lambda(T)\) 为第 2 节的复指数多重集。对任意紧段 \(I\Subset(0,\pi r)\)，存在 \(H,\epsilon>0\)，只依赖 \(c,I\)。若以 \(u_0\) 为中心、半宽 \(H\) 的实对数区间满足 (P1)，则对 \(\theta\in I,\ \xi=u_0+i\theta\) 有
\[
 \boxed{\quad
   \left|s^{-1}e^{c\xi}\lambda-
                 (1+i\tan\theta)^{c+1}\right|\ge\epsilon
                 \qquad(\lambda\in\Lambda(e^\xi)).
       \quad}                                                    \tag{P2}
\]
参数 \(c\) 可在紧区间内变化，只须 \(I\) 与相应的两个端点一致分离。

在 [ROOF §5](../physical-spectral92/ROOF.md) 取固定 \(U\)，令 \(T\) 为实际热时间除以 \(t_U\)，\(x\) 为实际长度除以 \(UX\)。以 \(x=T^c\) 读正实谱，得到 \(P(T,T^c)=P_{U T^c}(1)\le B e^{o(1)}\)。每项至少一份，所以 (P1) 可用 \(s=p/b_j\)。\(U T^c\) 的实对数范围只增加一个预定常数。转动 \(v\) 到 \(v+i\theta\) 时，拉普拉斯极点为 \(z=e^{c(v+i\theta)}\lambda(e^{v+i\theta})\)。故 (P2) 的右方目标值乘 \(s\) 后正落在 \(\Re(z/s)^r=1\) 上。带缝第二谱由 \(g(qt_U T)\) 的实上端和普通整迹控制，在这些固定紧角上的相应实部已足够小。

## 2　复指数及局部角度

这里说明复指数的定义，以便下一步对复变参数计零点。由交换轴后的正实时间估计和行列式延拓，
\[
            \Re\lambda(T)\le s(\Re T)^{-c}                         \tag{P3}
\]
在 \(\Re T\) 落入预算区间时成立。具体地，把 \(x=1/(n\ell)\) 的倒根写成 \(\alpha_n\)。实轴上 \(\alpha_n=e^{\lambda/n}\)，在复点取整行列式的所有倒根。交换轴后取绝对值得到
\(\log|\alpha_n|\le s(\Re T)^{-c}/n\)。并有含重数的幂关系
\(\{\alpha_n\}=\{\alpha_{nk}^k\}\)，见 [COSINE (A3)](COSINE.md)。

取任一预算内实数 \(\sigma>0\)，在 \(\Re T>\sigma\) 取 \(M=2s\sigma^{-c}\)。实轴首指数单调使 \(\alpha_n e^{-M/n}\) 在整个右侧模小于一。对这份倒根的 Cayley 变换按 [COSINE (A5)–(A6)](COSINE.md) 比较，得
\[
        |\arg(M-\lambda(T))|\le |\arg(T-\sigma)| .                 \tag{P4}
\]
下面给出这里取对数的细节。令 \(\Lambda(T)\) 由同时满足 \(e^{\lambda/n}\in\{\alpha_n\}\) 的全部复数构成。在任何给定复紧域及有界 \(\lambda\) 窗里，足够大的单个 \(n\) 就给全体，重数亦稳定。事实上取 \(\alpha_n=e^{\lambda/n}\) 后，在 \(nk\) 取任意映到它的根，其模等于 \(e^{\Re\lambda/(nk)}\)。在 \(2nk\) 再取一个平方根。(A6) 对校正后平方根的虚部给 \(O((nk)^{-1})\) 上端。平方后 \(\alpha_{nk}\) 必靠近 1，且 \(nk\log\alpha_{nk}\) 的主值一致有界。此值与 \(\lambda\) 相差 \(2\pi i n\) 的整数倍，故相等。再由 \(nk\) 映回 \(k\) 得到所有分母。幂映射沿同一小根簇合并重数，且这里没有别的相差 \(2\pi i n\) 的候选。于是局部是有限个全纯系数方程的根，重数按方程计。令 \(n\to\infty\) 时校正后 Cayley 变换乘 \(2n\) 趋于 \(M-\lambda\)，得到 (P4)。实 \(T\) 上所有复指数都是原来的实指数。

## 3　从实轴向上移动一条边

固定略大于 \(I\) 右端的 \(\theta_1<\pi r\)。取小常数 \(\delta>0\)，满足
\[
        \delta<1,\qquad (c+1+\delta)\theta_1<\pi .
\]
对 \(0<\psi\le\theta_1,\ V>1\) 考虑矩形
\[
        |\Re\xi-u_*|\le H_1,\qquad 0\le y=\Im\xi\le\psi
\]
及全纯函数
\[
 L_\psi(\xi)=s(V\sec\psi)^{c+1}e^{i(c+1)\psi-c\xi}
                        \cosh[\delta(\xi-u_*-i\psi)] .
\]
断言 \(L_\psi(\xi)\notin\Lambda(e^\xi)\) 在闭矩形上成立。这里 \(u_*\) 可距 \(u_0\) 至多一，\(H_1\) 取充分大固定数，随后取 \(H\) 更大以容纳下面所有实点。

* 顶边上 \(\Re L_\psi>s(\Re e^\xi)^{-c}\)，由 (P3) 排除。底边的辐角介于 \((c+1-\delta)\psi\) 和 \((c+1+\delta)\psi\) 之间，因实谱排除。
* 在两根竖边上
\[
         0<\arg L_\psi\le(c+1+\delta)\theta_1-cy
                                 \le\pi-\kappa-cy
\]
其中 \(\kappa>0\) 固定。这里用了
\(|\arg\cosh(b+it)|\le |t|\) 对实 \(b,\ |t|<\pi/2\) 成立。令 \(\sigma=\eta e^{\Re\xi}\)，固定 \(\eta>0\) 足够小使 \(\arg(e^\xi-\sigma)\le y+\kappa/8\)。在 (P4) 中 \(M=2s\eta^{-c} e^{-c\Re\xi}\)。取 \(H_1\) 足够大，\(|L_\psi|/M\) 一致大于任意预定常数，故
\(|\arg(M-L_\psi)|\ge cy+3\kappa/4\)。由 \(c\ge1\) 排除。这只需 \(H>1+H_1+|\log\eta|+|\log\cos\theta_1|\)。
* 固定 \(V>1\)，从很小的 \(\psi\) 开始，整个矩形都由 (P3) 排除。确实 \(\cosh(\delta(\Re\xi-u_*))\ge1\)，且小角度误差一致趋零。连续增大 \(\psi\)，没有零点经过边界，故内部零点数恒零。第 2 节中可在此固定 \(V\) 的紧矩形上统一取一个足够大的 \(n\)，使用 \(e^{L_\psi/n}\) 代入倒根方程计数。无需把复根逐条编号。

于是令
\[
 W=(s^{-1} e^{c\xi}\lambda)^r,\qquad x=\Re W,\qquad \psi=\arg W .
\]
只在 \(W\) 接近 \(1+i\tan\theta\) 的小邻域用主支。若 \(\psi>y\)，在上一断言中取 \(u_*=\Re\xi\)，得
\[
                  x\le\cos^r(\delta(\psi-y))
                          \le 1-k(\psi-y)^2                     \tag{P5}
\]
其中 \(k>0\) 一致。若第一式失败，以 \(V=x/\cos^r(\delta(\psi-y))>1\) 就得到恰好相等的 \(L_\psi\)。在 \(\psi\) 与 \(y\) 充分接近时，(P3) 还给
\[
  x^{c+1}\frac{\cos((c+1)\psi-cy)\cos^c y}{\cos^{c+1}\psi}\le1,
       \qquad x\le1+C(\psi-y)^2 .                                 \tag{P6}
\]
分式在 \(\psi=y\) 为 1，一阶导消失。这里所有常数都可在固定紧角内统一。

## 4　排除边界接触

设 \(w_0=1+i\tan\theta,\ t=y-\theta\)。取大的固定 \(J\)，使用调和函数
\[
       G(W)=\Re[W+J(W-w_0)^2].
\]
在 \(w_0\) 的某个固定小圆盘及 \(|t|\) 充分小处，(P5) 与 (P6) 给
\[
  G(W)\le 1-k_1|W-w_0|^2+
        \begin{cases}
             -k_1t^2 & t\le0,\\
              C_1t^2 & t\ge0
        \end{cases}                                               \tag{P7}
\]
对某个 \(k_1>0\) 成立。核算如下。写 \(a=x-1,\ b=\Im(W-w_0)\)，则
\(G-1=a+J a^2-J b^2\)，且 \(|\psi-\theta|\le C'(|a|+|b|)\)。先把 \(a\) 的正部用 (P6) 上控，在 \(|a|<1/(4J)\) 用负部吸收 \(J a^2\) 的相应份额。取 \(J\) 大于所得 \(b^2\) 系数的两倍，再缩小圆盘，使 \(a^2\) 的代价可被一次项吸收。具体对 \(a\ge0\) 可先写 \(a+Ja^2\le2C(\psi-y)^2-a/2\)。这给第二行。若 \(t\le0,\ \psi\le y\)，则
\(|\psi-y|,|t|\le|\psi-\theta|\)，同算可省去 \(C_1t^2\) 并留下 \(-k_1t^2\)。若 \(t\le0,\ \psi>y\)，由 (P5) 有 \(a\le-k(\psi-y)^2\)，再用 \(|t|\le|\psi-\theta|+|\psi-y|\) 即得第一行。

在 \(\xi_0=u_0+i\theta\) 近旁对所有落入这个小圆盘的 \(W\) 取 \(G\) 的上确界，并补一个常数 \(1-\delta_0\)。这是次调和函数 \(S(\xi)\)。事实上由 (P7)，在圆周邻域可令 \(G<1-2\delta_0\)，只需先固定小圆盘再缩小 \(\xi\) 邻域。故不会有根在离开圆盘时造成跳跃。其余局部有限根簇按 [COSINE §3](COSINE.md) 取最大值。再选小 \(R>0\)，则 \(|z|=|\xi-\xi_0|\le R\) 时两行关于 \(t=\Im z\) 的上端也适用于 \(S\)，必要时减小 \(k_1\)。

在下半圆盘用调和函数 \(H(z)=\Im(z^3-R^2 z)\)。直径上为零，下半圆周 \(H\le4R t^2\)。因此 \(S\le 1-k_1 H/(4R)\)。在 \(|z|\le R/3,\ t<0\) 有 \(H\ge(2/3)R^2|t|\)。在以零为心、半径 \(d\le R/3\) 的圆上取平均，下半贡献的线性降幅至少 \(k_1 R d/(6\pi)\)，上半二次费用至多 \(C_1 d^2/4\)。固定充分小的 \(d>0\) 即得 \(S(\xi_0)\le1-\delta_2\)，\(\delta_2>0\) 一致。若有根的 \(W\) 任意接近 \(w_0\) 就会有 \(G(W)\to1\)，矛盾。这证明 (P2)。

## 5　界的范围

两端都不能直接加入 (P2)。在单纯的指数输入 (P1)、(P3) 下，取 \(c=3\)，\(\lambda(T)=s T^{-3}\) 在 \(\theta=0\) 达到边界。取 \(\lambda(T)=-4s T^{-3}\) 在 \(\theta=\pi/4\) 达到边界，且仍有
\[
   -4\cos(3\phi)\cos^3\phi\le1\quad (|\phi|<\pi/2).
\]
这是因为 \(1+4\cos(3\phi)\cos^3\phi=(2\cos^2\phi-1)^2(4\cos^2\phi+1)\)。例子只检验谱位置的角度限制，未赋予完整 Wilson 换轴。

另一个限制来自绝对和。实 \(x\) 上的 \(|P(T,x)|\) 上端没有逐项上控 \(\sum_i e^{\ell x\Re\lambda_i(T)}\)。因此即使已知转动后极点与某段轮廓分离，仍须控制整个预解式的分子或给出等价的积分抵消，才能直接向内移动 [TRIANGLE](../physical-spectral92/TRIANGLE.md) 的轮廓并声称指数收益。
