# 圆盘边值的横轴比较与三根长边的共同导数

沿用[原族的来源与限序](../physical-seed89/SOURCES.md)和
[普通谱](../physical-pressure91/BALANCE.md)。
固定一张相容第二层实表。所有换轴都在同一张表内，计全部 Gauss 重数。
\(Z\) 是扣同一无限四轴体密度后的普通配分。固定长度单位 \(u_0>0\)，写
\[
 \begin{gathered}
 u=u_0e^x,\quad b(x)=u^4 P(\infty,u,u,u),\quad
 w_i=u E_i(u,u,u),\quad K_r=\sum_i e^{-r w_i},\quad
 M_r=K_r^{-1}\sum_i w_i e^{-r w_i},\\
 K=K_1,\quad M=M_1,\quad
 G(r,x)=\log Z(ru,u,u,u)=r b+\log K_r,\quad F(x)=G(1,x),\\
 I(X)=\int_0^X b(x)\,dx,\qquad J(X)=\int_0^X M(x)\,dx .
 \end{gathered}
\]
由[四轴导数](../physical-seed89/CROSSING.md)，\(F'=4(b-M)\)。
\(G_r=b-M_r\)。下文 \(G_x\) 表示固定 \(r\) 改变 \(u\)。所有导数涉及的普通正时迹
都可沿单轴直接求导，局部一致控制来自同一正紧段上更短时间的迹。
这些偏导连续，例如变形实盒时先以指数尾一致截断，再用有序根连续性。
因此同时伸缩的链式法则适用。

## 1　任意一组偶边值

固定 \(x\)，以 \(u\) 作单位，令
\[
 B_x(y)=u^4 yP(\infty,uy,u,u),\qquad
 \lambda_i(y)=B_x(y)-uE_i(uy,u,u).
\]
\(B_x\) 凸，因为它是 \(T^{-1}\log Z(Tu,yu,u,u)\) 在 \(T\to\infty\)
时的极限，而每项换轴后是 \(y\) 的凸函数。保留两轴无穷时的线性项。
由压强各轴非增，
\[
              B_x(y)\le y^{-3} b(x+\log y)\qquad(0<y\le1).       \tag{D1}
\]

用 \({\mathbb E}\) 表示圆周归一平均。取偶的实可测函数
\(v(\theta)\in[c,1]\)，固定 \(c>0\)。写
\[
     r={\mathbb E}v,\quad k={\mathbb E}(v\cos\theta),\quad
     \omega=1+\cos\theta,\qquad r\ge3k>0 .
\]
对每个有限有序根有
\[
             \boxed{\ \lambda_i(r)+k\,D^+\lambda_i(r)
                        \le {\mathbb E}[\omega B_x(v)] .\ }        \tag{D2}
\]
\(D^+\) 是右上差商。这里的自由度在于可同时选择实部的边值和相应的真空补偿。

**证明。** 在单位圆盘置
\[
 V(z)={\mathbb E}\left[\frac{e^{i\theta}+z}{e^{i\theta}-z}v(\theta)\right],
 \qquad
 L(z)={\mathbb E}\left[\frac{e^{i\theta}+z}{e^{i\theta}-z}B_x(v(\theta))\right].
\]
二者实轴上取实值，\(V(0)=r,\ V'(0)=2k,\ L(0)={\mathbb E}B_x(v)\)，
\(L'(0)=2{\mathbb E}(\cos\theta\,B_x(v))\)。
实部为正 Poisson 核下的平均，故
\(\Re L(z)\ge B_x(\Re V(z))\)。

下面沿用[有序根证明第 2 至 4 节](../../2026-12-12/physical-thermal85/ROOTS.md)
的行列式与角度步骤，说明这里改动的地方。
固定 \(\tau>0\)，实横轴的普通热指数幂和复化为
\[
 A_n(z)=e^{-n\tau L(z)}Z(n\tau u,V(z)u,u,u),\qquad n=1,2,\ldots .
\]
对 \(V\) 换作时间后，全纯迹的模至多为实部处的正迹。
去掉该实部处的首指数后，其余真空归一迹在 \(n\tau\ge\tau\) 非增。
所以 \(|A_n(z)|\le C_{\tau,x,c}\) 与 \(n\) 无关。这一步只用实盒谱和单轴复化，
没有假设多轴联合复化或单个能级的全局复支。
\[
              D(w,z)=\exp\{-\textstyle\sum_{n\ge1}A_n(z)w^n/n\}
\]
在 \(|w|<1\) 全纯无零。在紧子集其 \(w^m\) 系数受 \(A^m\) 控制，
实直径上由正谱乘积进一步受 \(A^m/m!\) 控制。为承接上述 ROOTS 第 2 节，
对任一半径 \(R<1\) 的上半圆盘，取直径的调和测度
\(1-(2/\pi)\arg[(R+z)/(R-z)]\) 为阶乘幂，下面反射。
用次调和最大值原理并在直径端点加任意小的正屏障，任意更小的闭盘上便有一致正的阶乘幂。
于是 \(D\) 在 \(w\) 整平面和 \(z\) 圆盘上联合全纯。

一切非零倒根 \(a\) 满足 \(|a|\le1\)。
对 \(\epsilon>0\)，由有限根群分解，\(\sup_a|\arg(1-e^{-\tau\epsilon}a)|\)
与零取最大后次调和。零聚点的贡献为零，非零根群用局部全纯多项式的根计重数。
实轴上此量为零，其他处至多 \(\pi/2\)。
故上半盘中由 \(\arg[(1+z)/(1-z)]\) 上控，下半盘反射。
端点屏障可用 \(\delta\Re(\sqrt\zeta+1/\sqrt\zeta)\)，
\(\zeta=(1+z)/(1-z)\)，最后令 \(\delta\downarrow0\)。
在实线段上分别对各有序根积分这个角度比较，如 ROOTS 第 4 节。
令 \(\tau\downarrow0\) 后得到
\[
 \left|\log\frac{L(s)+\epsilon-\lambda_i(V(s))}
                       {L(0)+\epsilon-\lambda_i(r)}\right|
                \le \log\frac{1+s}{1-s},\qquad 0\le s<1 .
\]
只用此式下侧，令 \(s\downarrow0\)，利用 \(V'(0)=2k>0\) 和实轴局部可逆，
有 \(2k D^+\lambda_i(r)\le L'(0)+2(L(0)+\epsilon-\lambda_i(r))\)。
再令 \(\epsilon\downarrow0\) 即得 (D2)。重根处无需指定穿越后的标号。

## 2　矩形导数

在 \((r,1,1,1)\) 以任意一根长边作时间。此时
\(\sum_i e^{\lambda_i(r)}=e^{G(r,x)}\)，用这个概率平均，记作横线。
三根长边的偏导相同，所以
\[
             3\overline{\lambda_i(r)}=G_x-rG_r .
\]
对 (D2) 取平均时，导数项可换成 \(kG_r\)。具体说，先对全迹取向右差商，
在单轴段上按 [ROOTS (R2)](../../2026-12-12/physical-thermal85/ROOTS.md)
控制 \(|\lambda_i(y)-\lambda_i(r)|\le C|y-r|(1+|\lambda_i(r)|)\)。
故指数的差商可由可求和的半时间迹乘一次多项式控制。取上极限后各项的
\(D^+\lambda_i(r)\) 的加权和至少为 \(G_r\)。这处理了不能逐项预设可微的情形。
由 (D1)、\(G_r(r,x)\le G_r(1,x)=F'/4\) 得
\[
 \begin{split}
 G_x&\le (r-3k)G_r+3{\mathbb E}[\omega B_x(v)]\\
    &\le (r-3k)F'/4+{\mathbb E}\{\Psi\, b(x+\log v)\},
          \qquad \Psi=3\omega v^{-3}.                            \tag{D3}
 \end{split}
\]
取长边作时间使横轴首指数与横轴导数出现在同一不等式内。
热时长 \(r\) 的凸性随后只用一次。

## 3　保留两个端点

令
\[
 \begin{gathered}
 d=1-r,\quad \alpha=1-(r-3k)/4,\quad \beta={\mathbb E}\Psi,\quad
 q=\beta/\alpha,\quad W(x)=\log K_r-\log K\ge dM(x)\ge0,\\
 L_b(x)={\mathbb E}\!\left[\Psi\int_{x+\log v}^{x} b(t)\,dt\right],\\
 H(x)=G(r,x)-(r-3k)F(x)/4+L_b(x)=\alpha F(x)-d b(x)+W(x)+L_b(x).
 \end{gathered}
\]
\(W\) 的下界来自 \(\log K_r\) 在 \(r=1\) 的切线。
(D3) 给出
\[
                 H'\le\beta b-(r-3k)(M_r-M)\le\beta b .          \tag{D4}
\]
由 \(e^{-4x}b(x)\) 非增，
\(L_b\ge b\,{\mathbb E}[\Psi(1-v^4)]/4=b[\beta-3(r+k)]/4\)。
又 \(\alpha-d=3(r+k)/4\)，因此
\[
                   H\ge \alpha\log K+\beta b/4+W.                 \tag{D5}
\]
在 \(0\) 到 \(X\) 积分，用 \(F(X)-F(0)=4(I-J)\) 给出
\[
 \boxed{\begin{split}
 I(X)+C_0 &\ge q^{-1}\log K(X)+ b(X)/4+W(X)/\beta+U(X),\\
 J(X)+C_1 &\ge (q^{-1}-1/4)\log K(X)+W(X)/\beta+U(X),\\
 U(X)&=\frac{r-3k}{\beta}\int_0^X(M_r-M)\ \ge0 .
 \end{split}}                                                     \tag{D6}
\]
常数可取 \(C_0=H(0)/\beta,\ C_1=C_0-F(0)/4\)。
特别地，若 \(q<4\)，则
\[
      F(X)\le q[I(X)+C_0]+(1-q/4)b(X),\qquad
      J(X)\ge (1-q/4)[I(X)-b(X)/4]-O(1).                           \tag{D7}
\]
这里的 \(b(X)\) 在大尖峰时必须保留。
