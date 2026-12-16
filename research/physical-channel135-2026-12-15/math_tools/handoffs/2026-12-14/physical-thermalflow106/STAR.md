# 单星作用差与立方盒的热秩增长

本页的原格解释依赖[同一裸位移尺度律](../../2026-12-13/physical-renorm91/SCALING.md)。对第 105 轮 [LOCAL (9)–(12)](../physical-masslower105/LOCAL.md) 的 \(L\) 不作改动。仍取短臂内部一个顶点的四条正向出边，每边相邻六张面的未乘裸强度 Wilson 价求和，四份再平均。平移平均后每张几何面恰计一次。始终保留完整 Gauss 迹、原表示、分支群与所有重数。

## 1　同一原格上的真实上端

先取 [GEO](GEO.md) 的长方盒，底长 \(l\) 为 4 的倍数，\(la\to u_0\)。写 \(x=\log(u/u_0),\ \ell=\log2\)。对任一固定有限前缀和相应的所有盒，在原格上固定 \(l\) 和各边格数，只改变
\[
          \beta=B_{N,p}-c_Gx,\qquad c_G=11C_A/(24\pi^2)>0.
\]
首个下标 \(N\) 此处指细化，前缀长度另计。对形状 \(I\) 令 \(\mathbb E_{I,x}\) 使用这一原格上的 \(l2^I\) 盒。令
\[
 D_{V,\rm raw}(x)=c_G l^4\sum_I 2^{\sum I}v_I
               \big(\mathbb E_{I,x}L-\mathbb E_{0000,x}L\big).
\]
由 [GEO (3)](GEO.md) 这与未减参考项的结果相同。对每一行都有实际的有符号积分上端
\[
 \boxed{\quad
  \lim_{\rm orig}\int_{n\ell}^{(n+1)\ell}D_{V,\rm raw}(x)\,dx
          =V_{n+1}-V_n=\frac{\mathcal A_n-B_n}{c}
                    \le \frac{\mathcal A_n}{c}. \quad}              \tag{23}
\]
例如 long 行右端为 \((4784/1647)j_{235,32}(n)\)，short 行只需时长 \(1,8,16\)，spectrum 行可用 [PREFIX (11)](PREFIX.md) 的非线性上端。各 \(v_I\) 允许有两种符号，若取绝对值则逐格体积项不再自动消去。

若坚持同一空间，置 \(V_s=l^3 2^{\sum s}\)，
\[
 C_{t,\rm raw}(x)=c_G\,l V_s
       \{\mathbb E_{(t,2^s),x}L-\mathbb E_{(1,2^s),x}L\}.
\]
这里圆括号内是**实际倍率**。在同一顶点四根出边的星形双线性力中，仍依 LOCAL (11) 计零 Casimir 的修正。单一正 Casimir 时，面价的较长圆减短圆换成力平方的短圆减较长圆，再乘 \(\beta/C_\rho\)。有
\[
 \begin{split}
  Y_{n+1}-Y_n
   &=\lim_{\rm orig}\int_{n\ell}^{(n+1)\ell}-2C_{2,\rm raw}(x)\,dx ,\\
  j_{s,T}(n+1)-j_{s,T}(n)
   &=\lim_{\rm orig}\int_{n\ell}^{(n+1)\ell}
     \left[\frac{T-2}{2}C_{T,\rm raw}
                  -\frac{T-1}{2}C_{T/2,\rm raw}\right]\!(x)\,dx .       \tag{24}
 \end{split}
\]
对原圆有 \(\partial_x\log Z_{t,\rm raw}=c_G tlV_s\mathbb E_t L\)。将 (23)、(24) 涉及的组合逐格求导、再积分即可。只需端点在同一历史上联合收敛。没有先对局部裸导数取逐点极限。在无隙反设以外，[PREFIX (8)](PREFIX.md) 也给
\[
      \sum_{n<M}\left|\lim_{\rm orig}\int_{n\ell}^{(n+1)\ell}
                             2C_{2,\rm raw}\right|
             \le C\left(1+\sum_{n<M}j_{s,16}(n)\right)
                 \quad(s=235,125).                                  \tag{25}
\]
因此单一短圆的星形差能用另一项同圆数据控制。令 \(M\) 增长前，一切积分均先固定本段、沿原历史先细格后大盒。使用相同原表上实尺度导数时也只需 [PROJECTION (17)](../physical-masslower105/PROJECTION.md) 的弱读法。

## 2　回到第 105 轮的 \(u^3\) 空间

本节以后改用时间单位 \(u/2\)，原格取 \(la\to u_0/2,\ V_s=(2l)^3\)。所有 \(C_t\) 都按这一单位。以下热权为首根归一热权，
\[
 \begin{gathered}
 \omega_i=uE_i(u^3)/2,\quad K_t=\sum_i e^{-t\omega_i},
 \quad X=K_1^2/K_2,\quad k=K_1/K_2,\quad d=\log k,\quad
 Q=K_{3/2}^2/(K_1K_2),\\
 \delta=1-Q,\qquad U=X\delta,\qquad w(x)=\log(1+\sqrt U),\qquad
 b(x)=u^4P(\infty,u,u,u),\quad F(x)=\log Z(u,u,u,u).
 \end{gathered}
\]
写 \(M_j=\langle\omega\rangle_j\) 为 \(K_j\) 的概率平均。用 [TRIANGLE (66)–(67)](../physical-masslower105/TRIANGLE.md)、热时长凸性、[ENDPOINT §1](../physical-masslower105/ENDPOINT.md)，有
\[
    M_2\le d\le\tfrac12\log X,\qquad
    d\le2w,\qquad b\le5000w,\qquad F'=4(b-2M_2).                    \tag{26}
\]
特别 \(F=b+\log X-2d\)。以 \(u/4\) 为时间在该立方空间用[第 105 轮 CUBE (6)](../physical-masslower105/CUBE.md)，再由 Jensen 得
\[
 \begin{split}
 M_1&\le2\log(K_{1/2}/K_1)\\
 &\le 2b(x)+128 b(x-\log4)+16\int_{x-\log4}^x d(v)\,dv .            \tag{27}
 \end{split}
\]
确实 \(\log K_{1/2}\le F(x-\log4)+64 b(x-\log4)\)，
\(\log K_1=F-b+d\)。差中的 \(F(x-\log4)-F(x)\) 用 (26) 积分。

在三根空间轴的[有序比较 (R2)](../../2026-12-12/physical-thermal85/ROOTS.md)中取左端 \(\tau u,\ 0<\tau\le1/2\)。则几乎处处
\[
  -a\,\omega_i-B\le\omega_i'\le(a+2)\omega_i+B,\quad
 a=\frac3{1-\tau}-1,\qquad B=\frac{3\tau^{-3}}{1-\tau}b(x+\log\tau).
                                                                    \tag{28}
\]
这里 \(a\) 从此处起指速度系数。按 [PROJECTION §2](../physical-masslower105/PROJECTION.md) 的证明，单轴的几何系数是 \(1/(1-\tau)\)，补偿差的斜率至多是补偿差除以 \(1-\tau\)。三条轴的补偿差各计两次，再乘 \(u/2\)，压强非增给所写 \(B\)。\(\omega_i\) 自身的一次尺度导数给正的一份。**在 \(\tau=1/2\) 时还能取 \(B=6\log K_1\)**。因为单轴未放宽前的补偿差乘 \(u\) 至多 \(\log K_1\)，由[换轴 (X1)](../../2026-12-12/physical-thermal85/RECTANGLES.md)。若有重根，始终按同一有序编号比较即可。

置
\[
       D=aM_1+(3a+4)d+4B,\qquad
       D_X=2aM_1+2(a+2)d+4B .
\]
同一个正时热迹的稍短时上端允许在实紧段内逐项弱微分，得
\[
       d'+ad+B\le D,\qquad (\log X)'\le D_X\le 2D .               \tag{29}
\]
第一条用 \(d'=-\langle\omega'\rangle_1+2\langle\omega'\rangle_2\)，第二条用 \((\log X)'=-2\langle\omega'\rangle_1+2\langle\omega'\rangle_2\)。这一步同时保留了正、负方向的不同速度。

## 3　不截断高能尾的加权热秩

令 \(y_i=k e^{-\omega_i}\)，则 \(\sum y_i=\sum y_i^2=X\)，普通时间一的概率为 \(p_i=y_i/X\)。令 \(r=\mathbb E_p\sqrt y=\sqrt Q\)。有
\[
 \sum_i y_i(1-\sqrt{y_i})_+^2
    \le\sum_i y_i(1-r\sqrt{y_i})^2=X\delta .                       \tag{30}
\]
这里 \(r\le1\) 及左侧只计 \(\sqrt y\le1\) 都有作用。保留双侧平方通常要付 \(2X(1-\sqrt Q)\)。

固定 \(\lambda>0\)，取
\[
 f_\lambda(y)=
    \int_0^{\min(y,1)}\frac{(1-\sqrt z)^2}{\lambda-\log z}\,dz,\qquad
 T_\lambda=\sum_i f_\lambda(y_i).
\]
于是 \(T_\lambda\le X/\lambda\)，几乎处处
\[
            T_\lambda'\le X\delta\max\{a,D/\lambda\}.             \tag{31}
\]
事实上，在 \(y_i<1\) 有 \(y_i'/y_i=d'-\omega_i'\le D-a\log y_i\)。乘上 \(f_\lambda'(y_i)y_i\) 后用 (30)。这是沿实表同时控制全部高能尾的步骤。逐项绝对导数在固定实紧段由 \(C y_i(1+\omega_i)\) 控制，再由较短时迹处理。可先截取固定编号段再取极限，(31) 不含截断能量或最大热秩。

若已知 \(T_\lambda\ge\eta X\) 于 \(\delta\le\epsilon\)，置
\[
      Z_*=\max(T_\lambda,\eta X).
\]
对几乎每点，第一分量活跃时 \((\log Z_*)'\le \eta^{-1}\delta\max(a,D/\lambda)\)。仅第二分量活跃时 \(\delta>\epsilon\)，使用 \((\log Z_*)'\le D_X\)。等值集上导数几乎处处一致。下面对 \(\lambda\) 给两种不同的选择。

## 4　实际的单权上端及有符号代价

这里取 \(\lambda=10^5\)，使用 \(\lambda T_\lambda\) 把权重恢复至一附近。令
\[
   f_\infty(y)=\int_0^{\min(y,1)}(1-\sqrt z)^2\,dz,\quad
   Z_*=\max\{\lambda T_\lambda,\eta X\},\quad
   \eta=105/1000,\quad \epsilon=181/1000.
\]
对全部 \(y\ge0\)，\(f_\infty(y)\ge (2y-y^2)/6\)。当 \(y\le1\) 时差为 \((2/3)y(1-\sqrt y)^2\)，其余时为 \((y-1)^2/6\)。设 \(r_0=10^{-6}\)。在 \(y\ge r_0\) 有
\[
 f_\infty(y)-\lambda f_\lambda(y)
      \le\lambda^{-1}\int_0^{\min(y,1)}(-\log z)\,dz\le15y/\lambda.
\]
对 \(y<r_0\) 只舍去 \((2y-y^2)/6\le y/3\)，由 (30) 其总损失至多 \(X\delta/[3(1-\sqrt{r_0})^2]\)。故 \(\delta\le\epsilon\) 时
\[
     \frac{\lambda T_\lambda}{X}
       \ge \frac16-\frac{15}{10^5}
                   -\frac{.181}{3(1-.001)^2}>.105 .
\]
在整个实轴都有 \(\eta X\le Z_*\le X\)。

将 \(Z_*\) 在初段 \([-\log 2,0]\) 的最大值一起计入，取
\[
 m(x)=\max_{-\log 2\le z\le x}\log Z_*(z),\qquad L=m(x)-\log\eta .
\]
在 \(x\ge0\) 的新最大值集上，\(\log X(x)\le L\)，之前的各点也满足同一上端。在这里用 (28) 的 \(\tau=1/2,\ B=6\log K_1,\ a=5\)。时间 \(5u/12\) 从空间 \((5u/6)^3\) 伸到 \(u^3\)，[换轴 (X2)](../../2026-12-12/physical-thermal85/RECTANGLES.md) 各付 \(7/5\)。故
\[
       M_1\le6\log(K_{5/6}/K_1)
                  \le 6\big[\tfrac{343}{125}L-\log K_1\big].
\]
代入 (29)，使用 \(\log K_1=\log X-d\)、\(d\le(\log X)/2\)，得到
\[
 \begin{aligned}
 D&\le82.32 L-6\log X+25d\le88.82 L,\\
 D_X&\le164.64 L-36\log X+50d\le153.64 L+11\log(1/\eta).
 \end{aligned}
\]
第二条末步必须用到当前正取最大值，因此 \(\log X\ge m(x)\)。由
\(88.82/\eta<850,\ 153.64/\epsilon<850\)，在两种活跃分量上均有
\[
        m'(x)\le850\,\delta(x)\,[m(x)+10^6] .
\]
这里常数也覆盖 \(\lambda a/\eta\)。不在最大值集时 \(m'=0\) 几乎处处。积分给**不需反设的实际全段上端**
\[
 \boxed{\quad
    \log\log\big(3+\max_{0\le x\le Y}X(x)\big)
                       \le850\int_0^Y\delta(x)\,dx+C_0 .\quad}      \tag{32}
\]
\(C_0\) 可依赖固定起点。第 105 轮 [TRIANGLE (68)](../physical-masslower105/TRIANGLE.md) 的对应系数是 \(2895\log30\)。

若无共同正隙，该文 (65) 第二条的逆否给 \(\int_0^Y X\delta\ge cY/\log Y\) 于充分大 \(Y\)。若 \(\max X\le\sqrt Y\)，已有 \(\int\delta\ge c\sqrt Y/\log Y\)，其余情况用 (32)。故
\[
      \int_0^Y\delta\ge\frac1{850}\log\log Y-O(1).
\]
对任意固定 \(\theta>0\)，定义
\[
       B_\theta(Y)=
        \lim_{\rm orig}\sup_{0\le z\le Y}
           \int_0^z\{\theta\delta_{\rm raw}-3C_{3/2,\rm raw}\}\,dx.
\]
按 \((\log(X/Q))'=-3 C_{3/2}\) 和紧段一致收敛，它等于实表上的同一前缀上确界。无共同正隙时，必有
\[
 \boxed{\quad
        B_\theta(Y)\ge \log Y+(\theta/850-1)\log\log Y-O_\theta(1).
       \quad}                                                      \tag{33}
\]
确实令 \(T(x)=\int_0^x\delta\)。令 \(B=B_\theta(Y)+\log(X(0)/Q(0))\)，则 \(\log X(x)+\theta T(x)\le B\)。只须考虑 \(B<2\log Y\)。在 \(X\le\sqrt Y\) 处，\(\int X\delta\le 2\sqrt Y\log Y/\theta\)。在其余点，(32) 已给 \(T(x)\ge (\log\log Y)/850-O(1)\)。用 \(e^{B-\theta T}\,dT\) 对后一部分积分，再用 \(\int X\delta\) 的下端即得。特别 \(\theta=851\) 的有符号费用沿一列不超过 \(\log Y+O(1)\) 就够。

## 5　加一个仅在绝对误差较大处起作用的对数权

对任意 \(A>2/\log(9/8)\)，有与 \(Y\) 无关的常数 \(C,C_0\) 使
\[
 \boxed{\qquad
   \log X(Y)\le C_0+G(Y),\qquad
       G(Y)=\int_0^Y\delta(x)\big[A+C\log(1+\sqrt{X(x)\delta(x)})\big]\,dx .
       \qquad}                                                    \tag{34}
\]
因此无共同正隙会迫使
\[
        G(Y)\ge\log Y-\log\log Y-O(1).                             \tag{35}
\]
这两式不预设热秩、任意首根斜率或 \(d\) 的上端。特别对每个固定 \(\mu>0\)，把 \(A+Cw\) 放宽成 \(C_\mu X^\mu\)，得到 \(\int_0^Y X^\mu\delta=o(\log Y)\) 沿一列即足够验收。式 (34) 的权重在 \(U\) 很小时趋近 \(A\)，在 \(U\) 大时只按其对数计费。

**证明。** 回到未经 \(\lambda\) 乘法的第 3 节。取固定 \(0<r<1/2,\ \epsilon=r^4\)，在 \(\delta\le\epsilon\) 时由
\(\mathbb E_p (1-\sqrt y)^2=2(1-\sqrt Q)\le2\epsilon\)，有
\[
 T_\lambda\ge\eta X,\qquad
      \eta=(1-2r^2) f_\lambda((1-r)^2)/(1+r)^2 .
\]
又
\[
       \lim_{\lambda\downarrow0} f_\lambda(1)
        =\int_0^\infty
        \frac{e^{-v}-2e^{-3v/2}+e^{-2v}}v\,dv
        =\log(9/8).
\]
末式把两组指数差各写成衰减率积分即可。先取 \(\tau,\lambda,r\) 充分小，固定到 \(a/\eta<A\)。以 \(Z_*=\max(T_\lambda,\eta X)\)，由 (29)–(31) 有
\[
          (\log Z_*)'\le A\delta+C\delta D.
\]
(26)–(28) 给 \(D\) 的上端为固定倍数的
\[
  w(x)+w(x-\log4)+w(x+\log\tau)+\int_{x-\log4}^x w .
\]
取 \(h=\max(\log4,\log(1/\tau))\)，在 \(x\ge h\) 且 \(\log Z_*\) 是 \([0,x]\) 上最大值时，所有 \(0\le s\le h\) 有 \(X(x-s)\le C_1 X(x)\)。这是因为 \(\eta X\le Z_*\le X/\lambda\)。若 \(\delta(x-s)\le\delta(x)\)，则 \(w(x-s)\le C_2w(x)\)。否则 \(\delta(x)w(x-s)\le\delta(x-s)w(x-s)\)。所以最大值的导数可用
\(A\delta(x)+C\delta(x)w(x)\) 及若干个固定平移的 \(C\delta w\) 和长度 \(\log 4\) 的积分支付。先对 \(x\) 积分，再交换非负量。初段只付固定常数，由此得到 (34)。于是
\[
        \int_0^Y X\delta\le (e^{C_0}/A)\big(e^{G(Y)}-1\big).
\]
再用 (65) 第二条的逆否即得 (35)。

**两项可分开的加强。** 若沿无界一列有
\[
  \int_0^Y\delta w=o(\log Y),\qquad
  \liminf\frac{\int_0^Y\delta}{\log Y}<\tfrac12\log(9/8),
                                                                    \tag{36}
\]
则由 (34)–(35) 在该列的子列上得到共同正隙。另一种用法是单独知道 \(d(x)\to0\)。这时 \(M_2\to0\)，按[第 93 轮局部压强 (L3)](../../2026-12-13/physical-cold93/LINEAR.md) 有 \(b\to0\)，(27)–(29) 给 \(D\to0\)。在第 3 节的两种活跃分量上于是最终有 \((\log Z_*)'\le A\delta\)。故 (34) 可令 \(C=0\)，此时 (36) 的第一条可以删去。这里 \(d\) 是时间 \(u/2,u\) 的首根归一对数迹差，未要求其可和。

同一证明保留有符号读数。把 (33) 中的 \(\theta\delta\) 换成 \(\theta G'\)，相应上确界记为 \(\widetilde B_\theta\)。若无共同正隙，则
\[
      \widetilde B_\theta(Y)
                \ge (1+\theta)(\log Y-\log\log Y)-O_\theta(1).     \tag{37}
\]
因为 \(X(x)\le C\exp[\min(G(x),\widetilde B_\theta-\theta G(x))]\)，且 \(\delta\,dx\le dG/A\)，将积分按两条直线交点分开即得。实表上 \(G'\) 全由原短圆三个时长决定，有限格可先算整个前缀再沿原限序取出。式 (37) 仍不提供真实冷端 \(\widetilde B_\theta\) 的独立上端。
