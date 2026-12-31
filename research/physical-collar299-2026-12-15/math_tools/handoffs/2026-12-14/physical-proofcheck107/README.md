# 第 107 轮正时间外推的独立复核

复核对象是[短时带权比较和正伸长](../physical-positive107/README.md)的 (1)、(9)、(15)、(21)、(23)。下文圆括号内的数字均指该稿。**这五式在所列输入下成立。** 没有发现需改动主系数的缺口。应保留三处量词。

* (9) 先固定 \(\rho,\gamma\)，再定 \(A\)，最后增大 \(q\) 的门槛。小盒中的左端也受起始物理尺度约束。
* (15) 必须按每个幂自己的热时长计误差。二重零点处理任意重数的近零段，高能无限尾仍须有可求和的热权。
* (21) 的固定 \(\varepsilon\) 在极限之后才可送零。(23) 的启动要取共同门槛，且每步都要保住旁观方向的奇标记。

独立结论分成三部分。§1–4 核查原证明。§5 绕开[面积审计](../physical-areaaudit106/README.md)的粗界 (H)，用首根分离直接闭合。§6–7 另给出在**有严格初值也允许**的分支上的加强。若单位立方的最低奇能量有限且无界，则它在整条后尾趋于无穷。对某一固定正整数 \(k\)，任意正紧空间盒内一致有
\[
 \boxed{\quad a_n(S)+\sum_{i\le k}w_{ni}(S)\le C e^{-cW_n},\qquad
                  w_{n,k+1}(S)\ge cW_n .\quad}                    \tag{A}
\]
这里按能量非降排序，重数全计。因此在每个固定正紧时空盒上 \(Z_n,K_n=k+O(e^{-cW_n})\)。对固定 \(v,Y,Z>0\)，令 \(W=W_n(v,Y,Z)\)。任取 \(L_n\ge1,\ \log L_n=o(W)\)，则
\[
 \boxed{\quad
      \liminf_n\inf_{1\le X\le L_n}
          \frac{W_n(vX,Y,Z)}{W_n(v,Y,Z)}\ge1 .
       \quad}                                                      \tag{B}
\]
(B) 让一根轴随层改变，另外两根保持在固定正紧盒。在 §1 所列输入上，(B) 的外推只需矩形普通谱和真实半移。与[同轮另一份证明](../physical-mark107/README.md)的固定伸长比较时，(B) 还给出了伸长范围，未推广到该稿的任意有理旁观缝。

## 1　输入和真实时间

保留[原相接口](../physical-roofaudit100/BRIDGE.md)和[面积审计 §1](../physical-areaaudit106/README.md)的原 Wilson 群、作用、运行、时钟、完整 Gauss 空间、中心、实表、联合整数角色、正核与两层相容提取。每个有限辅助形状组和有理缝先按原次序加细、扩盒。本文所有移动形状、取值次数和几何迭代都在同一张已取得的第二层实表中进行。

取 \(u_n=2^nu_0\)，记 \(V_S=\prod S_j\)，
\[
 a_n(S)=u_n^4V_S P(\infty,u_n S),\qquad w_{ni}=u_n E_i(u_n S),\qquad
 Z_n(t;S)=e^{ta_n(S)}K_n(t;S)=\sum_i e^{t(a_n(S)-w_{ni})}.
\]
\(Z\) 只减共同全无限四体积项。令 \(W_n(S)=\inf_{\mathbf m_i\notin(2\mathbb Z)^3}w_{ni}\)，无参 \(W_n\) 取单位立方，空集给 \(+\infty\)。无参 \(K_n\) 取 \(S_*=(4,8,32)\)，
\[
 X_n=K_n(1)^2/K_n(2),\quad
 J_n=\tfrac12\log[K_n(1)K_n(32)]-\log K_n(33/2),\quad
 h_n=K_n(1)[K_n(1)/K_n(32)]^{1/31}.
\]
全文假设 \(X_n J_n=O(1)\)。面积审计 §1 给 \(h_n\asymp X_n\ge1\)、\(|h_{n+1}-h_n|\le C\) 和 (2)。特别是固定正紧盒内
\[
 0\le a_n\le C,\qquad |Z_n-h_n|+|\partial_tZ_n|
     +\sum_i (w_{ni}-a_n)^2 e^{t(a_n-w_{ni})}\le C.
\]
一阶用稍大盒上的割线，二阶用中心差及 \(2(\cosh x-1)\ge x^2\)。全部谱项按正整数重数逐个计。

核查实际使用的接口如下。

1. [R2](../../2026-12-12/physical-thermal85/ROOTS.md) 的 \(g(x)=B(\tau)-B(x)\) 满足 \(0\le g(x)\le B(\tau)\le a_n(\tau,Y,Z)\)。沿[标记实支 (3)](../../2026-12-13/physical-shift87/LABELS.md)积分同一对数变化率，再用[联合延拓](../../2026-12-13/physical-seed89/PLANES.md)保持三个坐标。得双向 \(w'\le R[w+a_n(\tau,Y,Z)]\)，\(R=\max\{(x-\tau)/(x'-\tau),(x'-\tau)/(x-\tau)\}\)。只用有序根会丢失奇标记。固定正紧空间上，双向 \(W_n(S')\le C(1+W_n(S))\)，且只要一处有一条有限奇支，所有尺度和正空间都有。
2. 若空间最短边为 \(m\) 且 \(2^nm\ge1\)，将各边缩到 \(m\)，再取 \(2^j\le m<2^{j+1}\)，于第 \(n+j\) 层用立方上端和压强逐轴非增，得 \(a_n(S)\le C V_S m^{-4}\)。[短圆 (4)](../physical-hotrisk106/README.md) 在第 \(l\) 层固定正紧空间上给 \(|Z_l(t)-h_l|\le C e^{Ct^{-3}}\) 于 \(2^{-l}\le t\le1\)。[三角比较 T9](../physical-flataudit103/TRIANGLE.md) 的常数对形状、时长和 \(c>0\) 共用，取 \(c=e^{ta_n/2}\) 并乘 \(e^{ta_n}\) 正好给 (5)。它使 \(Z(t)-2Z(3t/2)+Z(2t)\) 中的 \(h_l\) 消去，毋须 \(\log h_l=o(W_n)\)。
3. 写 \(H_j(t;S)=2\sum_{m_{ij}\ \mathrm{奇}} e^{t(a_n-w_i)}\)，\(H\) 沿首根空间轴。[半移换轴](../../2026-12-13/physical-shear86/SEAM.md)给
\[
 Z_n(t;v,Y,Z)-Z_n(t/2;2v,Y,Z)
                  =H(v;t,Y,Z)-H(t/2;2v,Y,Z).
\]
其中 \(Z_n(t;v,Y,Z)=Z_n(v;t,Y,Z)\)。因此将边 \(\ell\) 减半、时间 \(t\) 加倍时，实际两份为 \(H(t;\ell,Y',Z')\) 和 \(H(\ell/2;2t,Y',Z')\)。若沿用加倍边时的时间参数，将漏掉一次换轴。所有 \(H\) 都含各自的真空因子。

原稿在无严格初值反设中取面积审计 (H) 的 \(W_n\le C h_n^2\log(2h_n)\)。为单独核对移动短端，以下改用更弱而无须反设的界
\[
                W_n(S)\le C_I16^n\qquad (S\in I) .                 \tag{C}
\]
只在一处存在有限奇支时用它。逐层把立方三边加倍，在第 \(j\) 层取左端 \(2^{-j/2}\)，从充分大的 \(j\) 起每轴 \(R\le2+C2^{-j/2}\)，加项 \(O(2^{3j/2})\)。换层乘二，除以 \(16^{j+1}\) 后各步倍率超量和加项均可求和。用固定紧盒双向比较即得 (C)。这一界也见[短圆核查 §2.2](../physical-hotrisk106/README.md)。

## 2　缩盒的体积、左端和短时费用

先用原稿的 \(S_0=(1,Y,Z),\ Y,Z\in\{1,2\}\) 和 \(S=S_0\) 或 \((1/2,Y,Z)\)。以下把 \(W_n(S_0)\) 换为任意有限下端 \(0<U\le W_n(S_0)\)，设 \(\Omega=U V_S/V_{S_0}\)。原稿用 \(U=W_n(S_0)\)。令
\[
 B_r(T)=Z_n(T/r^3;rS),\quad \nu=(w_i(rS)-a_n(rS))/r^3,\quad
 q=\Omega r^4,\quad T_r=A r^4q^{-1/4}
\]
其中 \(r\le1\) 为二的整数次幂。取最小二进 \(r'\) 满足 \((r')^4\ge4T_r\)，则 \((r')^4<64T_r\)，\(q'=\Omega(r')^4\asymp A q^{3/4}\)。只在 \(q\) 充分大时缩盒。

**三次倍率。** 从任意 \(\mathbf v\le S_0\) 改回 \(S_0\)，令 \(m=\min v_j\)，仅在 \(2^n\zeta m\ge1\) 时使用下式。在各步当前边长 \(x\) 处取左端 \(\zeta x\)，\(0<\zeta<1/2\)。若该步体积 \(V_j\) 增为 \(d_jV_j\)，则
\[
 \frac{w'}{d_jV_j}\le\frac1{1-\zeta}
            \left(\frac w{V_j}+C\zeta^{-3}m^{-4}\right).
\]
因为左端截面体积为 \(\zeta V_j\)，最短边至少 \(\zeta m\)。连续三次，保留终点奇性，再扣回 \(a_n(\mathbf v)\)，得到
\[
   w_i(\mathbf v)-a_n(\mathbf v)
       \ge (1-\zeta)^3(V_{\mathbf v}/V_{S_0})U
                         -C_\zeta V_{\mathbf v}m^{-4}.             \tag{D}
\]
每个亏量直接送回 \(S_0\)，不会随二进轮数累积倍率。

**两份亏量。** 在 \(s=r,r/2,\ldots,2r'\) 上按原空间轴标签操作。第 \(j+1\) 次减半的旧时间 \(t=2^jT/s^3\)，\(j=0,1,2\)。待改边 \(\ell=sS_i\)，已改的旁观边为 \(sS_b/2\)，未改的为 \(sS_b\)。当 \(\gamma T_r\le T\le2T_r\)，有 \(2t/s\le16T_r/s^4\le1/4\)。两份亏量逐坐标都能送回 \(S_0\)，且各自时间 \(d\)、空间体积 \(V\)、最短边 \(m\) 满足
\[
     dV=T V_S,\quad m\ge T/s^3,\quad dV m^{-4}\le V_S(s^4/T)^3 .
\]
在第二份中 \(d=\ell/2\)，新空间边为 \(2t\)，它在原来第 \(i\) 根轴的位置。这个位置不能随书写顺序改作另一根轴。

两份均留 \(\zeta d\) 付非零标记和。在 \(l=n+\log_2s\) 层，第一份用时间 \(c\zeta t/s\)，第二份的三个普通迹各以 \(2t/s\) 读时间，把 \(c\zeta\ell/(2s)\) 放到空间，其中 \(c=1,3/2,2\)。这样三个空间虽可不同，却都在同一固定正紧盒，减掉的是同一个 \(h_l\)。由 \(\zeta T/s^3\ge\zeta\gamma A\Omega^{-1/4}\) 和 (C)，取 \(A\) 足够大即可令所用物理左端与短时都不低于 \(u_0\)。由 (D)、(5)、(6) 得每份上端
\[
       C_\zeta\exp\{-(1-\zeta)^4\Omega T+C_\zeta(s^4/T)^3\}.
\]
先令 \((1-\zeta)^4>1-\rho/3\)，再令 \(C_\zeta/(\gamma A)^4<\rho/3\)。因为 \((s^4/T)^3/(\Omega T)\le(\gamma A)^{-4}\)，且 \(\Omega T\ge\gamma A q^{3/4}\)，\(O(\log(eq))\) 项连同常数可被剩下的 \(\rho/3\) 吸收。于是得到 (9) 的逐时精度
\[
 |B_r(T)-B_{r'}(T)|\le e^{-(1-\rho)\Omega T}
                         \qquad (\gamma T_r\le T\le 2T_r).
\]

同一证明对固定正紧盒 \(S_0\in I\) 一致，\(S\) 仍只允许原盒或首边减半。取 \(a>0\) 为 \(I\) 中最短边的共同下端。将 \(4T_r\) 改为 \(C_0 T_r\)，\(C_0\ge\max(4,4/a)\)。此时 \(2t/s\le1/C_0\le a/4\)，\((r')^4<16 C_0 T_r\)，其余只有常数变化。在 (C) 下为避免落到负层，可从固定 \(q_{\min}>\max(1,C_I)\) 起使用 \(q\)。增大递推门槛 \(Q\)，使 \(q\ge Q\) 时 \(q'\ge q_{\min}\)。这样 \(2^nr\ge(q/C_I)^{1/4}\ge1\)。起点 \(r=1\) 若 \(q<q_{\min}\)，由 (2) 直接作有界能窗计数即可。

## 3　逐幂付费和无限尾

在 \(l=n+\log_2 r\) 层，\(B_r(T)=Z_l(T/r^4;S)\)，所以 \(\xi=r^4\nu\ge-C\) 且 \(\sum_i\xi_i^2e^{-\xi_i}\le C\)。取 \(T=T_r\)，由 (9)、\(T_r/(r')^4\in(1/(16C_0),1/C_0]\) 及 \(h_l\) 增量界，得 \(B_r(T_r)=h_l+O(\log(eq))\)。在 \(r^4\) 处扣切线时，导数须乘 \(r^4-T_r\)，故只用到 \(r^4 B'_r(r^4)=O(1)\)。每根余量为
\[
    e^{-T_r\nu}\{1-(1+v)e^{-v}\},\qquad v=(r^4-T_r)\nu .
\]
大括号对所有实数非负，在 \(\nu\ge r^{-4}\) 时最终至少 \(1-\tfrac32 e^{-1/2}>0\)。故
\[
 \sum_{\nu\ge r^{-4}}e^{-T_r\nu}\le C\log(eq),\qquad
 \#\{r^{-4}\le\nu\le8/T_r\}\le C\log(eq).                           \tag{E}
\]
在 \(r'\) 处独立应用这个论证只需 \(q'\) 达到 (E) 的固定门槛。

取 \(0<\varepsilon<1/4,\ \rho=\varepsilon/4,\ e^{-\varepsilon D/4}\le1/32,\ \gamma=e^{-D}\)，再固定 \(A\)。沿用 (13) 的
\[
 J_r^*=(1-\varepsilon+q^{-1/12})\Omega,\quad
 \theta=D/\Omega,\quad p=e^{-\theta J_r^*},\quad p'=e^{-\theta J_{r'}^*},
 \quad N=\lfloor T_r/\theta\rfloor,\quad k=\lceil N(p+p')/2\rceil .
\]
因 \(q'/q\to0\)，最终 \(\Delta=p-p'\ge c_D(q')^{-1/12}\)，\(\gamma\le p'<p<1\)，\(N\theta\ge T_r/2\)，\(1\le k\le N-1\)。写 \(a=e^{-(1-\rho)D}\)，从 \(J_{r'}^*\le(1-\varepsilon/2)\Omega\) 得 \(Na\le k/32\)。令
\[
 G(y)=\sum_{j=k}^{N-1}\binom Nj y^j(1-y)^{N-j},\qquad P(y)=G(y)^2.
\]
对 (14) 另取一个上端，方法是在每项插入 \(e^{2(j-k)}\ge1\)。对 \(\|F\|_a=\sum_m|f_m|a^m\) 有
\[
     \|G\|_a\le e^{-2k}(1+(1+e^2)a)^N
        \le e^{-[\,2-(1+e^2)/32\,]k}\le e^{-3k/2}.
\]
故 \(\|P\|_a\le e^{-3k}\)。每个非零系数有 \(2k\le m\le2N\)，从而
\(\gamma T_r\le 2k\theta\le m\theta\le2T_r\)。每一正时刻的两迹绝对可和，有限次线性组合与求和可交换。(9) 在 \(m\theta\) 给 \(a^m\)，遂有 (15)，差至多 \(e^{-3k}\)。

**两端检查。** 在 \(0\le y\le1\) 时，中心化伯努利的对数矩母函数在零处值和斜率消失，二阶导数至多 \(1/4\)。用参数 \(\pm2\Delta\) 即得指定单侧越过 \(N\Delta/2\) 的概率至多 \(e^{-N\Delta^2/2}\)。\(k-1<N(p+p')/2\le k\) 消除端点舍入问题。左表在 \(8/T_r\le\nu\le J_r^*\) 有
\(P\ge(1-e^{-N\Delta^2/2}-e^{-4})^2\ge9/10\)。此处 \(N\Delta^2\gtrsim q^{3/4}(q')^{-1/6}\to\infty\)。左表其余实根用非负性。

右表分成三段。

* \(\nu<(r')^{-4}\)。令 \(y=e^{-\theta\nu}\)。此时 \(T_r|\nu|\le C\) 且 \(N|1-y|\le C T_r|\nu|\)。因为 \(j=N\) 已删，所有 \(y>0\) 都有 \(|G(y)|\le N|1-y|(1+2|1-y|)^{N-1}\)。于是 \(P(y)\le C((r')^4\nu)^2\)，对这一段 \(e^{-(r')^4\nu}\ge e^{-1}\)，由 (7) 求和只付 \(O(1)\)。在 \(y>1\) 时没有使用概率解释。
* \((r')^{-4}\le\nu\le J_{r'}^*\)。\(P\le1\)，只付本段根数 \(C_{r'}\)。
* \(\nu>J_{r'}^*\)。先取固定 \(B_D\) 大到 \(B_D D\gamma\ge\log4\)。在 \(\nu\le B_D\Omega\) 内，\(P\le e^{-c_D N(q')^{-1/6}}\)，而 \(T_{r'}\nu\le C N(q')^{-1/4}\)。因 \(1/4>1/6\)，前者最终不超过 \(e^{-T_{r'}\nu}\)。在更高段有 \(P\le4^N e^{-2k\theta\nu}\)，且 \(k\theta\nu\ge N\log4,\ k\theta\ge\gamma T_r/2\ge T_{r'}\)。仍有同一可求和上端。由 (E) 在 \(r'\) 计费，整段 \(O(\log(eq'))\)。把统一的小概率直接乘无限重数会失去这一步。

补回左表 (E) 所数的低段。\(C_r=\#\{r^{-4}\le\nu\le J_r^*\}\) 满足
\[
 C_r\le(10/9)C_{r'}+O(\log(eq)),\qquad
 \log(eq')\le(4/5)\log(eq)
\]
于充分大的 \(q\)。乘积 \(8/9<1\)，停止时 \(1\le r^4\nu\le2Q\)，每根的二阶权有固定正下端。回代到 \(r=1\) 得到略扩展的 (12)
\[
 \boxed{\quad
 \#\{1\le w_{ni}(S)-a_n(S)\le(1-\varepsilon)U V_S/V_{S_0}\}
          \le C_{I,\varepsilon}\log(e+U),\qquad
          0<U\le W_n(S_0)<\infty .
 \quad}                                                            \tag{F}
\]
允许 \(U\) 低于第一奇能量。这一量词在 §6 有用。

## 4　右伸长、旁观约定和启动

先取 \(v=1\)，\(W=W_n(1,Y,Z)\to\infty\)。令
\[
 F(t)=Z_n(t;1/2,Y,Z)-Z_n(t/2;1,Y,Z)
     =H(1/2;t,Y,Z)-H(t/2;1,Y,Z).
\]
在 \(1-\varepsilon\le t\le1\) 从 \(t\) 伸到 1，以 \(\varepsilon t\) 作左端。倍率倒数 \((1-\varepsilon)t/(1-\varepsilon t)\ge(1-\varepsilon)t\)。第一项的奇根满足 \(w-a_n\ge (1-\varepsilon)t W-C_\varepsilon\)，第二项至少 \(W-C\)。各留时间比例 \(\varepsilon\)，用 (2)、(5) 付非零标记和，得 (19) 的 \((1-\varepsilon)^3\) 系数。

把两表写成 \(e^{-t\omega}\)。第一表 \(\omega=w-a_n\)，第二表 \(\omega=(w-a_n)/2\)。在 \(1-\varepsilon\le t\le2\) 取 \(B=(1-\varepsilon)W/2\)。

* \(\omega>B\) 时，先留时间 \(\varepsilon\) 给 \(\sum_{\omega>B}\omega^2 e^{-\varepsilon\omega}\le C_\varepsilon\)，故总尾 \(\le C_\varepsilon e^{-(1-2\varepsilon)B}\)。第二表的二阶权含 \(1/4\) 及时间 \(\varepsilon/2\)。
* \(1<\omega\le B\) 时，(F) 分别用 \(\Omega=W/2\) 和 \(W\)。后一表的未缩放上端为 \(2B\)。两段合计 \(M=O_\varepsilon(\log(e+W))\)。
* \(\omega\le1\) 时，\(-C\le\omega\le1,\ \sum\omega^2\le C\)。每一层仅有限个此类根。保留泰勒多项式到 \(m=\lceil4W/\log(e+W)\rceil\)，绝对余项和至多 \(C C_1^{m+1}\sum\omega^2/(m+1)!\le e^{-2W}\)。这里 \(m\log m=(4+o(1))W\)。零次与一次系数无需统一上端。

于是原样保留中段、合并低段多项式所得 \(f\) 满足 (20)，因为 \((1-2\varepsilon)(1-\varepsilon)\ge1-3\varepsilon\)。更一般地，在固定 \(1\le X\le X_0\) 处读 \(f(X)\)，把余项常数改为依赖 \(X_0\)。取 \(d=m+1+M,\ L=\lceil(X-1+\varepsilon)d/\varepsilon\rceil,\ \delta=(X-1+\varepsilon)/L\)。节点 \(t_j=1-\varepsilon+j\delta\) 的前 \(d\) 项均在已知小量段，末点为 \(X\)。生成函数分母
\[
 Q(z)=(1-z)^{m+1}\prod_{\ell\le M}(1-e^{-\omega_\ell\delta}z)
\]
使分子次数小于 \(d\)，其系数绝对和至多 \(d2^d\max_{j<d}|f(t_j)|\)。由各倒根在 \([0,1]\)，\(Q^{-1}\) 的第 \(j\) 项介于 0 和 \(\binom{j+d-1}{d-1}\) 之间。故末点放大至多
\(d2^d\binom{L+d-1}{d-1}=\exp[O_{\varepsilon,X_0}(d)]\)。因 \(d=o_\varepsilon(W)\)，补回误差后得 (21) 的一致形式
\[
 |F(X)|\le \exp\{-(1-3\varepsilon)W/2+o_{\varepsilon,X_0}(W)\}
                          \qquad (1\le X\le X_0).
\]近碰撞、重根和有符号的差都允许。

**旁观方向。** 在 \(A=(1/2;X,Y,Z)\) 和 \(B'=(X/2;1,Y,Z)\) 各取单移 \(1\) 或双移 \(1,j\)。取旁观边长 \(s\)，原时间生成元 \(e=(1/2,X/2,\sigma s/2)\)，另外两根为 \(x=(0,X,0)\)、\(y=(0,0,s)\)，其中 \(\sigma=0,1\)。新空间生成元 \(x'=2e-x-\sigma y\)，反解 \(x=2e-x'-\sigma y\)，格基互换且行列式模为一。故两种扭迹均相等，\(H_{1j}-H_1\) 在两端相同。逐个编号 \(h_i=2\mathbf1_{m_i\ \mathrm{奇}}\)，\(h_{1j}=2\mathbf1_{m_1+m_j\ \mathrm{奇}}\) 给
\[
 H_j(A)\le H_{1j}(A)+H_1(A)
          \le 2H_1(A)+H_j(B').
\]
这里 \(H_1(A)\le |F(X)|+H_1(B')\)。在 \(X=2\) 处 \(H_i(B')\le C e^{-3W/4}\)，一般 \(X\ge1\) 只需留 \(\varepsilon/2\) 的固定时间即得 \(C_\varepsilon e^{-(1-\varepsilon)W/2}\)，利用 \(W-a_n>0\) 处理任意较长时间。每个有奇分量的编号至少贡献 \(2e^{-w_i/2}\)。由正整数重数和 \(a_n\ge0\) 得
\[
 \inf_{1\le X\le X_0}W_n(X,Y,Z)\ge(1-3\varepsilon)W-o_{\varepsilon,X_0}(W).
\]
首边为 \(v\) 时改用 \(Z_n(vt;v/2,Y,Z)-Z_n(vt/2;v,Y,Z)\)，频率和两处截断 \(1,B\) 都乘 \(v\)，泰勒次数取 \(\lceil4(1+v)W/\log(e+W)\rceil\)，最终除回 \(v/2\)。同一推导在固定正紧盒上一致。

**启动。** 对 \(Y,Z\in\{1,2\}\) 取 \(\varepsilon=1/40\)。\(1-3\varepsilon=37/40>9/10\)，故有共同晚层和有限 \(W_0\)，使每次单轴加倍在起点 \(W\ge W_0\) 时至少保留 \(9/10\)。若没有共同门槛，可从违反者取同时 \(n,W\to\infty\) 的序列。立方起点取 \(W_n\ge(10/9)^2 W_0\)，使前两次的终点仍够启动。第三步后才把时间单位乘二，于是
\[
             W_{n+1}=2W_n(2,2,2)\ge (729/500) W_n.                \tag{G}
\]
\(729/500>1\) 保证总门槛永久保持。这就核准 (23)。无严格初值时，若使用面积审计 (H)，(G) 与 \(W_n=O((n+1)^2\log(n+2))\) 冲突。于是后尾有界。立方置换把一条奇支改为第一坐标奇，再以 (3) 搬到 \((4x,Y,Z)\)。由[真实方形比较 (2)](../physical-extremal103/README.md)，
\[
 D_n=Z_n(4x;x,Y,Z)-Z_n(2x;2x,Y,Z)
        \ge H_n^{1/4}(x;4x,Y,Z)\ge e^{-C(1+W_n)}.
\]
\(H_n^{1/4}\) 是第一轴四分之一移的亏量，奇编号系数恰为一。得到 (1)，且在固定正紧的 \(x,Y,Z\) 上可统一取下端。

## 5　不调用面积审计 (H) 的闭合

本节起允许已有严格初值。只用 §1 的上游条件、(C)、(F)、(G) 及[压强 P3](../../2026-12-12/physical-thermal85/PRESSURE.md)。

若 \(W_n=+\infty\) 在一处成立，沿实支所有形状均无奇编号，半移给 \(Z_n(t;S)=Z_{n+1}(t/16;S)\)。令 \(t\to\infty\) 比较最大原指数，得 \(a_n(S)=a_{n+1}(S)/16\)，由 (2) 迭代为零。此时 \(K_{n+1}(1;S)=K_n(16;S)\le K_n(1;S)\)。本节末的立方验收直接适用。

现设所有 \(W_n\) 有限且 \(\limsup W_n=\infty\)。(G) 保证整条后尾几何增长，故 \(h_n=O(n+1)=O(\log(e+W_n))\)。简写 \(W=W_n\)。对紧空间 \(S\) 记
\[
 A(t)=Z_n(t;S)=\sum e^{t\lambda_i},\quad
 B(t)=Z_n(t/8;2S)=Z_{n+1}(t/16;S)=\sum e^{t\mu_i}.
\]
紧时段中三次半移的所有空间均在固定正紧盒上。双向 (3) 给奇能量下端 \(cW-C\)，留一半时间付 (2)、(5)，故每个固定正紧时间段均有
\[
                 |A(t)-B(t)|\le C e^{-c W}.                       \tag{H1}
\]
对 \(a=a_n(S)\) 有 \(\lambda_1=a,\ \mu_i\le a_n(2S)/8\le3a/4\)。末步依次将 \(2S\) 的三根有限边放至无穷。由 P3，每次压强差至多为相应边先缩半时压强差的 \(1/4\)，且后者由逐轴单调性至多为 \(P(\infty,u_nS)\)。这对非立方也成立。

**用正多项式分离首根。** \(a=0\) 时无须分离。取足够小的固定 \(\sigma>0\)，令 \(I=\{i:\mu_i\ge-\sigma W\}\)，\(R=\#\{i:\mu_i\ge-1\}\)。由 (2)，\(1\le R\le C(h_n+1)\) 对充分晚的 \(n\) 成立。其余 \(I\) 中的根在 \(2S\) 上满足 \(8<-8\mu_i\le8\sigma W\)，由 \(W_n(2S)\ge cW-C\) 和 (F) 可取 \(\sigma\) 使其总数至多 \(C\log(e+W)\)。置
\[
 d=1+|I|,\quad \alpha=e^{a/d},\quad \beta_i=e^{\mu_i/d},\qquad
 P(y)=y^d\prod_{i\in I}\left(\frac{y-\beta_i}{\alpha-\beta_i}\right)^2 .
\]
在 \(y\ge0\) 有 \(P\ge0\)，\(P(\alpha)=e^a\ge1\)。只求 \(1\le j/d\le3\) 的迹。\(\alpha-\beta_i\ge a/(4d)\)，且在 \(\mu_i<-1\) 时至少 \(1-e^{-1/d}\ge1/(2d)\)。由 \(a\) 有界，
\[
        \log\|P\|_1\le C d\log(2d)+2R\log^+(1/a).
\]
\(I\) 外的 \(\sum P(\beta_i)\le\|P\|_1 e^{-\sigma W/2}B(1/2)\)，而 \(B(1/2)\le h_n+C\)。再对两份完整多项式和使用 (H1)，得
\[
       1\le C(1+h_n)\|P\|_1 e^{-c'W}.
\]
因 \(d=O(\log(e+W))\)，第一轮推出 \(a_n(S)\le C\exp[-cW/\log(e+W)]\)。这一步未使用热秩有界。

在 (H1) 中取 \(t=16\)，由 \(a_n\ge0\)、\(K_n(16;S)\le K_n(1;S)\) 及 \(K_n(1;S)\le h_n+C\) 得
\[
 K_{n+1}(1;S)\le K_n(1;S)+C\exp[-c W_n/\log(e+W_n)].
\]
由 (G) 误差可求和，故 \(K_n(1;S)\) 有界。取 \(S=S_*\)，由 (2) 及 \(a_n(S_*)\) 有界，得到 \(h_n\) 有界。回到同一多项式，此时 \(R=O(1)\)，遂有
\[
                         a_n(S)\le C e^{-c W_n}                    \tag{H2}
\]
于每个固定正紧空间盒内一致成立。

**验收。** 令 \(Y_0\) 上控充分晚的单位立方 \(K_n(1;1,1,1)\)，取固定整数 \(M>65536(2Y_0)^3\)。从单位立方在时间一将三边依次伸到 \(M\)。每步以伸长方向读时间，对数迹增量至多是增量长度乘该方向首指数，由压强单调至多付空间体积增量乘 \(b_n=a_n(1,1,1)\)。故 \(K_n(1;M,M,M)\le Y_0e^{M^3 b_n}<2Y_0\) 最终成立。按[立方验收及原相接口](../physical-roofaudit100/BRIDGE.md)取得严格有限初值。无穷奇能量情形的 \(b_n=0\) 给相同验收。这样从 (G) 即可独立闭合 (1)，没有借用面积审计 (H) 或预设首指数消失。

## 6　全部普通根的低段和缺口

只考虑 \(W_n<\infty,\ \limsup W_n=\infty\)。以下先在单位立方证明 (A)，简写 \(w_{ni}=w_i\)，\(K_n(t)\) 在本节单独表示单位立方。由 (H1)、(H2)、紧盒迹有界，
\[
 |K_n(t)-K_{n+1}(t/16)|\le C e^{-cW_n}                              \tag{I}
\]
对每个固定正紧时段一致成立。以 \(16t\) 代入，有 \(K_{n+1}(t)\le K_n(t)+Ce^{-cW_n}\)。加上从该层开始的误差尾和得到非增序列，故每个 \(t>0\) 的 \(K_n(t)\) 收敛。极限非增并在 \(t\mapsto16t\) 下不变，因而是同一个常数。

**低根整数。** \(K_n(1)-K_n(2)\to0\) 使每个固定正紧能窗最终无根。取 \(N_n=\#\{w_i\le1\}\)，逐项有
\[
          |K_n(1)-N_n|\le C[K_n(1)-K_n(2)].
\]
在 \(w_i\le1\) 用 \(e^{-w_i}\ge e^{-1}\)，在 \(w_i>1\) 用 \(1-e^{-w_i}\ge1-e^{-1}\)。故整数 \(N_n\) 最终等于某个 \(k\ge1\)，前 \(k\) 根一致趋零，\(v_n=w_{n,k+1}\to\infty\)。因最低奇根有限且在后尾高于 1，\(v_n\) 有限。

**对各较小能窗重新取 (F)。** 固定足够小的 \(\eta>0\)。当 \(1\le R\le\eta W_n\) 时取 \(U=2R\le W_n\) 及 \(\varepsilon=1/8\)，用有界热迹补上 \(w-a_n<1\) 段，有
\[
                 \#\{w_i\le R\}\le C\log(e+R).                   \tag{J}
\]
不能把 (J) 右边统一放大为 \(\log(e+W_n)\) 后再估以下倒数和。

**低根的总能量。** 设 \(E_n=\sum_{i\le k}w_{ni}\)。把 (I) 两份表的频率写作 \(r=w_{ni}\) 和 \(r=w_{n+1,i}/16\)。两表各有前 \(k\) 根趋零，余根最终都大于 1。取足够小的固定 \(\sigma>0\)，将两表所有 \(1<r\le\sigma W_n\) 的根合并成含重数的表 \(J\)。由 (G) 和两层的 (J)，对 \(1\le R\le\sigma W_n\) 有 \(\#\{r\in J:r\le R\}\le C\log(e+R)\)。故
\[
        d=1+|J|=O(\log(e+W_n)),\qquad
        \sum_{r\in J}r^{-1}\le C\sum_{j\ge0}(1+j)2^{-j}<\infty .
\]
这里的常数对 \(n\) 一致。取
\[
       P(y)=d\,y^d(1-y)\prod_{r\in J}
                 \left(\frac{y-e^{-r/d}}{1-e^{-r/d}}\right)^2 .
\]
\(J\) 段全部消去，\(\log\|P\|_1=O(d\log(2d))=o(W_n)\)，因为 \(1-e^{-r/d}\ge1/(2d)\)。全部幂仍在 \(d,\ldots,3d\)。在 \(r>\sigma W_n\) 以 \(y^d\) 的一半截尾，余下一半按固定时间有界热迹求和，故 (I) 给两份低根的 \(P\) 和之差至多 \(Ce^{-cW_n}\)。

对任意 \(x\downarrow0\) 一致有 \(P(e^{-x/d})=x(1+O(x))\)。确实每个乘积因子在平方前等于 \(1-z_r\)，其中
\[
    0\le z_r=\frac{1-e^{-x/d}}{1-e^{-r/d}}
                     \le Cx(d^{-1}+r^{-1}),\qquad \sum_{r\in J}z_r\le Cx.
\]
其余因子 \(d e^{-x}(1-e^{-x/d})=x(1+O(x))\)。两表前 \(k\) 根已知趋零，故最终
\[
           E_n\le \tfrac18 E_{n+1}+C e^{-cW_n}.
\]
例如取低段乘数在 \([3/4,5/4]\) 内，\((5/3)/16<1/8\)。由 \(E_n\le k\) 及 (G) 向未来迭代，得 \(E_n\le C e^{-cW_n}\)。这个多项式只用于非负频率的真空归一迹，已先用 (H2) 支付原迹换回费用。

**第 \(k+1\) 根。** 记 \(T_n(t)=\sum_{i>k}e^{-tw_{ni}}\)。用 (I) 和刚证低根估计，
\[
 e^{-v_{n+1}/16}\le T_{n+1}(1/16)
   \le C\log(e+v_n)e^{-v_n}+C e^{-cW_n}.                           \tag{K}
\]
最后一步将 \(v_n\le w\le\eta W_n\) 按 \([v_n+j,v_n+j+1)\) 分段，用 (J) 于右端与 \(\eta W_n\) 的较小值。其余 \(w>\eta W_n\) 留半时间用 \(K_n(1/2)\) 上端。若 \(v_n>\eta W_n\)，第一段为空。

再从立方一条最低奇支逐轴加倍，统一取左端 \(L W_n^{-1/4}\)。由 (C) 可固定 \(L\) 使其物理长度至少为 \(u_0\)。每轴倍率 \(2+O(W_n^{-1/4})\)，加项 \(O(W_n^{3/4})\)。换层得
\[
           W_{n+1}\le16W_n(1+C W_n^{-1/4}).                       \tag{L}
\]
设 \(r_n=v_n/W_n\)。若 \(r_{n+1}\le\delta\)，充分晚时 \(v_{n+1}/16\le2\delta W_n\)。选 \(0<2\delta<c\) 小于 (K) 的指数常数，指数误差可吸收入左端一半。故
\[
     v_{n+1}/16\ge v_n-C\log(e+v_n),\qquad
     r_{n+1}\ge r_n\left[1-C W_n^{-1/4}
                            -C\log(e+v_n)/v_n\right].
\]
增大起始层使方括号至少 \(1/2\)，同时使这些步上 \(v_{n+1}\ge8v_n\)。沿任意一段连续满足 \(r_{j+1}\le\delta\) 的步，括号损失总和由 (G) 和该段八倍增长一致控制。乘积遂有与段长、段首无关的正下端。取任一不可再向左延伸的连续段，其起点 \(r_j\) 或大于 \(\delta\)，或是选定晚层的固定正值。故 \(\liminf r_n>0\)，证明单位立方的 (A)。

将单位立方逐轴送到固定正紧盒 \(I\)。在途空间和每步左端截面可全取在稍大的固定正紧盒。(H2) 一致控制加项。双向 (3) 沿全部编号给前 \(k\) 个能量仍至多 \(Ce^{-cW_n}\)，其余至少 \(c'W_n\)，故 (A) 成立。任一固定正紧时间段用半时间截尾，得到 \(K_n,Z_n=k+O(e^{-cW_n})\)。此处 \(k\) 是第二层实表的低谱编号数，未断言每张有限原格的真空重数等于 \(k\)。

## 7　把单轴伸长放到随层增长的范围

设 \(v,Y,Z\) 在固定正紧盒，\(W=W_n(v,Y,Z)\asymp W_n\to\infty\)。沿用 §4 的
\[
 F(t)=Z_n(vt;v/2,Y,Z)-Z_n(vt/2;v,Y,Z),\qquad t\ge1-\varepsilon.
\]
两份频率为 \(v(w-a_n)\) 与 \(v(w-a_n)/2\)。删去 \(\omega>(1-\varepsilon)vW/2\) 的两尾后，记差为 \(f\)。在整个半轴上删去的绝对量至多 \(C_\varepsilon e^{-(1-3\varepsilon)vW/2}\)，由 §4 的固定短时二阶权。\(1-\varepsilon\le t\le1\) 时 \(f\) 有同一上端。

由 (A) 两表一共 \(2k\) 个低根，\(|\omega|\le C e^{-cW}\)。由 (A)、(F)，剩下的中段至多 \(M=O_\varepsilon(\log(e+W))\) 个根，每个 \(\omega\ge c_1 W\)。现在保留全部 \(d=2k+M\) 个有限指数，不做泰勒截断。任取 \(X\ge1\)，用 §4 的 \(L,\delta\)，有
\[
          \frac{\varepsilon}{d+1}\le\delta\le\frac{\varepsilon}{d},
          \qquad L\le1+Xd/\varepsilon .
\]
生成函数分母为 \(Q(z)=\prod(1-e^{-\omega\delta}z)\)。前 \(d\) 项给分子系数绝对和上端 \(d3^d\sup_{[1-\varepsilon,1]}|f|\)。对 \(0\le j\le L\)，低根几何级数的乘积在 \(j\) 次系数至多
\(\binom{j+2k-1}{2k-1}e^{C X e^{-cW}}\)。中段几何级数的乘积**全部系数和**至多
\[
         (1-e^{-c_1 W\delta})^{-M}\le2
\]
于充分大的 \(W\) 一致成立，因为 \(W\delta\gtrsim_\varepsilon W/\log(e+W)\)。卷积取末点后得
\[
 |F(X)|\le
 \exp\{- (1-3\varepsilon)vW/2
       +C_\varepsilon\log(e+W)+(2k-1)\log(1+X)+C X e^{-cW}\}.
\]
只按 \(2k\) 个低根付终点多项式增长是关键。如果把全部中段倒根均以 1 上控，所得损失会含 \(M\log(1+X)\)。

§4 两份真实扭迹仍可用，且原空间上的 \(H_j(vX/2;v,Y,Z)\le C_\varepsilon e^{-(1-\varepsilon)vW/2}\) 对 \(X\ge1\) 一致。新空间只需 \(a_n(vX,Y,Z)\ge0\)，没有在增长的盒上套紧盒估计。得到
\[
 W_n(vX,Y,Z)\ge (1-3\varepsilon)W-C_\varepsilon\log(e+W)
      -\frac{2(2k-1)}{v}\log(1+X)-C X e^{-c W}.
\]
先令 \(n\to\infty\)，后令 \(\varepsilon\downarrow0\)，即 (B)。当 \(X\) 取固定小指数率 \(e^{\alpha W}\) 时，若 \(0<\alpha<c\)，同样保留 \(1-2(2k-1)\alpha/v\) 的比例下端。这里未主张多根空间轴同时超出固定正紧盒。

## 8　反向例、使用边界和复算

* 单靠 (7) 不能计零频重数，故 (15) 的 \(G\) 不可补入 \(j=N\)。即使各频率非零，\(N_0^2\) 份 \(1/N_0\) 的二阶和为一，一阶和为 \(N_0\)。脚本另用两种符号、相等重数使一阶和抵消。
* 对 \(\nu_i=i\) 的谱，每个正时迹均有限，常数尾界的无穷和发散。保留正时指数可做几何求和。对右推只需分母倒根上端。反向恢复一个倒根 \(2^{-80}\) 的上一步就能放大 \(2^{80}\)。
* (1) 的充分判据仍要求 \(X_nJ_n=O(1)\) 及同一相容 Wilson 表。向指定支撑相回传还用原相接口的第一层近似、反射词与满支撑输入。(A)、(B) 只在有限无界奇能量分支上推出，未验证真实 Wilson 运行进入该分支。有限算例只检验局部代数，不构成原群的有限格证书。

从项目根运行下列命令。脚本仅用 Python 标准库作确定性精确算术，输入均在代码中，离线且不写文件。

~~~sh
python3 -I -B math_tools/handoffs/2026-12-14/physical-proofcheck107/check.py
~~~

脚本覆盖逐轴减半的真实时间、二进层门槛、带权系数和可和尾、近零重数、两种格基与三次启动、首根分离、普通低根乘积、小比值连续段的乘积和远节点递推。相容提取、上游 Wilson 输入和趋于无穷的论证依正文及所列原稿。
