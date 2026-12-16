# 第 112 轮独核　反演、伸长平均和长度为 \(S^{1/9}\) 的纵整数窗

沿用 [WINDOW 的 L19–L29](../physical-light112/WINDOW.md)、[联合行 LA1–LA5](../physical-lightaudit112/README.md) 和 [RA1](../physical-rateaudit112/README.md) 的全部原表、减法、标记、限序。假设 \(X_nJ_n=O(1),\ b_n\to0\)，固定取完的剩余聚点 \(G\) 和旁观边 \(Y,Z\)，再取 \(S\to\infty\)。以下不需另加无严格初值。审查未发现 L21–L29 的致命问题。§1 给逐项核对，§2–§7 给独立加强。

记 \(u_m=2\pi m/S,\ P_m(z)=2\pi m/z,\ v_i(z)=S(E_i(z)-P_m(z))/(2z)\)，
\(a_i(z)=E_i(z)^2-P_m(z)^2\)。取 \(p_S\to p>0,\ J\to\infty\)。在每个 \((m,h)\) 内按次序和重数配对。令
\[
 x_*\le x=x_S\le R_S=o(S),\quad x_*>0,\qquad
 \boxed{\quad J=O(S^{8/9}),\qquad \frac{J}{\sqrt S\,x^{5/2}}\longrightarrow0 .\quad}       \tag{WA1}
\]
对每个 \(m>0,h\in\mathbb Z^2\) 内的每根独立选 \(z_i\in[x,R_S]\)，则有
\[
 \frac J{S}\sum_{|J(u_m-p_S)|\le1}\sum_h
 \left|\frac1S\sum_{i:(m,h)}e^{-Bv_i(z_i)}
         -4\pi u_m\int e^{-Ba/(4u_m)}d\Omega_{h,m}(a)\right|\longrightarrow0
 \quad (B>0),                                                               \tag{WA2}
\]
且对每一固定旁观行有紧支撑连续测试的弱极限
\[
 \frac J{S^2}\sum_{m_i>0,\ h_i=h}\delta_{(J(u_{m_i}-p_S),\,a_i(z_i))}
         \rightharpoonup 2p\,dw\,d\omega_h(a).                                \tag{WA3}
\]
这里 \(\Omega_{h,m}\) 取 LA4，零旁观行保留全部分母。固定质量区间的逐行平均计数也如 L13，端点有原子时保留开闭差。热参数可在任一正紧段取一致绝对误差。常数倍或固定偏移的纵区间同样成立。

特别是 **\(S^{7/45}/x\to0,\ x/S\to0\)** 时可取 \(J\asymp S^{8/9}\)。这包括 \(x=S^\alpha,\ 1/2<\alpha<1\) 以及 \(x=\sqrt S\)。最短的上述窗仍含 \(\asymp S^{1/9}\) 个纵整数。若只用本稿，固定 \(x\) 仍要求 \(J=o(\sqrt S)\)。

## 1　对原稿的核对

* **L21。** [实倍率 (67)](../../2026-12-14/physical-cusp108/REAL.md) 取 \(r=X/t\) 给 \(D(W)\) 的符号和分母，\(X=t\) 直接为零。两份实值在 [RA4](../physical-rateaudit112/README.md) 中共用 \(C(yt)\)。除以 \(y\) 后，第一份的 \(t^2/y^3\) 被 \(X^4/(t^2 y^3)\) 支付，第二份的 \(yt^2/X^4\) 被 \(y/t^2\) 支付。实轴 \(2X\) 处同号给 \(\lambda+\int_0^{1/X}vN(v)dv\lesssim t^{-2}\)。在 \(v\ge 1/X,\ \sigma\le2X\) 上，\(e^{-\sigma v/4}-e^{-Xv}\ge(1-e^{-1/2})e^{-\sigma v/4}\)。在 \(\sigma>2X\) 用 \(e^{-Xv}-e^{-2Xv}\)，在低段用 \(v|\Im W|\) 和实差，均合法。乘回 \(|W|\) 即 L21。所需多项式常数来自 [#108 §2](../../2026-12-14/physical-cusp108/README.md) 的二进层移及逐轴二次界，共同加常数在差里消失。
* **L22。** 原角的实际位移是 \(-i(\tau-(1-iy)X/S)\)，对 \(P>0\) 的加强号为正。零中心用 [N8](../physical-thin111/ROTATION.md) 的 \(d=1,a=b=0\)，没有残余实缝。两次读取的实时间均严格大于实际虚移模，旋转后 \(\Re\gamma=\gamma_s/L,\ \Re\ell=(s-s^{-1})/(2L)\)。面积为 \(Wt=\tau X\)。§2 给 \(X\) 任意时的自检公式。
* **L23–L24。** \(|\text{有缝}-\text{无缝}|\) 只用非零纵频的绝对热和，由反射至多 \(4B_s(U,t)\)。若 \(t<1,\ U\gtrsim1\)，[K52](../physical-cone110/EXCESS.md) 给 \(B_s(U,t)\le B_s(Ut,1)\)，[A6](../physical-coneaudit110/SHELL.md) 付 \(O(s^2(1+t^{-6}))\)。若 \(t\ge1,\ U\ge t\)，用 K7 同缩到纵长一。若 \(t>U\)，同缩到一个固定的较小时间，继以 [K58](../physical-cone110/SHELL.md) 交换，两个普通矩形之差用 RA4，逆向正和用 K60。此处移动了实时间及纵长，旁观边保持原值。代入 \(X=\sqrt S,\ Z_0=S^{1/3}\)，两项归一后分别为 \(P(\rho)(L^{-2}+L^3/S^{8/3})\) 和 \(P(\rho)((SL)^{-1}+L^2/S^2)\)。所谓正性仅用于真实谱系数及实热权。
* **L25–L27。** 对数核移到 \(q+i\phi\) 时 \(\Re\tau-|\Re(\tau-(1-iy)X/S)|=X/S\)。高斯尾支付固定幂，三项尾积分的幂分别为 \(-2/3,-1,-1/2\)，中项另乘对数。回到实参数后逆向与普通非零纵频用 RA4，面积差为 \(O(P(\rho)(1+S^{2/3}))\)，乘 \(J/S^2\) 可略。热极限对固定 \(y,\rho\) 由 L6 和 LA5，或 L6 加两端 RA1 即得。以 \(y=J\xi\) 换元后变换为 \(\widehat\psi(y/J)e^{-iyp_S}\)，没有额外 \(J\)。正时间的对数平均涉及小热参数，收敛需 L28 和 \(\omega([0,R])=O((1+R)^2)\) 的多项式界，单独的逐个指数可积性不足。原稿 §4 已给所需上端。
* **L28–L29。** \(u+a v_i(X)\ge u+a(E_i(S)-u)/2\)，减 \(u/2\) 后剩下至少 \(\min(1,a) E_i(S)/2\)，足以用 N31 和 K42 去旁观尾。LA4 的分母在窗内的相对频率为 \(1/r+O(J/S)\)，先固定有限个分母。有号总平均要与逐行正偏差上界一同使用。RA1 在紧 \(u\) 段直接给 L29，固定 \(x\) 时该步在 \(J\asymp\sqrt S\) 只给有界。

## 2　改用一段伸长量的平均

选固定非负 \(H\in C^\infty_c((0,\infty))\)，\(\int H=1\)，支撑在 \([a_0,a_1]\subset(0,\infty)\)。只在这几节用 \(a\) 表示伸长参数，质量平方在预测式中改记为 \(c\)。取
\[
 q=X/S=\sqrt{a/J},\quad w=1-iy,\quad L=|w|,\quad\phi=\arctan y,\qquad
 \tau=r/(2q),\qquad X\theta=-i(\tau-qw).
\]
对正纵向根的指数为 \(-w u_m-r v_i(X)\)。用原稿 \(k_n\) 在 \(r=2q^2+b e^\lambda\) 上作对数平均，\(b>0,\ n\ge1\) 固定。先按 L25 把 \(\lambda\) 移到 \(\lambda+i\phi\)。逐点移路时到锥边的距离至少 \(q\)，实时间、长度及逆数只付 \(S\) 和 \(1+b e^\lambda+(b e^\lambda)^{-1}\) 的固定幂，[K3–K5](../physical-cone110/README.md) 及高斯支付竖端。记 \(\rho=b e^\lambda\)，移路后有
\[
 t^2=w(r-q^2w)=L(\rho+q^2L),\qquad
 s^2=1+\frac{\rho}{q^2 L},\qquad \zeta=s e^{i\phi}.
\]
于是 \(t(\zeta+\zeta^{-1})/2=\tau,\ t(\zeta-\zeta^{-1})/2=\tau-qw\)。按 N8 在零中心旋转。新纵长为 \(t\)，新时间为 \(W\)，实际位移为 \(-i\eta\)，其中
\[
 \boxed{\quad W=\frac S{2t}\left(\frac aJ w+\frac{t^2}{w}\right),\qquad
 \eta=\frac S{2t}\left(-\frac aJ w+\frac{t^2}{w}\right).\quad}        \tag{WA4}
\]
两份半光锥系数的实部均为正。把新表写成全零标记的读数 \(K_0(W;t)\) 加上全部非零三维标记的和。新表的 \(P=2\pi m'/t\) 可正可负，\(E=E_i(t)\)，写 \(D_\pm=E\pm P\ge0\)。对应指数为
\[
 -WE+\eta P=-\frac S{2t}\left(\frac aJ wD_++\frac{t^2}{w}D_-\right).
                                                                        \tag{WA5}
\]
下文所有配对与正根估计都在真实空间 \(t\) 上使用。

对每一固定的 \(a,y\)，**把对数积分改成实变量 \(t\)**。有
\[
 \rho=\frac{t^2}L-\frac{aL}J,\qquad
 k_n(\lambda+i\phi)\,d\lambda=
    \frac{2t^2}{L\rho} k_n(\log(\rho/b)+i\phi)\,\frac{dt}t.           \tag{WA6}
\]
在 \(\rho\le0\) 取零。此后对 \(a,y\) 的微分一律固定 \(t\)，无需假设谱根随形状可微。式 (WA5) 的第一项线性于 \(a\)，第二项与 \(a\) 无关，这使 \(a\) 上的光滑平均能压低 \(D_+\) 大的贡献。

## 3　傅里叶读数及低频

取非负 Schwartz 函数 \(\psi\)，\(\widehat\psi(\xi)=\int e^{-i\xi v}\psi(v)dv\) 在 \([-1,1]\) 支撑，并使 \(\psi\ge1\) 于 \([-1,1]\)。可从变换光滑紧支撑且在原点函数值非零的函数取模平方，再放宽实变量尺度和乘常数。任取固定 \(0<\kappa\le1\)，置 \(J'=\kappa J\)。在 \(X(a)\) 上考虑
\[
 \mathcal I=\frac{J'}{S^2}\int H(a)\,da\sum_{m_i>0}
 e^{-u_i}\psi(J'(u_i-p_S))\int_\mathbb R k_n(\lambda)
          e^{-(2a/J+b e^\lambda)v_i(X(a))}\,d\lambda .
\]
令 \(\overline G_S(y)\) 为 \(S^{-2}G^\theta(\tau;X)\) 在上述实参数的 \(H,k_n\) 平均，**这里不另减普通矩形**。则
\[
 \mathcal I=\frac1{2\pi}\int e^{-iyp_S}\widehat\psi(y/J')\,
                       \overline G_S(y)dy+o(1).                    \tag{WA7}
\]
事实上实参数上 \(\tau\ge q,\ \tau\gtrsim\rho/q\)。纵零项与角独立，其绝对值按逐轴二次界及普通非零标记热和除以 \(S^2\) 后至多 \(P(\rho)\)，下文 \(P(d)=C(1+d+d^{-1})^C\) 表示可变固定幂。负纵向的总模同样有界，因为附加实指数只压低它们。反演时这两类都乘 \(J'\psi(J'(u_m-p_S))\)，对 \(u_m\le0\) 一致趋零，故 (WA7) 成立。

对 \(y\) 固定，右边被积函数中 \(\overline G_S(y)\) 的极限为
\[
 \mathcal G(y)+C_b,\qquad
 \mathcal G(y)=\int_0^\infty 2u e^{-(1-iy)u}du
          \int d\omega(c)\int k_n(\lambda)e^{-b e^\lambda c/(4u)}d\lambda ,
 \quad C_b=B_G(Y,Z)\int k_n(\lambda)(b e^\lambda/2)^2d\lambda .      \tag{WA8}
\]
正纵项用 L6 和 LA5，因为 \(X\to\infty,\ X=o(S)\)。固定实 \(\rho>0\) 时普通非零标记和除以 \(S^2\) 由 RA4 为 \(O_\rho(S^{-2}+J^{-2})\)。对于普通值本身，写 \(G(\tau;X)=K_0(\tau;X)+M(\tau;X)\)。由 [#108 (7)、(10)](../../2026-12-14/physical-cusp108/README.md)，
\(K_0(v;X)/X^2\to B_G v^2\) 于每个正实 \(v\)，且一、二阶导数也收敛，由正二阶谱的局部界和正规族可得。减 \(B_G v^2\) 后二阶导数非负非增，因为原子系数 \(A_G(X,Y,Z)/X^2\ge B_G\)，全零读数只比普通值去掉全部非零标记的正根。在 \(v=1\) 处读三项并积分，得误差 \(o(1)(1+v^2)\) 对 \(v\ge1\) 一致。因此原表中全零读数给 \(C_b\)。实轴上全部估计都可乘对数高斯作支配，正纵和用 L28 配到 \(S\) 后求和。固定紧频段上可取极限。

极限的常数项在 \(p>0\) 处反演为零。具体可用 \(\chi(y/D)\) 作光滑截取，\(\chi\) 在 \([-1,1]\) 为一，在 \([-2,2]\) 外为零。先送 \(S\to\infty\)，再送 \(D\to\infty\)。常数项付 \(O_N(D(1+pD)^{-N})\)。\(\mathcal G\) 是可积热密度的正号 Fourier 变换，该密度在 \(p>0\) 连续，由 L28 后的质量上端及对数高斯支配。故由近似恒等核，紧频段给出
\[
 {\cal I}_*=2p e^{-p}\int\psi
              \int d\omega(c)\int k_n(\lambda)e^{-b e^\lambda c/(4p)}d\lambda .
                                                                        \tag{WA9}
\]

## 4　高频分档和全零标记

以 \(1-\chi(y/D)\) 取余部。作光滑二进分解 \(|y|\asymp R,\ \rho\asymp d\)，两种符号分开，\(D\) 足够大，\(D/2\le R\le 2J'\)。把 (WA6) 中 \(dt/t\) 以外的所有因子、\(H,\widehat\psi(y/J')\) 及各切函数并为振幅 \(F\)。不含 \(e^{-iyp_S}\) 及谱指数。在固定 \(t\) 时，任意预先指定的有限阶数上有
\[
 |\partial_y^j\partial_a^k F|
    \le P(d)e^{-c_n(\log d)^2} R^{-j},\qquad
 P(d)^{-1}\sqrt R\le t\le P(d)\sqrt R.                             \tag{WA10}
\]
这是由 \(\rho=t^2/L-aL/J,\ \partial_a\rho=-L/J\)，以及 \(R/J\lesssim1\) 得出。所有 \(y\) 导数都付 \(R^{-1}\)，包括 \(\widehat\psi(y/J')\) 的导数。常数与 \(\kappa\in(0,1]\) 无关。在每档中先对固定 \(t\) 作 \(a,y\) 积分，\(\int dt/t\) 的长度可被 \(P(d)\) 支付。下文略去的这类固定幂都用高斯求和。每档可先截谱，因锥内绝对收敛和正热和上端可去截断。这里使用固定 \(t\) 的整数根，无跨越形状的微分。

取 \(M=R^{3/2}/S\)，则
\[
 \Re W\ge P(d)^{-1}/M,\qquad
 |\partial_y^j W|\le P(d)(S/\sqrt R) R^{-j}.
\]
对 \(0\le j\le2\) 有
\[
 |K_0^{(j)}(W;t)|\le P(d)\,R(1+M^8)(1+|W|)^{2-j}.                 \tag{WA11}
\]
确实 \(t\gtrsim P(d)^{-1}\)，普通值在正实 \(v\) 由逐轴二次及二进层移给 \(P(d)R(v^2+1+v^{-6})\)。全零项的二阶导数模由普通值在实部的二阶导数上控，中心二阶差给 \(P(d)R(1+v^{-8})\)。在时间一的值与一阶导数另用短时间的普通非零热和控制，沿线段积分即得。全零项的一次项与常数均包括在内。

若 \(R\le S^{2/3}\)，则 \(M\le1\)。在 \(y\) 上对 \(e^{-iyp_S}\) 分部积分两次，(WA10)–(WA11) 给每档归一后 \(O(R^{-1})\)。若 \(R>S^{2/3}\)，使用复系数算子
\[
 \mathcal D=\partial_y+c\,\partial_a,\qquad
 c=i\left(\frac a w-\frac{Jt^2}{w^3}\right).
\]
由 (WA4) 有 \(\mathcal DW=0,\ \mathcal D K_0(W;t)=0\)，第二式用了时间全纯性。且
\[
 |\partial_y^j\partial_a^k c|\le P(d)R^{-j}(R^{-1}+J/R^2)
                                      \le P(d)R^{-j-1/2}
\]
因为 \(J\le S\le R^{3/2}\)。对乘积积分用双线性分部积分，不取共轭。每次把导数从 \(e^{-iyp_S}\) 移到振幅，变成 \(-\partial_yF-\partial_a(cF)\)，未留下全零项导数。迭代十四次，(WA10) 的上端另乘 \(P(d)R^{-7}\)。由 \(M\lesssim\sqrt R\)，(WA11) 给 \(S^{-2}|K_0|\le P(d)R^4\)，每档总费至多 \(O(R^{-2})\)。两档合起来全零项在余部只付 \(O(1/D)\)。

## 5　非零标记的两个半光锥

定义
\[
 \Delta=\frac{J}{S\sqrt R}=\frac{JM}{R^2},\qquad
 Z_R=\sqrt R M=\frac{R^2}S.
\]
有 \(\Delta\lesssim1,\ M\Delta=JR/S^2\lesssim1\)。在每档和每个固定 \(t\) 上，单根的 \(a,y\) 积分绝对值至多
\[
 P_N(d)e^{-c_n(\log d)^2}\,R
  (1+D_+/\Delta)^{-N}(1+D_-/M)^{-N}
  \min\!\left(1,\sqrt{\frac{M}{R D_-}}\right) .                    \tag{WA12}
\]
最后因子在 \(D_-=0\) 时取一。\(N\) 可为任意固定正整数。

当 \(D_+>\Delta\)，先对 (WA5) 中含 \(a\) 的**完整复指数**分部积分 \(N\) 次。每次在振幅上增加一次 \(a\) 导数并乘 \(2tJ/(SwD_+)\)，模至多 \(P(d)\Delta/D_+\)，该因子的 \(y\) 导数另付 \(O(R^{-1})\)。\(D_+\le\Delta\) 时不作这一步。两者随后都保留原复指数。其实部给
\[
 \exp[-SaD_+/(2tJ)-StD_-/(2L^2)]\le
                       \exp[-P(d)^{-1}D_-/M].
\]
对右侧相应振幅的一次 \(y\) 导数可按 \(R^{-1}\) 付费，指数前的多项式由半指数吸收。乘 \(e^{-iyp_S}\) 后相位为
\[
 \Phi=\left(\frac{Sa}{2tJ}D_+-p_S\right)y
              -\frac{StD_-}2\,\frac y{1+y^2},\qquad
 \Phi''=-StD_-\,\frac{y(y^2-3)}{(1+y^2)^3}.
\]
故 \(D_->0\) 时 \(|\Phi''|\gtrsim P(d)^{-1}D_-/(MR)\) 且每个符号段同号。设右端下界为 \(\lambda_0\)。在 \(|\Phi'|\le\sqrt{\lambda_0}\) 部分直接用长度 \(\le2/\sqrt{\lambda_0}\)，两侧各分部积分一次，用 \(1/\Phi'\) 的单调性支付，得到 \(O(\lambda_0^{-1/2})\) 乘振幅的上确界及总变差。与长度 \(O(R)\) 取小值，即 (WA12)。

**新纵整数 \(m'\ge0\)。** 此时 \(D_+\ge E\)。由于 \(\Delta\lesssim1\)，根和由普通非零三维标记计数支付。具体在 \(E\le K,\ K\ge1\)，用 \(e M_{\rm nz}(1/K;t)\le P(d)R\,O((1+K)^6)\)，来自同一逐轴二次界和普通三角比较。按 \(K\) 二进分档后取 \(N\) 足够大，这部分每个 \(R\) 对 (WA7) 的费用至多 \(O(R^2/S^2)\)。这里包括 \(m'=0,h\ne0\)。

**新纵整数 \(m'=-l<0\)。** 这时
\(D_+=E-|P|\) 可能很小，但 \(D_-=E+|P|\ge4\pi l/t\)。将 \(D_+\le k\Delta,\ D_-\le j M\) 按 \(k,j=1,2,4,\ldots\) 分档，(WA12) 付 \(O_N((kj)^{-N})\)。于是
\[
 l\le C P(d)j Z_R,\qquad
 E^2-P^2=D_+D_-\le C k j,\qquad |k_h|\le C\sqrt{kj}.
\]
对每个 \(l\)，这两个能窗在全部 \(h\) 上的根数至多
\[
                       P(d)(1+k+j)^C(\sqrt R+l).                 \tag{WA13}
\]
事实上伸到 \(z=\max(1,t,2\pi l)\)，反射后用 K52，\(|P(z)|\le1\)，
\[
 E(z)-|P(z)|\le(z/t)k\Delta
   \le k\Delta(1+1/t+|P|)\le P(d)(1+k+j)^C .
\]
用 [N31](../physical-thin111/LONG.md) 在该上端的适当小常数倍倒数处读单个 \((-l,h)\) 热和。\(z\ge1\) 且 \(z\le P(d)(\sqrt R+l)\)，容许的 \(h\) 数量至多 \(O(1+kj)\)，得到 (WA13)。这个步骤在 \(M<1\) 时仍成立。

由 \(D_-/M\gtrsim P(d)^{-1}l/Z_R\)，(WA12) 最后因子至多 \(P(d)\sqrt{Z_R/(Rl)}\)。用 \(\sum_{1\le l\le B} l^{-1/2}\le2\sqrt B,\ \sum_{1\le l\le B}\sqrt l\le B^{3/2}\) 并取充分大 \(N\)，负纵向档对 (WA7) 的总费至多
\[
 \frac{C R}{S^2}\left(Z_R+\frac{Z_R^2}{\sqrt R}\right)
      =C\left(\frac{R^3}{S^3}+\frac{R^{9/2}}{S^4}\right).          \tag{WA14}
\]
这里还未依赖任何能量密度的极限。若删去相位二阶导数提供的 \(R^{-1/2}\)，第二项会变成 \(R^5/S^4\)。

## 6　由有号读数取得临界宽度

合并 §4–§5，从 \(D\) 到 \(2J'\) 作二进求和，余部费用至多
\[
 C\left(D^{-1}+\frac{(J')^2}{S^2}+\frac{(J')^3}{S^3}
                                          +\frac{(J')^{9/2}}{S^4}\right).
\]
先送 \(S\to\infty\)，后送 \(D\to\infty\)，(WA9) 给
\[
             \limsup_S|\mathcal I-{\cal I}_*|\le C\kappa^{9/2}.    \tag{WA15}
\]
常数可依赖 \(H,n,b,\psi,\sup J/S^{8/9}\)，与 \(\kappa\) 无关。只在此处用 \(J=O(S^{8/9})\)。\(\kappa\) 先固定，故无需已知长轴收敛速度。

记 \(f(v)=\int k_n(\lambda)e^{-b e^\lambda v}d\lambda\)。按 L28，乘 \(e^{-u_m}\) 后 \(2a/J\) 的附加指数可去，逐纵整数、合计所有旁观行的误差 \(O(1/J)\)，积分用半参数上端。令
\[
 H_{m,h}^{f}=\int H(a)\,da\, S^{-1}\sum_{i:(m,h)} f(v_i(X(a))),\qquad
 L_{m,h}^{f}=4\pi u_m\int f(c/(4u_m))d\Omega_{h,m}(c).
\]
预测式以 \(J'/S\) 乘 \(\sum_{m>0,h}e^{-u_m}\psi(J'(u_m-p_S))L_{m,h}^f\)，极限就是 \({\cal I}_*\)。理由是 \(S/J'\to\infty\)，LA4 中每一固定分母有相对密度 \(1/r\)，L28 后的共同尾界足以截断。两份和的实轴远尾均可用单位 \(J'(u_m-p_S)\) 段内至多 \(1+S/(2\pi J')\) 个纵整数和 \(\psi\) 的快速衰减去掉。L12 第一式及 LA1 的伸长证明适用于整个平均段，因为 \(X(a)\le S\sqrt{a_1/J}=o(S)\)。故在这一非负权下，正偏差 \([H_{m,h}^f-L_{m,h}^f]_+\) 的加权和趋零。先对固定旁观行和热参数，后用 L28 去尾。

因此由 (WA15) 和 \(|r|=2[r]_+-r\)，在同一非负权下的绝对误差上极限至多 \(C\kappa^{9/2}\)。原窗 \(|J(u_m-p_S)|\le1\) 上 \(\psi(J'(u_m-p_S))\ge1\)，\(e^{-u_m}\) 有固定正下端。将 \(J'/S\) 换回 \(J/S\) 后得到
\[
 \limsup_S\frac J S\sum_{|J(u_m-p_S)|\le1}\sum_h
                 |H_{m,h}^f-L_{m,h}^f|\le C'\kappa^{7/2}.
\]
左侧不含 \(\kappa\)，故为零。最后令 \(n\to\infty\)，在 \(\lambda=0\) 附近对热参数用半时间给一致 Lipschitz 界，对数高斯尾支付固定幂，便得到 \(f(v)=e^{-Bv}\) 的同一结论。这里分别送 \(\kappa\downarrow0\) 和 \(n\to\infty\)，未假定 (WA15) 的常数在窄对数核上一致。

## 7　返回实际纵长，保持全部旁观行

设 \(Z_*=S\sqrt{a_1/J}\)。各根在 \(Z_*\) 的热权不小于其伸长平均。逐行负偏差随之只减，正偏差按 L12 和 L28 在窗口上消失。故 (WA2) 在 \(Z_*\) 成立。因为 \(a_1\) 可为任意固定正数，取邻近但小于 \(a_1\) 的支撑即可。

对 \(x\le Z_*\)，由 [RA1](../physical-rateaudit112/README.md) 从 \(Z_*\) 缩回 \(x\)，全部误差在 \(J/S^2\) 归一后至多
\[
 C\left(\frac{J}{\sqrt S x^{5/2}}+\frac{J Z_*^2}{S^2}\right)
   =C\left(\frac{J}{\sqrt S x^{5/2}}+a_1\right).
\]
此处 \(C\) 与 \(a_1\) 无关。若 \(x>Z_*\)，无需缩回。先取 \(S\to\infty\)，后令 \(a_1\downarrow0\)。对逐根选择的 \(z_i\)，负偏差由较短端的负偏差支付，正偏差由伸到 \(\max(R_S,Z_*)=o(S)\) 的 L12 上端支付。这给 (WA2)。用半时间和有限网格也得热参数正紧段的一致版。

原窗换固定倍率及偏移时，可相应改 \(J,p_S\) 重用 (WA1)。若测试只在固定有界段内变化，乘有界权后仍用绝对误差。对预测式按 LA4 逐分母作 Riemann 和，得到总系数 \(4\pi p/(2\pi)=2p\)。再把 \(e^{-v}\) 的多项式逼近用于带一个正热权的和，按半时间界收尾。因 \(a_i(z_i)=4u_i v_i(z_i)+4(z_i/S)^2v_i(z_i)^2\) 在相应紧段上可一致替换为 \(4u_i v_i(z_i)\)，得 (WA3)。对端点无原子的固定质量窗用连续上下夹逼即得 L13 型结果，零为下端的闭窗只需上端无原子。

## 8　否证条件和复算

若 (WA1) 成立而存在连续端点质量窗、固定 \(h\) 与正比例纵整数的归一计数偏差有固定正下端，就违反 (WA2) 及其夹逼推论。只知有号偏差趋零并不足以推出绝对误差，交替的 \(+1,-1\) 在偶数个位置上总和为零，绝对平均仍为一。这里必须保留 L12 第一式。另一个反查是把 (WA5) 的 \(D_+,D_-\) 对换，零质量、\(P<0\) 的根便错误地得到伸长参数衰减，丢失 (WA14) 的主费用。

项目根执行

~~~sh
python3 -B math_tools/handoffs/2026-12-15/physical-winaudit112/check.py
~~~

只依赖 Python 标准库，不写文件。程序核对复旋转及指数符号、保时间的分部积分、反向锥边的相位曲率、逐整数计数所需的有限不等式、幂和端点。程序不证明原物理层输入、复延拓或极限。结论仍在固定聚点上，不给 \(J\asymp S\) 的逐纵整数下端，也未推出无条件质量隙。
