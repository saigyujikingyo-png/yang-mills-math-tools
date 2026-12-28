# 只给绝对费用的次指数上端

用[反查稿 §1](README.md) 的同表输入，下文只加
\[
                      \log U_n=o(n),\qquad U_n=1+X_nJ_n .          \tag{P1}
\]
允许 \(d_n,b_n\) 都无界，所有根按正整数重数计。这里的常数和幂次是存在性结论。

**定理。** 存在固定有限整数 \(D\ge1\)。记
\[
 R_n=\sup_{i\ge0} U_i^D e^{-|i-n|/2}.
\]
若没有严格有限初值，则任一预定正紧形状盒内
\[
 \boxed{\quad
 W_n\le C R_n,\qquad
 \min\{X_nJ_n,\ Z_n(4x;x,Y,Z)-Z_n(2x;2x,Y,Z)\}\ge e^{-C_I R_n}.
 \quad}                                                          \tag{P2}
\]
各个指定坐标的最低奇能量在任一正紧空间盒内也至多 \(C_I R_n\)。\(D\) 的选择只需有限个证明用形状和区间，可以依赖实表，不依赖最终读数的紧盒。若要完全沿用 [WINDOW (2)](../physical-propagate107/WINDOW.md) 的位置约定，可把两处 \(U_i\) 都换成 \(U_i^{2D}\)。因为对 \(0<p\le1/4\)
\[
 2D\log U_i-p\big|(n-i)\log16-2D\log U_i\big|
 \ge \tfrac32\big(D\log U_i-|n-i|/2\big)
\]
用到了 \(\log2<3/4\)。故新 (2) 至少为 \(R_n^{3/2}\ge R_n\)。

例如 \(U_n=O((1+n)^\alpha)\) 给 \(R_n=O((1+n)^{D\alpha})\)，而 \(\log U_n=o(\log n)\) 给 \(R_n=n^{o(1)}\)。后一情形中，固定矩形差或 \(X_nJ_n\) 沿一列小于 \(e^{-n^\epsilon}\) 就足够，任取固定 \(\epsilon>0\)。这保留了幂次损失，未由 (P1) 单独推出 [WINDOW (3)](../physical-propagate107/WINDOW.md) 中原来线性的 \(U_i\) 费用。

## 1　先控制 \(d_n,b_n\)

随 \(0<\sigma\le1\) 设
\[
 L_m=1+\sup_{i\ge0}\big(\log U_i-\sigma|m-i|\big).
\]
该量至少为一，\(|L_{m+1}-L_m|\le\sigma\)，由 (P1) 对每个固定 \(\sigma\) 有 \(L_m=o(m)\)。证明时把 \(i\) 分为 \(i\le 2m\) 和 \(i>2m\)，后段可用 \(\log U_i\le \sigma i/2\)。直到 §4 选定 \(\sigma\) 以前，估计中的常数对所指定的 \(\sigma\) 范围一致。

暂记 \(a=a_m(S_*),\ a_-=a_{m-1}(S_*),\ \alpha=d_m/31,\ h=h_m=e^\alpha K_m(1)\)。[ANGLE (7)](../physical-affinex103/ANGLE.md) 中保留真空，
\[
 (e^{d_m/2}-1)^2\le 2 K_m(1)J_m\le 2U_m,\qquad d_m\le C+\log U_m .
\]
由 [P3](../../2026-12-12/physical-thermal85/PRESSURE.md) 把 \(4,8,32\) 三边依次送至无穷，每步把该边与长度一比较，再以逐轴单调缩短到 \((1,4,8,32)\) 的同一上端。于是
\[
 a\le \zeta(a+\log K_m(1)),\qquad
 \zeta=4^{-2}+8^{-2}+32^{-2}=81/1024,\quad
 \log K_m(1)\ge(943/81)a .
\]
每一步在使用 P3 后至少仍有一条无穷轴。精确说，比较端点可取 \((1,\infty,8,32),(1,\infty,\infty,32),(1,\infty,\infty,\infty)\)，各自压强均不超过 \(P(1,4,8,32)\)，这里略去共同的长度单位。

对 \(m\ge1\)，如果 \(a>\max\{a_-/2,1+\log U_m\}\)，则
\[
 J_m\le U_m/K_m(1)\le e^{-10a}.
\]
取 [FLAT (11)–(12)](../physical-affinex103/FLAT.md) 的 \(\delta=1/64,\ x'=4(1+\delta),\ r=1+2\delta\)。在该页的 \(p_i=e^{\alpha-w_i}\) 上，\(\#\{p_i>1/2\}\le2h\)，其余项满足 \(\sum_{p_i\le1/2}p_i\le8hJ_m\)，直接用 (10) 前的平方和。伸长后 \(w'_i\ge w_i/r-32\delta a_-\)，且 \(4/r>1\)。故
\[
 \tfrac12\exp(-8\alpha+47a/1024)
 \le \frac{K_m(4;x',8,32)}{h}
 \le 2+8e^{128\delta a_-}J_m
 \le 2+8e^{-6a}<3 .
\]
下界来自交换 \(4,x'\) 及 \(g(4)\ge47a/64\)。这给了
\[
 a_m(S_*)\le\max\{a_{m-1}(S_*)/2,\ C(1+\log U_m)\}.
\]
由 \(L_{m-j}\le L_m+j\) 向前展开，得到 \(a_m(S_*)\le C L_m\)。再由 \(b_{m+5}\le1024a_m(S_*)\) 及固定早移，得到
\[
 d_m+b_m\le C L_m,\qquad
 0\le a_m(S)\le C_I L_m\quad(S\in I),                             \tag{P3}
\]
其中 \(I\) 为任意固定正紧空间盒。有限个早层由同表的紧盒值支付。这里没有先假设 \(J_m\to0\)。

## 2　消掉热秩

令 \(\gamma_m=a_m(S_*)-d_m/31\)。由 \(\log K\) 凸性 \(K_m(2)\le e^{-d_m/31}K_m(1)\)，故 \(h_m\le X_m\)。[FLAT (9)](../physical-affinex103/FLAT.md) 及 [三角比较 T1](../physical-flataudit103/TRIANGLE.md) 给
\[
 |Z_m(t;S_*)-h_m e^{t\gamma_m}|\le e^{C L_m}\quad(1\le t\le32),
 \qquad M_m(1;S_*)\le C U_m ,
\]
其中 \(M\) 在本式按真空归一、全体非零标记求和。FLAT (13) 的六份半缝比较在每张参考表都留至少 \(5/4\) 的时间。由 (P3) 及实支 R2，每次首指数和加项在指数里至多 \(C L_m\)，故在 \(t=24,32\) 上
\[
 |h_m e^{t\gamma_m}-h_{m+1} e^{t\gamma_{m+1}/16}|\le e^{C L_m}.
\]
用第二式减第一式乘 \(e^{8\gamma_{m+1}/16}\)。在 \([-C L_m,C L_m]\) 上指数函数导数下端至少为 \(e^{-C L_m}\)，再代回第一式，故存在固定 \(C_0\ge1\) 使
\[
 |h_{m+1}-h_m|+
 |h_m\gamma_m-h_{m+1}\gamma_{m+1}/16|\le e^{C_0 L_m}.              \tag{P4}
\]
第一项先给 \(\log h_m=o(m)\)。现在限制 \(0<\sigma\le\sigma_0=\min\{1,(\log2)/C_0\}\)。向未来迭代第二项，末项因 \(\log h_m=o(m)\)、\(|\gamma_m|\le C L_m\) 消失，误差总和至多 \(e^{C_0 L_m}\sum_{j\ge0}8^{-j}\)。于是 \(h_m|\gamma_m|\le C e^{C_0 L_m}\)。

对任意固定正紧时空盒，由此得到
\[
 |Z_m(t;S)-h_m|+\sum_i\lambda_{mi}^2 e^{t\lambda_{mi}}
          +\sum_{\mathbf m_i\ne0}e^{t\lambda_{mi}}
                   \le e^{C_I L_m}.                              \tag{P5}
\]
核对如下。在 \(S_*,1\le t\le32\) 用 \(|e^{t\gamma_m}-1|\le t|\gamma_m|e^{t|\gamma_m|}\)。[紧盒闭包 §2](../physical-additive106/README.md) 只用固定次线性比较、固定层平移及多项式伸长。对 \(z=e^{s\lambda}\) 有 \(z\le e^{C_I L_m}\)，伸长时的商
\[
 \frac{z^8-7z^2+6z}{z(z-1)^2(z+2)}
   =\frac{z^5+2z^4+3z^3+4z^2+5z+6}{z+2}
\]
至多 \(e^{C'_I L_m}\)。固定次重复后仍属同一类上端。逐轴凸插值、中心二阶差及 [T9](../physical-flataudit103/TRIANGLE.md) 中 \(c=e^{ta_m(S)/2}\) 分别给三项。不能在 (P5) 右边留下 \(h_m\)。

固定正紧空间上，对 \(2^{1-m}\le v\le1\)，有
\[
 |Z_m(v;S)-h_m|+\sum_i\lambda_{mi}^2 e^{v\lambda_{mi}}
        \le \exp\{C_I v^{-3}(L_m+\log(1/v))\}.                    \tag{P6}
\]
第一项从 \(v\ge2^{-m}\) 即可。取 \(2^{-k}\le v<2^{1-k}\)，在 \(m-k\) 层逐轴伸小盒至 \(2^k S\)。由 (P3) 和压强单调，伸长时当前轴的首指数至多 \(C4^k(L_m+k)\)，长度至多 \(C2^k\)。[短时伸长 (3)](../physical-hotrisk106/README.md) 三次给第一项，次数因子及 (P4) 的 \(k\) 次增量可吸收入 \(e^{C8^k(L_m+k)}\)。第二项用 \(v/2,v,3v/2\)，越过时间一处用 (P5)。若需把第二项也延到 \(v\ge2^{-m}\)，只在 \(v/2<2^{-m}\) 时把第一项的伸长改在第零层做。此时 \(2^m v/2\in[1/2,1)\)，起始时间仍属固定正紧盒，空间伸长长度至多 \(C2^m\)。同一指数预算足够，不必读取负层或未知的将来层。

## 3　把停止层改为 \(Q_m/L_m\) 固定

固定正紧盒内的 \(S\)。若奇支存在，沿用[反查稿 (B)–(C)](README.md)。对 \(2^m\tau\ge1\)，压强单调及 (P3) 给
\[
 a_m(\tau,Y,Z)\le C\tau^{-3}YZ\big(L_m+\log(1/\tau)\big)
\]
于 \(\tau\le\min\{1,Y,Z\}\)。三次伸长所得的 (C) 因此成为
\[
 \frac{16^{m-n}W_n(S)}{V_S}\le
 (1+C\tau)\frac{W_m(\mathbf v)}{V_{\mathbf v}}
          +C\tau^{-3}\big(L_m+\log(1/\tau)\big),                  \tag{P7}
\]
其中 \(c_0s_i\le v_i\le s_i\)。固定共同起点和足够晚的一个 \(m\)，再固定 \(\tau\)，得到一致的 \(W_n(S)\le C16^n\)。

令 \(q\le W_n(S),\ Q=Q_m=16^{m-n}q,\ r=r_m=Q_m/L_m\)。因为 \(L_m\ge1\)，
\[
             8\le r_{m+1}/r_m\le32 .
\]
在 \(r\) 充分大时取 \(\tau=r^{-1/5}\)。因 \(r\le Q\le C16^m\)，有 \(2^m\tau\ge c2^{m/5}\)，故固定阈值可同时保证 (P7) 的物理左端及下面的短时下端。由 \(1+\log r\le C r^{1/5}\) 和 (P7)，
\[
 W_m(\mathbf v)\ge Q(V_{\mathbf v}/V_S)(1-C r^{-1/5}).             \tag{P8}
\]
具体而言 \(\tau^{-3}(L_m+\log(1/\tau))/Q\le C r^{-1/5}\)。

给定 \(0<a<b<1\)，固定 \(0<a_0<a<b<b_0<d<1\)。用[反查稿 §3](README.md) 的两份半缝体积和 (P5)，取 \(t_+<\min_i s_i/8\)，对每个固定正下端 \(t_-<t_+\) 有
\[
 |Z_m(t;S)-Z_{m-1}(16t;S)|\le\exp(C L_m-dQt)
       \quad (t_-\le t\le t_+).
\]
右谱取 \(\theta_i=-16\lambda_{m-1,i},\ v_i'=\theta_i/Q\)。由 (P3)、(P5)、(P6)，
\[
 \begin{split}
 v_i'&\ge-C/r,\\
 \sum_i\theta_i^2 e^{-\eta\theta_i}&\le e^{C_\eta L_m}\qquad(\eta>0\text{ 固定}),\\
 \sum_i\theta_i^2 e^{-\tau\theta_i}&\le e^{C L_m r^{4/5}} .
 \end{split}                                                     \tag{P9}
\]
末式在第 \(m-1\) 层用时间 \(16\tau\)，阈值可保证 \(2^{2-m}\le16\tau\le1\)。这里 \(L_{m-1}\le2L_m\)。

在[平方二项式 (11)–(12)](../physical-mark107/README.md) 取次数 \(N=\lfloor t_+Q/(2\kappa)\rfloor\)，其中 \(\kappa\) 是该稿的固定大参数，\(y(v)=e^{-\kappa v}\)，\(p_0=e^{-\kappa b_0},p_1=e^{-\kappa a_0}\)。选 \((1+e)e^{-\kappa d}<p_0/2\)，再取 \(t_-=p_0t_+/2\)。只改外扩宽度为
\[
               \Delta=r^{-1/16},\qquad
               N\Delta^2\asymp L_m r^{7/8}.
\]
对 \(I=[A,B]\) 且 \(I+[-\Delta,\Delta]\subset[a_0,b_0]\)，置
\[
 F(y)=\!\!\sum_{y(B+\Delta/2)\le k/N\le y(A-\Delta/2)}
             \binom Nk y^k(1-y)^{N-k},\qquad P(y)=F(y)^2 .
\]
左表的 \(v=-\lambda_m/Q\) 在 \(I\) 内时 \(P\ge1-Ce^{-cN\Delta^2}\)，其余仍非负。右表外扩窗内 \(P\le1\)。逐项核对外部误差如下。

* 在 \(0\le v_i'\le V_0\) 的窗外段，提出一个 \(1-y\)，用 \(N-1\) 的二项尾界，有 \(|F|\le C v_i'e^{-cN\Delta^2}\)。由 (P9) 在此段
  \(\sum(v_i')^2\le Q^{-2}\exp(C L_m r^{4/5}+\tau Q V_0)\)，其中 \(\tau Q=L_m r^{4/5}\)。故整段由 \(4/5<7/8\) 吸收。该比较同时支付了移动时间的反向权。
* 在 \(-C/r\le v_i'<0\)，有 \(y^N\le e^{C N/r}\)，\(|1-y|\le C|v_i'|\)。每项至少含 \((1-p_1)N\) 次 \(1-y\)，提出一个后即使付 \(2^N\) 仍有 \(|F|\le C|v_i'| e^{-cN\log r}\)。用 (P9) 固定时长行支付平方。
* 在 \(v_i'>V_0\) 取固定充分大的 \(V_0\)，由 \(|F|\le2^N e^{-\kappa p_0Nv_i'}\) 留固定时间给 (P9)，其余给 \(e^{-cQ+C L_m}\)。两表逐幂误差由平方二项式 (12) 至多 \(e^{-p_0N+C L_m}\)。这两项都可吸收。

故记 \(N_m(I)\) 为第 \(m\) 层 \(-\lambda_{mi}/Q_m\) 在 \(I\) 内的根数，有
\[
 N_m(I)\le(1+C e^{-c L_m r_m^{7/8}})
          N_{m-1}(I+[-\Delta,\Delta])+C e^{-c L_m r_m^{7/8}}.     \tag{P10}
\]
取固定 \(r_*\) 足够大，停在 \(r_*\le r_m<32r_*\)。因 \(r_0\le C\)，阈值可保证 \(m\ge1\)。各层每端外扩和至多 \(r_*^{-1/16}/(1-8^{-1/16})\)，所有倍率之积和加项之和有界。停止时 \(-\lambda_{mi}\in[a_0 Q_m,b_0 Q_m]\)，故 (P5) 在时间一给
\[
  N_m(I)\le (a_0Q_m)^{-2} e^{b_0 Q_m+C L_m}\le C e^{C_* L_m}.
\]
综上，在 \(r_n\ge r_*\) 时
\[
 \#\{i:a q\le-\lambda_{ni}(S)\le b q\}\le C e^{C_* L_m},          \tag{P11}
\]
右端用的是**停止层**。常数 \(r_*,C_*\) 可依赖固定相对窗和形状盒，对 \(0<\sigma\le\sigma_0\) 一致。若止于 \(Q_m\) 固定，(P8) 的误差未必小。

## 4　只为一次启动固定参数

要排除一旦启动的几何增长，只需一次固定精度。取
\[
 \epsilon=1/100,\qquad\delta=1/2048,\qquad
 \eta=2^{-16384},\qquad\rho=19/20 .
\]
巨大常数仅用于证明存在性。对 \(S=(1,Y,Z),\ Y,Z\in\{1,2\}\)，取 \(W=W_n(S)\)。[WINDOW §4](../physical-propagate107/WINDOW.md) 的两份频率
\(\omega=-\lambda_n(1/2,Y,Z),-\lambda_n(S)/2\)
在 \(\eta W\le\omega\le(1-2\epsilon)W/2\) 的计数，分别用
\(q=(1-\epsilon)W/2,W\)。第一份的相对窗是
\([2\eta/(1-\epsilon),(1-2\epsilon)/(1-\epsilon)]\)，第二份是 \([2\eta,1-2\epsilon]\)。先取 (P11) 对这些固定形状和两个窗口的共同 \(C_*,r_*\)。现在才定
\[
       D\in\mathbb N,\quad D\ge\max(1,4 C_*,1/(2\sigma_0)),
       \qquad \sigma=1/(2D).
\]
此时 \(R_n=e^{D(L_n-1)}\)。只在 \(W\ge4R_n,\ W\to\infty\) 的序列上工作。因 \(L_n\le1+D^{-1}\log W\)，从 \(1/2\) 伸至一用固定充分小的左端，(P3) 给 \(O(L_n)=o(W)\) 的加项，故第一份 \(q\) 确实不超过该空间的 \(W_n\)。两份都满足 \(q\ge R_n\) 及 \(r_n=q/L_n\to\infty\)。停止层有 \(n-m\le\log_{16} q\)，从而
\[
       L_m\le L_n+\sigma\log_{16}q
             \le1+(2/D)\log q .
\]
(P11) 给出的两份根数都是 \(O(W^{1/2})\)。这一步只需固定两个窗，无须对任意靠近零或一的窗口选共同幂 \(D\)。

具体核对外推。令 \(F(t)=Z_n(t;1/2,Y,Z)-Z_n(t/2;1,Y,Z)\)。真实半移给
\(F(t)=H_1(1/2;t,Y,Z)-H_1(t/2;1,Y,Z)\)。从 \(t\in[1-\epsilon,1]\) 伸到一，在 R2 取左端 \(\epsilon t\)，倍率倒数至少 \((1-\epsilon)^2\)。给 (P5) 留 \(\epsilon\) 比例的时间，故
\[
 \sup_{1-\epsilon\le t\le1}|F(t)|
       \le\exp(-(1-3\epsilon)W/2+C L_n).
\]
同一上端控制两表 \(\omega>(1-2\epsilon)W/2\) 的根在 \([1-\epsilon,2]\) 的合计，留 \(\epsilon^2\) 时间给 (P5) 的二阶权。低段 \(-C L_n\le\omega<\eta W\) 的平方和至多 \(e^{C L_n+\eta W}\)。在零展开至 \(k=\lceil\delta W\rceil\) 次，负频段的额外因子至多 \(e^{C L_n}\)。两表总余项不超过
\[
 e^{C L_n+\eta W}\frac{2^{k+1}(\eta W+C L_n)^{k-1}}{(k+1)!}
 \le e^{-W}
\]
于充分大的 \(W\) 成立，因为 \(\eta+\delta\log(3e\eta/\delta)<-2\)。任意大的常数项与一次项都保留。

递推阶 \(s=k+1+O(W^{1/2})\)，步数 \(101s\)。由[等距外推 (23)](../physical-mark107/README.md)，放大量至多
\[
 s 2^s\binom{102s-1}{s-1}\le(408e)^s\le e^{11s}.
\]
因此 \(\limsup W^{-1}\log|F(2)|\le-(1-3\epsilon)/2+11\delta<-\rho/2\)。由 (P5) 给 \(H_1(1;1,Y,Z)\) 及 \(H_j(1;1,Y,Z)\) 至多 \(e^{-W/2+C L_n}\)。在终点应用[联合半移 (9)](../physical-additive106/README.md)，
\[
 H_j(1/2;2,Y,Z)\le2H_1(1/2;2,Y,Z)+H_j(1;1,Y,Z).
\]
任一奇根在相应亏量中至少贡献 \(2e^{-w/2}\)，所以充分大的 \(W\ge4R_n\) 下有 \(W_n(2,Y,Z)\ge\rho W\)。

## 5　闭合、原相和失败条件

因 \(2\rho^3=6859/4000>5/3>e^{1/2}\)，三次及换层后 \(W_{n+1}\ge2\rho^3 W_n\)，而 \(R_{n+1}\le e^{1/2}R_n\)。启动时把共同门槛乘 \(\rho^{-2}\)，即可在整条后尾几何增长。

沿用[反查稿 §5](README.md)，在固定紧盒取 \(H_n=h_n+e^{C L_n}\)，仍有 \(\log H_n=o(n)\)。缺少严格初值迫使 \(b_n\ge(\log2)/(3\cdot 2^{51}H_n^9)\)。三次长时间比较中，长边 \(U\) 上的奇能量至少 \(c W_n/T-C L_n\)，首指数至多 \(CT L_n\)，剩余半时间换轴到紧空间。因此
\[
 |Z_n(T;1,1,1)-Z_n(T/8;2,2,2)|
     \le C H_n\exp(C T L_n-c W_n/T),\qquad T\ge16 .
\]
取 \(T=W_n^{1/3}\)，几何增长下 \(L_n=o(n)\) 使右端趋零，左端按 P3 至少为 \(e^{Tb_n}(1-C H_n e^{-Tb_n/4})\to\infty\)。奇支完全缺位的情形同反查稿，由 P3 与三次半缝立即给 \(b_n=0\)，亦矛盾。故 \(W_n\le C R_n\)。再用 R2 沿各指定坐标把奇根送到任意固定形状，费用 \(O_I(W_n+L_n)=O_I(R_n)\)。[T1](../physical-flataudit103/TRIANGLE.md) 无斜率限制，和[方形比较 (2)](../physical-extremal103/README.md) 分别给 (P2) 的两个下端。

故在 (P1) 及同表条件下，若 \(W_n/R_n\) 无界或任一所列正量的负对数除以 \(R_n\) 无界，则得到严格初值，再按 [BRIDGE §3](../physical-roofaudit100/BRIDGE.md) 回到原相。以上没有核实实际原运行满足 (P1)，也没有提供可直接投入数值验收的最小 \(D\)。只给 \(R_n\to\infty\) 时不推出固定宽窗内的奇根。
