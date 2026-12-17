# 在第一条奇动量支以下计数并排除稀疏高峰

取[面积审计 §1、§4、§5](../physical-areaaudit106/README.md)和[原相接口](../physical-roofaudit100/BRIDGE.md)的同一张相容第二层 Wilson 实表。使用原群、同一历史与时钟、全 Gauss 谱的正整数重数、全部中心、联合整数平移及原格正核。先对每组固定有限辅助形状与有理缝按原顺序加细、扩盒，后在所得表上选随层变化的长度和次数。所有 \(Z\) 只减共同的全无限四体积项。空间省略时取 \(S_*=(4,8,32)\)，记
\[
 \begin{split}
 u_n&=2^n u_0,\qquad
 a_n(S)=u_n^4\operatorname{vol}(S)P(\infty,u_n S),\\
 Z_n(t;S)&=\sum_i e^{t(a_n(S)-w_i(S))}=e^{ta_n(S)}K_n(t;S),
       \qquad w_i(S)=u_nE_i(u_n S)\ge0,\\
 X_n&=K_n(1)^2/K_n(2),\qquad
 J_n=\tfrac12\log[K_n(1)K_n(32)]-\log K_n(33/2),\\
 h_n&=K_n(1)[K_n(1)/K_n(32)]^{1/31},\\
 W_n(S)&=\inf_{\mathbf m_i\notin(2\mathbb Z)^3} w_i(S),\qquad
 W_n=W_n(1,1,1).
 \end{split}
\]
空集取 \(+\infty\)。固定 \(x,Y,Z>0\)，置
\[
                  D_n=Z_n(4x;x,Y,Z)-Z_n(2x;2x,Y,Z).
\]

**条件结论。** 假设 \(X_nJ_n=O(1)\)。若不存在严格有限初值，则
\[
 \boxed{\qquad \limsup_{n\to\infty} W_n<\infty,\qquad
                    \liminf_{n\to\infty}D_n>0 .\qquad}               \tag{1}
\]
因此只须 \(\limsup W_n=+\infty\) 或 \(\liminf D_n=0\)，即有严格初值，按原相接口给出所有指定支撑相的共同正隙。**无需全尾的 \(b_n=a_n(1,1,1)\to0\)**，也无需 \(h_n\) 有界。§6 还得到 \(\liminf X_nJ_n=0\) 或 \(\liminf X_nb_n=0\) 各自足够，仍然保留 \(X_nJ_n=O(1)\)。本文没有证明真实 Wilson 冷端具有上述费用上端或子列读数。

证明分两步。第一步在[逐层计数 §2–3](../physical-exaudit106/README.md)上保留每个时长的指数精度，令截断达到任意固定的 \((1-\varepsilon)W\)。第二步把两张普通谱表的近零段合并为一份低次泰勒多项式，其他低于该截断的项只需 \(O_\varepsilon(\log W)\) 个实指数。用等距节点的线性递推向右外推，排除奇热权重新增长。第一步的**系数绝对和带权**，第二步**不除以任何两根之差**。

## 1　沿用的输入

以下在无严格初值的反设中工作。层号 \(n\) 省略时用本层长度单位。

* 面积审计 §1 给 \(h_n\asymp X_n,\ |h_{n+1}-h_n|\le C,\ h_n=O(n+1)\)。任一固定正紧盒上
\[
  0\le a_n(S)\le C,\quad |Z_n(t;S)-h_n|+|\partial_t Z_n(t;S)|
        +\sum_i (w_i-a_n(S))^2 e^{t(a_n(S)-w_i)}\le C .           \tag{2}
\]
一、二阶界分别用割线、中心差即得。面积审计 (H) 给 \(W_n\le C h_n^2\log(2h_n)\)。后面只需 \(W_n\) 有一个关于 \(n+1\) 的多项式上端。该粗界用到了立方验收的逆否和压强分离，未用本篇结论。
* [保联合标记的实支](../../2026-12-13/physical-seed89/PLANES.md)和[横轴比较 (R2)](../../2026-12-12/physical-thermal85/ROOTS.md)使各固定紧空间的 \(W_n(S)\le C(1+W_n)\)。沿一轴 \(v\to v'\ge v\) 时，对支上每个有限根和任意 \(0<\tau<v\)，可用
\[
       w'\le \frac{v'-\tau}{v-\tau}\,[w+a_n(\tau,Y',Z')] .         \tag{3}
\]
已将 (R2) 的压强差放大，\(Y',Z'\) 为该步其余两边。反向也可用同一倍率及左端。压强在各边非增，故若空间最短边为 \(m\)，且 \(m u_n\ge u_0\)，则 \(a_n(S)\le C\operatorname{vol}(S)m^{-4}\)。在略小的二进层用 (2) 即得。
* 用 \(H_j(t;S)=2\sum_{i:\,m_{ij}\ {\rm odd}}e^{t(a_n(S)-w_i)}\) 记沿第 \(j\) 轴半移的绝对亏量。下标省略时沿列出的第一轴。按[半移换轴](../../2026-12-13/physical-shear86/SEAM.md)有
\[
 Z_n(t;v,Y',Z')-Z_n(t/2;2v,Y',Z')
           =H(v;t,Y',Z')-H(t/2;2v,Y',Z').                         \tag{4}
\]
两边真空乘子均须保留。还用[三角比较 (T9)](../physical-flataudit103/TRIANGLE.md)取 \(c=e^{ta_n(S)/2}\)，再乘 \(e^{ta_n(S)}\)，得
\[
 \sum_{\mathbf m_i\ne0} e^{t(a_n(S)-w_i)}
 \le C[Z_n(t;S)-2 Z_n(3t/2;S)+Z_n(2t;S)] .                        \tag{5}
\]
常数对一切正时长和空间一致。
* [短圆估计 (4)](../physical-hotrisk106/README.md)在任一层 \(l\) 与固定正紧空间上给
\[
       |Z_l(t;S)-h_l|\le C\exp(C t^{-3}),\qquad 2^{-l}\le t\le1 .  \tag{6}
\]
其证明也见逐层计数 (A4)。特别是 (5) 中的三个 \(h_l\) 相消。以下所有估计对任意大的 \(h_n\) 都容许 \(W_n\) 远小于 \(\log h_n\)。

## 2　缩小时保住每个时长的指数

取 \(S_0=(1,Y,Z)\)，\(Y,Z\in\{1,2\}\)，\(W=W_n(S_0)\)。本篇只需这四种空间。取 \(S=S_0\) 或 \(S=(1/2,Y,Z)\)，定义
\[
 \kappa=\operatorname{vol}(S)/\operatorname{vol}(S_0),\qquad
 \Omega=\kappa W,\qquad
 B_r(T)=Z_n(T/r^3;rS)=\sum_i e^{-T\nu_i(r)},\qquad
 \nu_i(r)=\frac{w_i(rS)-a_n(rS)}{r^3}.
\]
\(r\in(0,1]\) 只取二的整数次幂，\(q=\Omega r^4\ge1\)。以下允许沿任何 \(W\to\infty\) 的序列。由粗上端，\(u_n\Omega^{-1/4}/u_0\to\infty\)。在 \(l=n+\log_2r\) 层以 \(S\) 读 (2)，得
\[
      r^4\nu_i(r)\ge-C,\qquad
      \sum_i (r^4\nu_i(r))^2 e^{-r^4\nu_i(r)}\le C .              \tag{7}
\]

**任意固定** \(0<\rho,\gamma<1\)，可先取足够大的常数 \(A=A(\rho,\gamma)\)。置
\[
 T_r=A\Omega^{-1/4}r^3=A r^4 q^{-1/4},\qquad
 4T_r\le (r')^4<64 T_r,\qquad q'=\Omega (r')^4 ,                 \tag{8}
\]
其中 \(r'\) 取满足下端的最小二进长度。对充分大的 \(q\)，有 \(r'\le r/2\)，\(4Aq^{3/4}\le q'<64Aq^{3/4}\)。将证
\[
 \boxed{\quad |B_r(T)-B_{r'}(T)|\le e^{-(1-\rho)\Omega T}
                     \quad(\gamma T_r\le T\le2T_r).\quad}         \tag{9}
\]

先取任一 \(\mathbf v\le S_0\)（逐坐标），体积 \(V\)，最短边 \(m\)，以及小常数 \(\zeta\in(0,1/2)\)。下式只用于 \(\zeta m u_n\ge u_0\)。从 \(\mathbf v\) 出发各轴依次伸至 \(S_0\)，每次在 (3) 取 \(\tau=\zeta v_j\)。若该步原体积为 \(V_j\)，伸长倍率为 \(d_j\ge1\)，则 (3) 的乘数至多 \(d_j/(1-\zeta)\)，加项至多 \(C_\zeta V_j m^{-4}\)。**每步先除以各自体积**，得
\[
 \frac{w'}{d_j V_j}\le (1-\zeta)^{-1}
                \left(\frac{w}{V_j}+C_\zeta m^{-4}\right).
\]
若该支有奇分量，终点能量至少 \(W\)，故
\[
        w_i(\mathbf v)-a_n(\mathbf v)
       \ge (1-\zeta)^3\frac{V}{\operatorname{vol}(S_0)}W
                              -C_\zeta V m^{-4}.                   \tag{10}
\]
这里只从当前小盒直接与固定 \(S_0\) 比较。三次倍率损失不会按缩盒轮数累乘。

在 \(s=r,r/2,\ldots,2r'\) 各轮逐轴减半，按已完成的减半次数 \(j=0,1,2\)，旧时间为 \(t=2^j T/s^3\)，当轮待改边为 \(\ell=s S_{j+1}\)，旁观边记作 \(Y',Z'\)。由 (4) 换轴，需估计的两份亏量是
\[
                    H(t;\ell,Y',Z'),\qquad H(\ell/2;2t,Y',Z').
\]
由 \(s\ge2r'\)、\(T\le2T_r\) 知 \(2t/s\le16T_r/s^4\le1/4\)。按对应轴次序各空间均不超过 \(S_0\)。任一份的时间 \(d\) 与空间体积 \(V\) 满足
\[
        dV=T\operatorname{vol}(S),\qquad
        m\ge c T/s^3,\qquad dV m^{-4}\le C(s^4/T)^3 .
\]
在某一轴换成 \(2t\) 时仍然成立。这里 \(T/s^3\ge\gamma A\Omega^{-1/4}\)，故所用左端和下面的短时都在起始尺度以上。

把时间 \((1-\zeta)d\) 给 (10)，余下 \(\zeta d\) 的非零标记和由 (5) 上控。在 \(n+\log_2s\) 层，第一份的三项普通迹以 \(\zeta t/s\) 的固定倍数作时间，空间在固定紧盒。第二份三项普通迹都换以 \(2t/s\) 作时间，空间含 \(\zeta\ell/(2s)\) 的固定倍数及两根旁观边，也在固定紧盒。由 (6) 及 (2)，共同常数相消，两份各至多
\[
             C_\zeta\exp[-(1-\zeta)^4\Omega T+C_\zeta(s^4/T)^3].
\]
取 \(\zeta\) 足够小使 \((1-\zeta)^4>1-\rho/3\)。因
\[
                  \frac{(s^4/T)^3}{\Omega T}
                    \le \frac{r^{12}}{\Omega(\gamma T_r)^4}
                    =(\gamma A)^{-4},
\]
再取 \(A\) 足够大。最后 \(\Omega T\ge\gamma A q^{3/4}\)，可吸收 \(O(\log(eq))\) 次相加，得 (9)。

**预备计数。** 由 (9) 在 \(T=T_r\) 处及 \(T_r/(r')^4\in(1/64,1/4]\)，有 \(B_r(T_r)=h_l+O(\log(eq))\)，\(l=n+\log_2 r\)。这里使用了两层的 \(h\) 增量界。在 \(r^4\) 作切线，(2) 给
\[
 B_r(T_r)-B_r(r^4)+(r^4-T_r)B'_r(r^4)\le C\log(eq).
\]
每根的贡献是 \(e^{-T_r\nu}[1-(1+v)e^{-v}]\)，\(v=(r^4-T_r)\nu\)，皆非负。当 \(\nu\ge r^{-4}\) 时 \(v\ge1/2\) 对充分大 \(q\) 成立。故
\[
 \sum_{\nu_i(r)\ge r^{-4}} e^{-T_r\nu_i(r)}\le C\log(eq),\qquad
      \#\{r^{-4}\le\nu_i(r)\le8/T_r\}\le C\log(eq).                \tag{11}
\]
本式可先独立用于 \(r'\)，无需下一节的递推。

## 3　带权二项式把截断推进到第一条奇支的任意固定比例

对每个固定 \(0<\varepsilon<1/4\)，有
\[
 \boxed{\qquad
      \#\{i:1\le\nu_i(1)\le(1-\varepsilon)\Omega\}
                            \le C_\varepsilon\log(e+\Omega).
 \qquad}                                                         \tag{12}
\]
计全部编号，包括零动量、重复根。关键是 \(\Omega=W\) 或 \(W/2\) 的系数精确，只有可任取的 \(\varepsilon\) 损失。

### 3.1　参数和带权费用

取 \(\rho=\varepsilon/4\)，再取常数 \(D>0\) 使 \(e^{-\varepsilon D/4}\le1/32\)。令 \(\gamma=e^{-D}\)，随后固定 (8) 的 \(A\)。置
\[
 \begin{split}
 J_r^*&=(1-\varepsilon+q^{-1/12})\Omega,\qquad
 C_r=\#\{i:r^{-4}\le\nu_i(r)\le J_r^*\},\\
 \theta&=D/\Omega,\qquad N=\lfloor T_r/\theta\rfloor,\qquad
 p=e^{-\theta J_r^*},\quad p'=e^{-\theta J_{r'}^*},\quad
 k=\lceil N(p+p')/2\rceil,\qquad a=e^{-(1-\rho)D}.
 \end{split}
\]
取 \(q\ge Q\) 充分大，使 \(r,r'\) 均已可用 (11)，\(J_{r'}^*\le(1-\varepsilon/2)\Omega\)。由 (8) 及中值定理，
\[
  \gamma\le p'<p<1,\quad a/p'\le1/32,\qquad
  \Delta=p-p'\ge c_D (q')^{-1/12},\qquad N\asymp_{D,A} q^{3/4}.
                                                                    \tag{13}
\]
确实 \(q'/q\to0\)，故 \((q')^{-1/12}-q^{-1/12}\ge (q')^{-1/12}/2\)。可令 \(1\le k\le N-1\)，且 \(N\theta\ge T_r/2\)。定义
\[
 G(y)=\sum_{j=k}^{N-1}\binom Nj y^j(1-y)^{N-j},\qquad P(y)=G(y)^2 .
\]
对 \(F(y)=\sum_m f_m y^m\) 写 \(\|F\|_a=\sum_m |f_m|a^m\)。由 \(\binom Nj\le(eN/j)^j\) 及 \(k/N\ge p'\)，
\[
       \|G\|_a
       \le e^{Na}\sum_{j\ge k}(eNa/k)^j
       \le e^{k/32}\sum_{j\ge k}(e/32)^j
       \le C e^{-k}.                                               \tag{14}
\]
\(P\) 所有幂次 \(m\) 都满足 \(2k\le m\le2N\)，故 \(\gamma T_r\le m\theta\le2T_r\)。对每一幂在 (9) 取 \(T=m\theta\)，误差恰被 \(a^m\) 上控。于是
\[
 \left|\sum_i P(e^{-\theta\nu_i(r)})
        -\sum_i P(e^{-\theta\nu_i(r')})\right|
                    \le\|P\|_a\le C^2 e^{-2k}.                   \tag{15}
\]
全部都是有限线性组合的完整正时迹。用无权系数和乘最短时刻的误差，通常得不到 (14) 的结论。

### 3.2　计数的两端

在 \(0\le y\le1\)，\(G\) 是二项变量 \(L\sim{\rm Bin}(N,y)\) 落在 \([k,N-1]\) 的概率。若 \(8/T_r\le\nu\le J_r^*\)，则 \(y=e^{-\theta\nu}\ge p\)，
\[
      G(y)\ge1-e^{-N\Delta^2/2}-y^N
            \ge1-e^{-N\Delta^2/2}-e^{-4}.
\]
若 \(\nu>J_{r'}^*\)，则 \(y<p'\)，有 \(G(y)\le e^{-N\Delta^2/2}\)。两处分别用 \(k-1<N(p+p')/2\) 和 \(k\ge N(p+p')/2\)。为核对尾界，对单次指示变量，中心化对数矩母函数在零的值和斜率皆零，二阶导数为某个伯努利方差，至多 \(1/4\)。对 \(N\) 次相加后取参数 \(\pm2\Delta\)，偏离均值至少 \(N\Delta/2\) 的指定单侧概率至多 \(e^{-N\Delta^2/2}\)。由 (13)，第一段 \(P\ge9/10\) 对充分大 \(Q\) 成立，其他实数上 \(P\ge0\)。

在 \(r'\) 一边按三段求和。

1. 若 \(\nu<(r')^{-4}\)，则由 (7) 有 \(T_r|\nu|\le C\)。因为删掉了 \(j=N\)，对包括 \(y>1\) 在内的所有 \(y=e^{-\theta\nu}>0\) 有
\[
 |G(y)|\le (y+|1-y|)^N-y^N
       \le N |1-y|(1+2|1-y|)^{N-1}\le C T_r|\nu|.
\]
由 (7) 于 \(r'\) 和 \(T_r\le (r')^4/4\)，该段 \(P\) 的总和为 \(O(1)\)。这一步处理任意重数的正原指数和零指数。
2. 若 \((r')^{-4}\le\nu\le J_{r'}^*\)，则 \(P\le1\)，总和至多 \(C_{r'}\)。
3. 若 \(\nu>J_{r'}^*\)，则
\[
                           P(e^{-\theta\nu})\le e^{-T_{r'}\nu}.     \tag{16}
\]
先固定足够大的 \(B_D\)。在 \(\nu\le B_D\Omega\) 时，上述二项尾给 \(P\le e^{-c_D N(q')^{-1/6}}\)。又
\[
   \frac{T_{r'}}{T_r}
       =A(q')^{-1/4}\frac{(r')^4}{T_r}\le64A(q')^{-1/4},
           \qquad T_{r'}\nu\le C_{A,D,B_D}N(q')^{-1/4}.
\]
因此可增大 \(Q\) 得 (16)。若 \(\nu\ge B_D\Omega\)，则 \(P\le4^N e^{-2k\theta\nu}\le e^{-k\theta\nu}\)，只需 \(B_D D\gamma\ge\log4\)。又 \(k\theta\ge\gamma T_r/2\ge T_{r'}\) 对充分大的 \(Q\) 成立。由 \(J_{r'}^*\ge(r')^{-4}\) 和 (11)，整个高段至多 \(C\log(eq')\)。此处为无限尾保留了正时衰减。

用 (11) 补回 \(r\) 的较低段，(15) 给
\[
                    C_r\le(10/9)C_{r'}+C\log(eq).
\]
由 (8)，可取 \(Q\) 足够大使 \(\log(eq')\le(4/5)\log(eq)\)。当 \(1\le q<Q\) 时，所计根满足 \(1\le r^4\nu\le2Q\)，(7) 给 \(C_r\le C_Q\)。因为 \((10/9)(4/5)<1\)，逐层回代得 \(C_r\le C_\varepsilon\log(eq)\)。取 \(r=1\) 即 (12)。

## 4　指数多项式向右外推

写 \(W=W_n(1,Y,Z)\)，沿任何 \(W\to\infty\) 序列。要证明
\[
                   \liminf\frac{W_n(2,Y,Z)}{W_n(1,Y,Z)}\ge1.       \tag{17}
\]
取 \(0<\varepsilon<1/4\) 固定，读两份普通迹
\[
 \begin{split}
 F(t)&= Z_n(t;1/2,Y,Z)-Z_n(t/2;1,Y,Z)\\
     &=H(1/2;t,Y,Z)-H(t/2;1,Y,Z).                                 \tag{18}
 \end{split}
\]
在 \(1-\varepsilon\le t\le1\)，第一份半移按 (3) 只沿 \(t\to1\) 伸一根，取左端 \(\varepsilon t\)。其奇支有 \(w-a_n\ge(1-\varepsilon)tW-C_\varepsilon\)。第二份半移的奇支有 \(w-a_n\ge W-C\)。各留出时间比例 \(\varepsilon\) 用 (2)、(5) 付清余下标记和，得到
\[
    \sup_{1-\varepsilon\le t\le1}|F(t)|
       \le C_\varepsilon e^{-(1-\varepsilon)^3 W/2}
       \le C_\varepsilon e^{-(1-3\varepsilon) W/2}.              \tag{19}
\]
下面把这段精度保到 \(t=2\)，只损失 \(e^{o_\varepsilon(W)}\)。

### 4.1　以 \(o(W)\) 个次数和根控制两表

把 (18) 首行两张表的项写成 \(e^{-t\omega}\)。第一表 \(\omega=w_i-a_n\)，第二表 \(\omega=(w_i-a_n)/2\)，各用自己的空间。令
\[
             B=(1-\varepsilon)W/2,\qquad
             m=\left\lceil\frac{4W}{\log(e+W)}\right\rceil .
\]
两表分别在整个 \(1-\varepsilon\le t\le2\) 上作如下处理。

* \(\omega>B\) 的和至多 \(C_\varepsilon e^{-(1-2\varepsilon) B}\)。这里先在 \(t=\varepsilon\) 留出 \(\sum_{\omega>B}e^{-\varepsilon\omega}\le\sum\omega^2e^{-\varepsilon\omega}\le C_\varepsilon\)，已取 \(B>1\)。由 (2) 得到此界。
* \(1<\omega\le B\) 的编号数至多 \(C_\varepsilon\log(e+W)\)。第一表在 (12) 取 \(S=(1/2,Y,Z),\,\Omega=W/2\)。第二表取 \(S=S_0,\,\Omega=W\)，其 \(\nu_i(1)=2\omega_i\)。这些项原样保留。
* \(\omega\le1\) 含全部正原指数，且 \(-C\le\omega\le1\)，由 (2) 在固定时长给 \(\sum_{\omega\le1}\omega^2\le C\)。每个 \(n\) 此段有限。把每根的指数函数在零处展开到次数 \(m\)，**只展开本段**。余项的绝对和至多
\[
                C\frac{C_1^{m+1}}{(m+1)!}\sum_{\omega\le1}\omega^2
                           \le e^{-2W}
\]
对充分大 \(W\) 成立，因为 \(m\log m=(4+o(1)) W\)。没有要求该多项式的常数项与一次项一致有界。

于是存在
\[
         f(t)=p_m(t)+\sum_{\ell=1}^{M} c_\ell e^{-\omega_\ell t},
 \quad \deg p_m\le m,\quad \omega_\ell>1,\quad
        M\le C_\varepsilon\log(e+W),
\]
使得
\[
 \sup_{[1-\varepsilon,2]}|F-f|
        +\sup_{[1-\varepsilon,1]}|f|
           \le C_\varepsilon e^{-(1-3\varepsilon)W/2}.           \tag{20}
\]
因为 \((1-2\varepsilon)(1-\varepsilon)\ge1-3\varepsilon\)，两份远尾的指数都足够。\(p_m\) 合并了两表的大重数部分，指数项允许碰撞和任意符号。

### 4.2　只用等距实节点

置 \(d=m+1+M=o_\varepsilon(W)\)，
\[
 L=\left\lceil \frac{(1+\varepsilon)d}{\varepsilon}\right\rceil,\qquad
 \delta=\frac{1+\varepsilon}{L},\qquad t_j=1-\varepsilon+j\delta .
\]
前 \(d\) 个点 \(t_0,\ldots,t_{d-1}\) 在 \([1-\varepsilon,1]\)，且 \(t_L=2\)。作为形式幂级数，有
\[
   Q(z)\sum_{j\ge0} f(t_j)z^j=A(z),\qquad
   Q(z)=(1-z)^{m+1}\prod_{\ell=1}^{M}(1-e^{-\omega_\ell\delta}z),
                      \qquad \deg A<d .
\]
对次数不超过 \(m\) 的多项式取 \(m+1\) 阶差即为零，对各几何数列用一阶递推即得。各倒根都在 \([0,1]\)，包括 \(m+1\) 个 1。故
\[
 \|A\|_1\le d\, 2^d \max_{0\le j<d}|f(t_j)|,\qquad
       0\le [z^j]Q^{-1}\le \binom{j+d-1}{d-1}.
\]
前式仅取卷积的前 \(d\) 项。提取 \(z^L\) 得
\[
 |f(2)|\le d\,2^d\binom{L+d-1}{d-1}\max_{j<d}|f(t_j)|
          \le e^{O_\varepsilon(d)}\max_{j<d}|f(t_j)|.
\]
这里 \(L=O_\varepsilon(d)\)。把 (20) 用于两端就有
\[
                 |F(2)|\le e^{-(1-3\varepsilon)W/2+o_\varepsilon(W)}.
                                                                    \tag{21}
\]
此处只向右外推，较晚节点不需要先验小量。使用了固定正时间上的完整迹。近零大重数若逐根递推，\(d\) 将可能远大于 \(W\)。

## 5　所有奇分量和尺度闭合

由 (18) 和 (21)，
\[
 H_1(1/2;2,Y,Z)
       \le |F(2)|+H_1(1;1,Y,Z)
       \le e^{-(1-3\varepsilon)W/2+o_\varepsilon(W)} .            \tag{22}
\]
第二项可在时间 \(1/4\) 用 (2)、(5)，得到 \(C e^{-3W/4}\)。旁观轴 \(j=2,3\) 还需单独处理。记 \(H_{1j}\) 为同时沿两轴各半移的亏量。按[伸长稿 (9)](../physical-additive106/README.md)用同缝换轴，
\[
 (H_{1j}-H_1)(1/2;2,Y,Z)=(H_{1j}-H_1)(1;1,Y,Z).
\]
两边均为两份**扭迹**之差。时间 \(1/2\) 的原周期含长轴位移 1 和旁观轴的半周期，将其加倍后扣掉两根整圈即得长度 1 的原时间轴纯周期。因此交换后仍是两轴各半移。由逐编号的奇偶三角不等式，
\[
 H_j(1/2;2,Y,Z)\le2H_1(1/2;2,Y,Z)+H_j(1;1,Y,Z).
\]
这给 (22) 对旁观轴的同一指数。每个有奇分量的编号至少为其中一项贡献 \(2e^{-w_i(2,Y,Z)/2}\)，因为 \(a_n\ge0\)。正整数重数至此不能丢。故
\[
             W_n(2,Y,Z)\ge(1-3\varepsilon)W-o_\varepsilon(W).
\]
先送 \(W\to\infty\)，再令 \(\varepsilon\downarrow0\) 便得 (17)。

对有限组 \(Y,Z\in\{1,2\}\)，取 \(\varepsilon=1/40\)，有同一个 \(W_0<\infty\)。在充分晚的 \(n\) 及 \(W_n(1,Y,Z)\ge W_0\) 时，单轴加倍后至少保留 \(9/10\) 倍最低奇能量。否则可取违反此式且 \(W\to\infty\) 的序列。由立方置换，若 \(W_n\ge(10/9)^2W_0\)，逐轴三次加倍，换到下一层时间单位，得
\[
      W_{n+1}=2W_n(2,2,2)
                 \ \ge\ 2(9/10)^3 W_n
                 \ =\ \frac{729}{500}W_n .                       \tag{23}
\]
已完成的前两步仍达到使用阈值。右边严格大于原值，故一旦越过总阈值即可永久迭代。这与 §1 的多项式粗上端冲突。于是无严格初值时整条尾段 \(W_n\) 有界。面积审计 (F)、(H) 给任意固定 \(x,Y,Z>0\) 的 \(D_n\ge e^{-C(1+W_n)}\)，得到 (1)。

## 6　两个去掉全尾首指数条件的推论

仍假设 \(X_nJ_n=O(1)\) 且无严格初值。由 (1)，在所有充分晚的层有
\[
      \boxed{\qquad X_nJ_n\ge c>0,\qquad X_nb_n\ge c'>0 .\qquad}   \tag{24}
\]
特别地 \(J_n,b_n\) 各自至少为 \(c''/(n+1)\)。在 (1) 的固定形状上还可等价检查 \(X_n|\log[Z_n(4x;x,Y,Z)/Z_n(2x;2x,Y,Z)]|\) 的下极限，由 (2)、\(Z_n\ge1\) 和 \(h_n\asymp X_n\) 即得。

第一项用 (3) 将一根奇标记从单位立方搬到 \(S_*\)，它在时间一的真空归一热权至少为一个正常数。由[三角比较 (T1)](../physical-flataudit103/TRIANGLE.md)，所有非零标记的真空归一热权至多 \(C K_n(1)J_n\le C X_nJ_n\)。

第二项接[伸长稿 §6](../physical-additive106/README.md)，这里说明全尾前提的替换。反设沿一列 \(h_nb_n\to0\)。沿此列取 \(m=n+k(n)\)，使 \(k(n)\to\infty\) 足够慢而 \((1+k)16^k h_nb_n\to0\)。对每个固定正空间 \(S\)，最终 \(2^kS\) 每边至少为 1。压强单调及 \(h_m\le h_n+Ck\) 给
\[
                      h_m a_m(S)\longrightarrow0 .                \tag{25}
\]
考虑任一固定伸长 \((t;v,Y,Z)\mapsto(t/2;2v,Y,Z)\)，沿保标记支配对，将相应原指数记作 \(\lambda_i,\mu_i\)，第二个已除以二。由 (2)、(25)，\(K_m(t/2;v,Y,Z)-K_m(t;v,Y,Z)=O(1)\)，故 \(\sum_i w_i e^{-tw_i}=O(1)\)。取 (3) 左端 \(0<\tau<v/2\)，倍率 \(R=(2v-\tau)/(v-\tau)\)，有
\[
   (\lambda_i-\mu_i)_+\le a_m(v,Y,Z)
        +(R/2)a_m(\tau,Y,Z)+(R/2-1)w_i .
\]
用 \(t e^{t\lambda_i}\) 乘右边求和，先取 \(m\to\infty\) 再令 \(\tau\downarrow0\)，得到 \(\sum_i(e^{t\lambda_i}-e^{t\mu_i})_+\to0\)。逆向把 \((t/2;2v,Y,Z)\) 换轴读成 \((2v;t/2,Y,Z)\)，再伸长 \(t/2\) 到 \(t\)，同一估计给两份**总迹**的逆向上界。两总迹之差遂趋零，故原保标记配对的绝对差之和也趋零。由 (25)，两端可同时换回真空归一。

任取固定整数 \(j\ge1\)。沿三根空间边各加倍 \(j\) 次，时间每步减半。记 \(\ell_l\) 为第 \(l\) 层单位立方时间 \(1/2\) 的真空归一奇热权。由刚证的绝对差估计，
\[
        \ell_{m+j}=\sum_{\mathbf m_i\notin(2\mathbb Z)^3}
               e^{-(16^j/2)w_i(1,1,1)}+o_j(1)
\]
右边能量用第 \(m\) 层单位。面积审计 §1 由相位倍乘给非零标记 \(w_i\ge c_0>0\)。再在时间 \(1/4\) 用 (2)、(5)，右边上极限至多 \(C e^{-c_0(16^j/2-1/4)}\)。左边由 (1) 对每个 \(j\) 共有严格正下端，取 \(j\) 固定充分大即矛盾。此证只在移动子列 \(m\) 上用了 (25)。

## 7　核验与边界

* **正向衔接。** 在原相接口所列前提下，子列高峰或固定 \(4:1\) 矩形与方形的绝对迹差下极限为零，配合 \(X_nJ_n=O(1)\) 即给严格初值。[BRIDGE §3](../physical-roofaudit100/BRIDGE.md) 另用相容第一层回传、反射词与支撑相输入。没用第 92 轮更强的 ROOF 阈值。
* **依赖核对。** (9) 必须保留每个 \(T\) 自己的 \(\Omega T\)，\(\gamma\) 在取 \(A\) 之前固定。(12) 在 \(S=(1/2,Y,Z)\) 仍以 \(S_0=(1,Y,Z)\) 的 \(W\) 作基准。两表共用 (18) 的真实时间，缩回第一轴没有同时改动旁观轴的长度。(21) 的增长费用与两个真实谱隙之间的距离无关。正原指数都在有界段上由二阶矩处理，因此不需另估[正原指数和 (54)](../physical-dilate106/SCALAR.md) 中的 \(R\)。
* **反向对照。** 在 (15) 若保留 \(j=N\)，则 \(G(1)=1\)。任意多的零指数都会被计费，(7) 却完全看不见这些重数。仅有二阶上端时把 \(N_0^2\) 个原指数都取成 \(1/N_0\)，其一阶和也可达 \(N_0\)。这说明 (20) 只宜控制泰勒余项，不能从二阶上端单独推出绝对一阶和有界。另在 (21) 若改向左外推，仅一根 \(e^{-\omega t}\) 从 \(t=1\) 回到 \(1/2\) 就可放大 \(e^{\omega/2}\)。这些例子用于局部估计的否证，不是完整 Wilson 表。
* **离线复算。** 从项目根运行
~~~sh
python3 -I -B math_tools/handoffs/2026-12-14/physical-positive107/check.py
~~~
脚本只用标准库，不写文件。逐项核验缩盒体积和时长、带权整数系数与两个方向的概率、等距外推在重根和近碰撞下的恒等式、换轴与旁观奇偶、阈值迭代和局部反向例。渐近估计及上游 Wilson 输入仍依纸面证明。
