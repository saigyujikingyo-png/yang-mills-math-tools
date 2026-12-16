# 三张有理缝共用分母时的局部公式

沿用[第 108 轮逐角展开 (W53)–(W55)](../physical-winding108/LOCAL.md)、[第 109 轮联合极限 (C1)–(C2)](../physical-cut109/README.md)。各根、整数标记、共同减法和原历史均与这两稿相同。取 \(X_nJ_n=O(1),b_n\to0\) 的剩余聚点 \(G\)，无严格初值。先取完每个物理形状所需的细化、外盒及聚点极限。本篇 \(T\to\infty\) 只用在所得的谱上，允许每个 \(T\) 使用一张不同的聚点表，空间 \(S=(x_1,x_2,x_3)\) 在正紧盒 \(I\) 中。\(V=x_1x_2x_3\)，向量相乘、相除皆逐坐标。提出使
\[
          T^{-6} C_G(v/T)\longrightarrow C_*(v),\qquad v>0
\]
的共同子列。\(C_G\) 是[三次长轴系数](../physical-cusp108/README.md)，此处不预设幂律的极限常数。

## 1　只换轴一次，允许余缝分母不互素

记 \(e(y)=\exp(2\pi i y)\)，\(\mathbf m_i\in\mathbb Z^3\) 为平移动量标记。对任意固定有理中心 \(\alpha\in(\mathbb Q/\mathbb Z)^3\)，\(D=\operatorname{ord}(\alpha)\)，令 \(R^2=t^2+|S\xi|^2\)。则
\[
 \boxed{\displaystyle
 \frac{\sum_{E_i\ge1} e^{-t E_i/T}\,e((\alpha+\xi/T)\cdot\mathbf m_i)}
      {V^2T^6}
       = D^{-2}\frac{t^2}{R^2}C_*(DR)+o(1).}                     \tag{J1}
\]
右侧仍用当次 \(S\)。误差对 \(t>0,\xi\in\mathbb R^3\) 的紧集一致。这里只按每个固定 \(D\) 取限，联合余尾另用 (W54)。单方向、双方向可令其他中心及其扰动同时为零。

证明按 \(D\) 归纳。\(D=1\) 正是 (C2)，截去低窗按 (W53) 只改 \(O_I(T^{-6})\)。取一根非零坐标为首轴，写 \(\alpha=(a/p,\beta)\)，\(p>1,\ (a,p)=1\)。\(p\mid D\)，\(p\beta\) 的总阶恰为 \(D/p\)，包括 \(p\) 与 \(\operatorname{ord}(\beta)\) 不互素的情形。取一个固定整数 \(q_*\) 使 \(a q_*\equiv-1\bmod p\)，写 \(\delta=\{q_*\beta\}\) 为两坐标的小数部分。先令
\[
 \xi_1>0,\qquad \xi_\perp=p(b-\delta)\xi_1,\qquad b\in\mathbb Z^2 .
\]
选 \(q\equiv q_*\bmod D,\ q=T/(p\xi_1)+O_D(1)\)，再设
\[
         k=(a q+1)/p,\qquad B=\lfloor q\beta\rfloor+b.
\]
则 \(kp-aq=1\)，原角 \((k,B)/q\) 精确等于
\((a/p,\beta)+(1/p,b-\delta)/q\)。特别没有扔掉 \(q\beta\) 的分数部分。

用[真实换轴 (W8)](../physical-winding108/README.md) 投影前的商格等式。若原时间列为 \(e_0\)，三张纯空间列为 \(e_1,e_2,e_3\)，新空间第一列为 \(q e_0-k e_1-B_1e_2-B_2e_3\)，新时间列为 \(p e_0-a e_1\)。保留两根旁观轴。子式 \(kp-aq=1\) 确保新旧格相等。按新的时间方向切开后有

| 读法 | 时间 | 第一空间长 | 三个角 |
|---|---|---|---|
| 原 | \(t/T\) | \(x_1\) | \(k/q,\ B/q\) |
| 新 | \(x_1/q\) | \(q t/T\) | \(p/q,\ p B/q\) |

先在原格实现各固定有理角，再按 (W53) 取限。两张表扣掉同一个 \(h_n\)。记 \(s=x_1\xi_1>0\)，则新时间乘 \(T\) 趋向 \(ps\)，新第一空间长趋向 \(t/(p\xi_1)\)，空间体积比趋向 \(t/(ps)\)。新中心为 \((0,p\beta)\)，三根实际位移乘 \(T\) 分别趋向 \(pt,\ p x_2\xi_2,\ p x_3\xi_3\)。故新半径趋向 \(pR\)。上句各极限在 \(S\) 改变时读作与右边相差 \(o(1)\)，或先取收敛形状子列。(W53) 的连续性允许上述 \(o(1)\) 的变动。应用归纳假设后，恢复到原体积的系数为
\[
        \left(\frac{t}{ps}\right)^2
        \left(\frac pD\right)^2\frac{(ps)^2}{(pR)^2}
                  = \frac1{D^2}\frac{t^2}{R^2}.
\]
这先证明所选射线上的 (J1)。

由[动量锥 (W34)](../physical-winding108/CONE.md)及稍短时间的热和上端，每个实 \(\xi\) 附近有统一非空的复条带，允许取局部正规极限。右侧在实域解析，因为 \(C_*\) 是正谱的 Laplace 变换。两者之差在零点的每一齐次 Taylor 项都在 \((1,p(b-\delta))\) 处为零，按两根坐标逐次用多项式唯一性，该项恒零。沿实域延拓，得全部 \(\xi\)。这也排除了取不同子列改变右侧的可能。与[旧式 (W59)](../physical-winding108/LOCAL.md)相比，第一步保留带分数余数的射线，第二步直接在新切向上降阶，消去了旧式的互素限制。

## 2　三个动量同时固定

用[联合正谱 (D40)–(D42)](../physical-double109/THREE.md) 对 \(C_*\) 的结论。令 \(\omega\) 表示其中的三维质量平方测度 \(\omega_3\)，\(S_d\omega\) 表示 \(a\mapsto d^2 a\) 下的推前，\(r_a=\sqrt{|\mathbf p|^2+a}\)。在本节 \(\mathbf m\in\mathbb Z^3\) 可随 \(T\) 移动。取子列使
\[
   \mathbf p_T=2\pi\mathbf m/(TS)\to\mathbf p,\qquad
   \mathcal R=\{d\ge1:d\mid\mathbf m\text{ 最终成立}\}.
\]
每个整数 \(d\) 的整除事件须最终稳定，且 \(d\mid\mathbf m\) 表示三个分量都整除。令
\[
    c_d^{(3)}=\sum_{l\mid d,\ l\in\mathcal R} l^3\mu_{\rm M}(d/l),
 \qquad \omega_{\mathcal R}
     =\sum_{d\ge1}\frac{c_d^{(3)}}{d^6}S_d\omega,\qquad
    \omega_{\rm prim}=\sum_{d\ge1}\frac{\mu_{\rm M}(d)}{d^6}S_d\omega ,
                                                                    \tag{J2}
\]
其中 \(\mu_{\rm M}\) 为 Möbius 函数。则有局部弱极限及任意正热因子下的弱极限
\[
 \boxed{\displaystyle
   \frac1{(2\pi)^3 VT^3}
       \sum_{\substack{E_i\ge1\\\mathbf m_i=\mathbf m}}\delta_{E_i/T}
  \ \longrightarrow\
   \eta_{\mathbf p,\mathcal R}
   =2\int_{[0,\infty)}
       [\,\mathbf1_{E\ge r_a}\,dE+r_a\delta_{r_a}(dE)\,]
                                          d\omega_{\mathcal R}(a).}
                                                                    \tag{J3}
\]
这里的 \(V\) 只有一次方。窗口从一开始，完全避开零能处可能的非离散余量。

证明写
\(f_\omega(\mathbf p,t)=2\int (r_a+1/t)e^{-t r_a}d\omega(a)\)。
零中心的 (J1) 是 \(f_\omega(\mathbf p,t)d^3\mathbf p\) 在 \(S\xi\) 的 Fourier 变换，采用角频率。按 (W55) 的相位 \(e(-\mathbf m\cdot\xi/T)\) 反演，得到
\((2\pi)^3 f_\omega(\mathbf p_T,t)/V\)。阶 \(d\) 的中心把零中心的变量变为 \(dt,d\xi\)，再乘 \(d^{-2}\)。因此它贡献的密度是
\[
 \frac{(2\pi)^3}{V}d^{-5} f_\omega(\mathbf p_T/d,dt)
       =\frac{(2\pi)^3}{V}d^{-6}f_{S_d\omega}(\mathbf p_T,t).
\]
阶恰为 \(d\) 的角的相位和按全网格容斥，等于 (J2) 中的 \(c_d^{(3)}\)。有 \(|c_d^{(3)}|\le d^3\)，且 \((S_d\omega)([0,b])\le Cb/d^2\)。按 (W54) 先截固定角盒再去尾，密度和及 (J2) 的局部总变差也都绝对收敛。这样得到 (J3) 的每个正时间 Laplace 变换。用半个时间控制远尾，Laplace 唯一性即得所称弱收敛。

**符号和下端。** (J2) 的两个质量测度均非负，且
\[
   \omega_{\mathcal R}=\sum_{l\in\mathcal R} l^{-3}S_l\omega_{\rm prim},
   \qquad
   c b\le\omega_{\rm prim}([0,b])\le
             \omega_{\mathcal R}([0,b])\le C b \quad(b>0).          \tag{J4}
\]
事实上，为实现 \(\mathcal R=\{1\}\)，只须令第一根动量等于一模 \(1,\ldots,j\) 的最小公倍数，此公倍数为 \(o(T)\)，\(j\to\infty\) 足够慢。其他两个坐标可以任意就近取整。因此对每个固定 \(p=|\mathbf p|>0\)，(J3) 的原始能量测度非负。对其以 \(\phi(E^2-p^2)/(2p)\) 测试，\(\phi\) 为非负连续紧支撑，再送 \(p\to\infty\)。原子项趋于 \(\int\phi\,d\omega_{\rm prim}\)，连续项在 \(\phi\) 支撑内的长度为 \(O(1/p)\)，故极限非负。绝对收敛允许按 \(d=l k\) 重组得首式。下端用
\[
     \omega_{\rm prim}([0,b])\ge
          (1-\sum_{d\ge2}d^{-6})\omega([0,b]).
\]
这里 \(\omega([0,b])\asymp b\) 来自 (D42)。同样的下端对 \([0,b)\) 成立。

## 3　光锥内每个格点有多少根

对 \(B>|\mathbf p|\)，有
\[
 \eta_{\mathbf p,\mathcal R}([0,B])
      =2B\,\omega_{\mathcal R}([0,B^2-|\mathbf p|^2]),
 \qquad
 \eta_{\mathbf p,\mathcal R}([0,B))
      =2B\,\omega_{\mathcal R}([0,B^2-|\mathbf p|^2)).              \tag{J5}
\]
右侧第一式中连续部分长度为 \(B-r_a\)，对应的点质量为 \(r_a\)。若 \(B\le|\mathbf p|\)，两值均为零，由 (J4) 在零点无原子。记 \(N_{\mathbf m}(T)\) 计 \(1\le E_i\le T\) 且 \(\mathbf m_i=\mathbf m\) 的根。任意 \(|\mathbf p_T|\to p<\infty\) 有
\[
 c_I(1-p^2)_+
 \ \le\ \liminf T^{-3}N_{\mathbf m}(T)
 \ \le\ \limsup T^{-3}N_{\mathbf m}(T)
 \ \le\ C_I(1-p^2)_+.                                            \tag{J6}
\]
对反例列再取所有固定参数的共同子列，应用 (J3)–(J5) 的开闭端点即可。无界动量比用 (W34)。因此任给 \(0<\epsilon<1\)，
\[
 \begin{array}{ll}
   N_{\mathbf m}(T)\asymp_{I,\epsilon}T^3
                & (|2\pi\mathbf m/S|\le (1-\epsilon)T),\\
   N_{\mathbf m}(T)=o_I(T^3)
                & (\liminf |2\pi\mathbf m/(TS)|\ge1).
 \end{array}
\]
第一行包括 \(\mathbf m=0\)，并且使用完整共同余类。还没有排除质量平方测度在正点的原子，故未把 (J5) 中的开闭端点等同，也没有声称逼近锥边的任意薄壳都有匹配下端。

若需相对误差的热和，只要 \(\mathbf p_T\) 有界，(J3) 的热主项有统一正下端。可把 (J2) 的 \(\omega\) 换为当前 \(T^{-6}C_G(\cdot/T)\) 的质量测度，\(\mathcal R\) 换为当前共同除数集，误差仍为 \(o(1)\)。确实 (D42) 给各层质量测度的紧段界与指数尾，任何聚点的变换由 (D40) 确定，故与取限后使用的测度相同。所有这些读数约束无初值分支，尚未在原格上对该分支作出排除。

## 4　消去未知系数，留下共同除数

记 \(H=H(T)\ge1\)，\(T/H\to\infty\)。对任一固定 \(D_0<\infty\)，允许 \(|\mathbf m|\le D_0 H\)。写
\(\sigma_{-5}(\mathbf m)=\sum_{l\mid\mathbf m}l^{-5}\)，包括
\(\sigma_{-5}(\mathbf0)=\zeta(5)\)。则有**不需要选子列的相对公式**
\[
 \boxed{\displaystyle
 \frac{\sum_{H\le E_i\le T,\ \mathbf m_i=\mathbf m} E_i^{-3}}
      {\sum_{H\le E_i\le T} E_i^{-6}}
       =\frac{15\pi^2}{2 V\zeta(8)}\sigma_{-5}(\mathbf m)+o(1).}   \tag{J7}
\]
上下求和在同一张聚点表、同一盒、同一个能段。没有先在不同谱中各挑一个好子列。若 \(H=1\)，结论同时给出每个固定格点与原始格点的加权数量比趋于 \(\sigma_{-5}(\mathbf m)\)。

证明用 \(R\in[H,T]\) 以 \(dR/(R\log(T/H))\) 作平均，暂取一列并再提取使共同除数事件最终稳定及
\[
            \operatorname{avg}_R R^{-6}C_G(1/R)\to A .
\]
由 (W17)，\(A\) 有统一正下端。在平均区间将 \(R\) 乘任给固定常数只改变有界对数长度，故相应函数平均在每个 \(t>0\) 趋于 \(A t^{-6}\)。取 \(R\) 层质量测度，按 (D40)–(D42) 它是 \(C_G\) 的质量测度作缩放后所得，故可测且在紧段有统一质量上端。平均后的极限由变换唯一性确定，[三维谱归一 (C25)](../physical-cut109/AUDIT.md) 给 \(d\omega=A\,da/(768\pi)\)。直接复核，(D41) 的密度为 \(A(3E^2-|\mathbf p|^2)/(384\pi)\) 于锥内，动量积分为 \(A E^5/120\)，热和正好 \(A t^{-6}\)。

固定 \(R/H\) 有上端的部分在平均中可弃。剩下 \(\mathbf p_R=2\pi\mathbf m/(RS)\) 可以任意靠近零。因此 (J3) 的热版本可在平均中一律取 \(\mathbf p=0\)。严格地，热和若在 \(R/H\to\infty\) 的一列上有固定误差，则选共同的 \(C_*\)、整除事件及形状子列，用 (J3) 最后一段即矛盾。在全部区间上的有界性另由 (W43) 及短时间截尾给出。(J2) 平均后的 Lebesgue 密度是
\[
     \frac{A}{768\pi}\sum_{d\ge1}\frac{c_d^{(3)}}{d^8}
       =\frac{A}{768\pi\zeta(8)}\sum_{l\in\mathcal R} l^{-5}.
\]
这里 \(S_d\) 用于 Lebesgue 测度还产生 \(d^{-2}\)。于是按 (J3)，在 \(\mathbf p=0\) 处能量密度是该常数乘 \(6E^2\)，时间一热积分是该常数乘 \(12\)。

最后对 \(j=3,6\)，将 \(R^{-j}e^{-E/R}\) 在整个正半轴用 \(dR/R\) 积分，得 \(\Gamma(j) E^{-j}\)。只积 \([H,T]\) 并把能窗截在同一区间，两个端点合计代价在未除对数前为 \(O_I(1)\)。确实两种计数在 \([1,L]\) 各为 \(O_I(L^j)\)，逐倍档求和，大能端指数衰减，小能端按 \(j\) 次幂衰减。故分子除以对数长度的主项是
\((2\pi)^3 V\cdot6A\sigma_{-5}(\mathbf m)/(768\pi\zeta(8))\)，分母为 \(V^2 A/120\)。二者相除即 (J7)。任给一列均能再如此提取，未知 \(A\) 已相消。

这个系数有独立的反向校准。[非离散模型 (72)–(73)](../physical-cusp108/MODELS.md) 的 \(A=2\zeta(8)\)，固定动量的密度为
\(\pi^2 V\sigma_{-5}(\mathbf m)(3E^2-p_{\mathbf m}^2)/24\) 于锥内。对数主项的比值也恰为 (J7)。它在每个正能小开窗保留连续谱，违反真实聚点的整数重数。故 (J7) 可用于反查原式与否定候选谱，仅从该系数无法排除平方体积增长。
