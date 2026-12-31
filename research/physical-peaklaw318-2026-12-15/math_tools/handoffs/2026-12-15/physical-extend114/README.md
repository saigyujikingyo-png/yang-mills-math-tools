# 第 114 轮　两个空间长轴上的热和与移动下端

**主要结果是 X33–X34 的固定标记归约。** 记 \(E_1(Y)\) 为空间 \((Y,Y,1)\) 中精确联合标记 \((1,0,0)\) 的第一根正能量，空行取无穷。在以下整族条件下，所求的全族 \(E_i(X,Y,Z)\ge c/Z\)（全部非零三维标记）等价于每张固定表都有 \(Y E_1(Y)\to\infty\)。若全族下端失败，就有一张固定表满足
\[
   E_1(Y)\lesssim (1+\log Y)^5/Y\quad(Y\gg1),\qquad
   \limsup_n n^{-1}\sum_{j=1}^n [4^jY E_1(4^jY)]^{1/5}\le C .
\]
此外，若下端失败，[C25](../physical-cusp114/README.md) 中先按纵整数非零取最低能量、再送纵长到无穷的 \(\gamma(Y,1)\) 也满足 \(Y\gamma(Y,1)=O(1+\log Y)\)，且沿四倍序列的算术平均有界，见 X36。本文未证明固定第一根必逃逸，未得到无条件的 \(c/Z\) 下端。

* **最短衔接。** §§1–2 的 X1、X3 跨两边比较全部非零标记，X4 给一个尺度即可启动的充分条件。§4.2 把整族问题收回一张表。若只检验 \(\gamma\)，可直接转到 §8.4。精确单位标记用 §7 的短弧积分与 §8 的整圈剪切。X33–X36 只需 §3 开头的 \(O(T^2)\) 上端，可省去严格幂界和 §5 的逐行上端。
* **额外的幂界。** §3 在两次正权平均后用换轴、锥支撑及平面形变，证明同热比例的方盒非零标记热和为 \(O(T^{1/2-\delta})\)，\(\delta>0\)。这一上端与 X19 合用，表明若下端失败，则 \(b(T)\) 的对数增长系数严格小于 \(1/4\)。§§5–6 另给两个精确整数的有限形状计数和任意方向的窄质量窗上端。

采用 [#108 (1)、(7)、(9)](../../2026-12-14/physical-cusp108/README.md)、[实倍率 (67)](../../2026-12-14/physical-cusp108/REAL.md)、[#110 K7、K42、K49](../physical-cone110/README.md) 的同一张剩余表 \(G\)。保持原群、全 Gauss 谱、联合平移标记、正整数重数及共同四体积减法。先固定有限物理前缀，沿原历史完成加细与扩盒，再用 \(u_n=2^nu_0\) 及 \(X_nJ_n=O(1),\ b_n\to0\) 提取带标记极限。以下只在取得的 \(G\) 上改变长度。需要整族时保留原运行全部聚点及其固定整数层移。采用同轮 [E1](../physical-energy114/README.md)、[B8](../physical-boundary114/DICHOTOMY.md)、[C15、C34–C35](../physical-cusp114/README.md) 的结论，不在此重证这些输入。

固定 \(Z>0\)，写
\[
 M(t;x,Y)=\sum_{\mathbf m_i\ne0}e^{-t E_i(x,Y,Z)},\qquad
 H_\rho(t)=M(\rho t;t,t),\qquad
 b(t)=t\inf_{\mathbf m_i\ne0} E_i(t,t,Z).
\]
空和为零，空下确界为无穷。\(M\) 保留**所有非零三维标记**，包括正在伸长的边上整数为零的根。非空则下确界为最小值。下文 \(\log\) 为自然对数，\(\log_2\) 单独标明。

## 1　从同面积差读出终点全部非零标记

旁观边 \(Y,Z\) 暂略。记 \(\mathcal D(t,L)=G(t;L)-G(\sqrt{tL};\sqrt{tL})\)。对任意 \(X\ge t>0\) 和 \(1/2\le \rho<1\)，有
\[
 \boxed{\begin{aligned}
 M(t;X)&\le 2M(X;t)+\mathcal D(t,2X),\\
 M(t;X)&\le 34(1-\rho)^{-2}(X/t)^2 M(\rho t;t).
 \end{aligned}}                                                     \tag{X1}
\]
常数与表和所有边长无关。先证第一行。令 \(r=X/t>1\)，在 (67) 取原空间边为 \(t\)，热时间为 \(2X\)。因同面积方形值最小，
\[
 \mathcal D(t,2X)\ge G(2X;t)-G(2t;X).
\]
末斜率项非负。保留任一条弦，写 \(w=t E_i(X)\)，\(B=X E_i(t)\)，由 K7 有 \(w\le B\)。该项贡献恰为
\[
 2X \int_{E_i(X)/r}^{E_i(t)}(e^{-Xv}-e^{-2Xv})\,dv
   = f(w)-f(B),\qquad f(w)=2e^{-w}-e^{-2w}.                        \tag{X2}
\]
对 \(w\ge0\)，\(f\) 非增且 \(e^{-w}\le f(w)\le2e^{-w}\)。只保留所选联合标记的弦再求和，得到 X1 第一行。可先在两端离零的紧能窗上按联合标记配对，再穷尽保留的根。其余正根的弦和末斜率均非负。这里 \(r=1\) 时第一行直接成立。特别 \(w\) 很小时也不必除以 \(1-e^{-w}\)。

再令 \(A=2X/t\ge2,\ h=-\log \rho,\ N=\lceil \log A/h\rceil,\ s=A^{1/(2N)}\)。取
\[
 z_j=s^j t,\qquad L_j=A t/s^j,\qquad 0\le j<N .
\]
有 \(s^2 z_j\le L_j\)，且 \(s^{-2}\ge\rho,\ s-1\ge h/4\ge(1-\rho)/4,\ 1-s^{-4}\ge1-\rho\)。这是因为 \(\log A\ge h\)，故 \(\log A/h\le N\le2\log A/h\)。将 [C16–C17](../physical-cusp114/README.md) 逐段相加，右侧插缝费用先由纵标记非零的热和支付，再上放到所有非零标记。依 K7，
\[
 \begin{aligned}
 \mathcal D(t,At)
 &\le\sum_{j<N}
 \frac{L_j(L_j-s z_j)}{s^2 z_j(s^2 z_j-s z_j)}\,2 M(z_j;s^2 z_j)\\
 &\le\frac{2 A^2}{s^3(s-1)}
      \sum_{j<N}s^{-4j}M(\rho t;t)
 \le 8 A^2(1-\rho)^{-2} M(\rho t;t).
 \end{aligned}
\]
用 \(M(X;t)\le M(\rho t;t)\) 即得 X1。

**归一核对。** 在 X2 把热时间改为 \(\sigma X,\ \sigma>1\)，积分严格为
\[
 \sigma X\int_{w/X}^{B/X}(e^{-Xv}-e^{-\sigma Xv})\,dv
  =[\sigma e^{-w}-e^{-\sigma w}]-[\sigma e^{-B}-e^{-\sigma B}].
\]
若把方括号各除以 \(\sigma-1\)，左端及上控它的普通同面积差也要同除。例如 \(\sigma=17/16\) 时要多付 \(16\) 倍。取 [V41](../physical-cone114/README.md) 修订稿的 \(\sigma=2,\ X=8t\)，用 \(s=\sqrt2\)，在 \(R=L/z=16,8,4,2\) 上作 C16，各次 C17 只付 \(2M(t;2t)\)，而 \(M(8t;t)\le M(t;2t)\)。于是所需系数不超过
\[
  2+\frac{2}{4-2\sqrt2}\sum_{R\in\{16,8,4,2\}}R(R-\sqrt2)<512 .
\]
这也核对了 V41 中的同热时间上端。

## 2　跨过第二条边，再用整数重数

对任意 \(X,Y\ge t,\ 1/2\le\rho<1\)，
\[
 \boxed{\quad
 M(t;X,Y)\le 2^{19}(1-\rho)^{-4}
                 (XY/t^2)^2 H_\rho(t).
 \quad}                                                          \tag{X3}
\]
令 \(\sigma=\rho^{1/3}\)，两次使用 X1，第二次的起始边长和时间都取 \(\sigma t\)，最后一步把空间边 \(\sigma t\) 配回 \(t\)。具体为
\[
 \begin{aligned}
 M(t;X,Y)&\le34(1-\sigma)^{-2}(X/t)^2 M(\sigma t;t,Y)\\
 &\le34^2(1-\sigma)^{-4}\sigma^{-2}(XY/t^2)^2 M(\sigma^2t;t,\sigma t),\\
 M(\sigma^2t;t,\sigma t)&\le M(\sigma^3 t;t,t).
 \end{aligned}
\]
由 \(1-\sigma\ge(1-\rho)/3\)，\(4\cdot 34^2\cdot 3^4<2^{19}\)。这也说明只把 X1 两次取在相同起始边长时会少算一次时间损失。

取 \(1/2\le \rho_0<1\)。有如下**单一尺度的充分条件**，其中数值只为给出绝对阈值，未作优化。
\[
 \boxed{\quad H_{\rho_0}(T)\le 2^{-256}(1-\rho_0)^{32}
 \quad\Longrightarrow\quad
 \inf_{\substack{X,Y\ge T\\\mathbf m_i\ne0}} E_i(X,Y,Z)
                       \ge \frac{32\log 2}{T}.\quad}              \tag{X4}
\]
若 \(T\ge Z\)，补用 C35 后，任意 \(X,Y>0\) 的右端可取 \(\min(c_*,32\log 2)/T\)。X1–X4 本身没有使用 C35。对于一张固定表且只给 C15 时，\(X\ge Y\ge Z\) 且 \(Y\le T\) 的部分也可在 \([Z,T]\) 用 C15、K7 和 K42 补齐。

证明 X4。写 \(t_j=2^jT,\ \rho_j=1-(1-\rho_0)2^{-j},\ d=\log_2(1/(1-\rho_0)),\ c_j=23+4d+4j\)。先沿方盒走，最后可切换成只伸长最长边。交换两边使 \(X\ge Y\ge T\)，写
\[
 k=\lfloor\log_2(Y/T)\rfloor,\qquad l=\lfloor\log_2(X/T)\rfloor,
 \qquad V_j=\min(t_j,Y),\qquad
 H_j=M(\rho_j t_j;t_j,V_j).
\]
在 \(j\le k\) 时，任意 \(t_j\le X',Y'\le 2t_j\) 都可用 X3，得 \(M(t_j;X',Y')\le2^{c_j}H_j\)。在 \(j>k\) 时固定 \(V_j=Y\) 只对第一条边使用 X1，任意 \(t_j\le X'\le2t_j\) 同样有 \(M(t_j;X',Y)\le2^{c_j}H_j\)。因此对 \(j<l\) 及末步分别有
\[
 H_{j+1}\le(2^{c_j}H_j)^{2\rho_{j+1}},\qquad
 M(t_l;X,Y)\le 2^{c_l}H_l.                                        \tag{X5}
\]
第一式利用每根均有正整数重数，拆成单位副本后 \(\sum a_i^p\le(\sum a_i)^p\) 于 \(p\ge1\)。若允许任意小的正权 \(w<1\)，只放一根就会遇到 \(w>w^p\)。

非空时设 \(L_j=-\log_2 H_j\) 及 \(P_j=2^j\prod_{v=1}^j\rho_v\)，则 \(2^{j-1}\le P_j\le2^j\)，因为 \(\sum_{v\ge1}(1-\rho_v)\le1/2\)。故
\[
 \frac{L_j}{P_j}\ge L_0-\sum_{n<j}c_n/P_n
 \ge L_0-108-16d .
\]
末式用了 \(\sum 2^{-n}=\sum n2^{-n}=2\)（从 \(n=0\) 求和）。在 X4 的假设下 \(L_j\ge(74+8d)2^j\)，而 \(c_j\le(27+4d)2^j\)。故 \(M(t_l;X,Y)\le 2^{-32\cdot2^l}\)。保留一个实际副本即得 X4。空行时由 X5 直接处理。

## 3　方盒热和的严格幂次界

以下用 C34–C35，允许在同一运行的全部聚点及 \(1\le Z\le2\) 上一起取上确界。用二进层移即可恢复其他 \(Z\)。将证明存在 \(\delta\in(0,1/2)\)，使每个固定 \(\rho>0\) 均有
\[
 \boxed{\quad \sup_{G,\ 1\le Z\le2}H_\rho(T)
                \lesssim_\rho T^{1/2-\delta}\qquad(T\ge1).\quad}    \tag{X6}
\]
这里对应的是两个空间长轴和热时间**同时**伸长，计数没有除以任一空间长度。只用 [C37](../physical-cusp114/README.md) 中先取完单长轴的 \(d\) 估计不能直接得到 X6。

只须对 \(\rho=1/2\) 证明。其他 \(0<\rho<1\) 在 X3 用起始边 \(\rho T\)、终点 \(T,T\) 即可，更大的时间用单调性。记
\[
 N(T)=\sup_{G,\,1\le Z\le2}H_{1/2}(T),\qquad
 p=\limsup_{T\to\infty}\frac{\log(1+N(T))}{\log T}.
\]
K7、X1 及紧形状热和上端给 \(N(T)\le\sup M(1/2;1,T)\lesssim T^2\)。反设 \(p\ge1/2\)。下面依次取共同尺度 \(T\) 与长宽比 \(X\) 的两种正权平均，使两次伸长分别留下幂 \(p\) 和 \(\ell\)，不先指定第二次的幂。关键是得到
\[
                  p\le(\ell-1)/2,\qquad \ell\le2,                 \tag{X7}
\]
随后排除等号 \(p=1/2,\ \ell=2\)。

### 3.1　只用正实尺度的平均

说明两次公用的取法。若 \(n_B(v)\ge0,\ v\ge1\) 是一族局部一致有界的读数，\(\sup_B n_B\) 的上增长幂为 \(a>0\)，且上幂列各峰在相对宽度 \(1/(1+\log v)\) 内保留固定正比例，取 \(\epsilon_j\downarrow0\)，取任意足够大的峰 \(v_j\to\infty\) 使
\[
 n_{B_j}(v_j)\ge v_j^{a-\epsilon_j/4},\qquad
 v_j^{\epsilon_j/2}/(1+\log v_j)\to\infty .
\]
将 \(f_B\) 对
\[
 \mathbf1_{v\ge1}\,v^{-a}
          \exp(-\epsilon_j|\log(v/v_j)|)\,dv/v
\]
积分，再除以 \(n_{B_j}\) 对同一权的积分，记作 \([f]_j\)。积分分母有限且至少为 \(c v_j^{-\epsilon_j/4}/(1+\log v_j)\)。固定有界段的贡献对一致有界读数趋零。若 \([|f|]_j\) 有界，则对每个 \(r>0\)，
\[
                       [f(rv)]_j=r^a[f(v)]_j+o(1).               \tag{X8}
\]
只需换元，权的额外倍率介于 \(e^{-\epsilon_j|\log r|}\) 和 \(e^{\epsilon_j|\log r|}\) 之间。下端移出 \(v\ge1\) 的有限区间用局部上端，或取零延拓。这里始终对一张表中的各形状共同积分。

第一次 \(v=T,\ a=p,\ B=(G,Z),\ n_B=H_{1/2}\)。所需峰宽来自 \(H_{1/4}(T)\lesssim T^2\) 和 K7。截到 \(T E_i\le 16\log T\)，截去的 \(H_{1/2}\) 至多 \(O(T^{-2})\)。保留各项在所述宽度内按 K7 只损失固定因子。记
\[
 \mathcal M^\theta(t;x,y)
  =\lim_j\left[\sum_{\mathbf m_i\ne0}
     e^{-Tt E_i(Tx,Ty,Z)}e^{2\pi i(m_{ix}\theta_1+m_{iy}\theta_2)}\right]_j ,
 \qquad \mathcal M=\mathcal M^0 .
\]
下文 \(\Delta(t,x;y)\) 是 \(\mathcal D(Tt,Tx;Ty,Z)\) 的同次平均极限，\(H^{\alpha,\beta}=\mathcal M-\mathcal M^{(\alpha,\beta)}\)。这些函数齐次次数 \(p\)，\(\mathcal M(1/2;1,1)=1\)。正紧盒上的有界性用 X3，以 \(T\min(t,x,y)\) 为起始长度，再用 X8。时间、角和形状等度连续性由 K42、K7 及半时间上端得到。对 \(\Delta\) 还可写成两次实缝亏量的差，如 C17 证明中保留转后的余缝。先在可数稠密集提取再连续延拓即可。同样可以提取带 \(TE_i\) 变量的计数测度极限，正时间热和控制紧窗和远尾。第三个整数非零的部分在此极限为零，由 \(TE_i\ge2\pi T/Z\) 及半时间上端可见。各次平均保留非负性及 K7 的热比较，未主张保留整数重数。四体积共同项在 \(\Delta,H\) 中都消失。

第二次用 \(v=X,\ n(X)=\mathcal M(1/2;X,1)\)。令其上增长幂为 \(\ell\)。有
\[
                   X^p\le n(X)\lesssim X^2,\qquad p\le\ell\le2.
\]
下端将时间与第二空间边同时从 \(1/2,1\) 伸到 \(X/2,X\)，上端用 X1。半时间同样有二次上端，故峰宽同前。所有 \(t,y\) 在正紧盒上的 \(\mathcal M(t;X,y)\) 在这次平均后有界。具体 \(y\ge t\) 时由 X1 上控为 \(C(y/t)^2t^p n(X/t)\)，\(y<t\) 时用 \(y^p n(X/y)\)。时间 \(t\) 可取更小的固定正数。以下以 \(\langle\cdot\rangle\) 表示提取后的这次极限。第二次权取在第一次的极限函数上，等度连续性仍由同一热比较和半时间上端给出。

### 3.2　零纵频率没有占用第二次平均的份额

定义
\[
 d(t,y)=\langle\Delta(t,X;y)\rangle,\qquad
 d_\beta(t,y)=d(t,y)-\langle H^{0,\beta}(t;X,y)\rangle .
\]
这里 \(d\) 是本页两次平均的结果，与 #108 先固定两边再取极限的 \(d\) 分开。对 \(s\in\mathbb R,\ R=\sqrt{t^2+s^2}\)，有
\[
 \boxed{\quad
 \left\langle\mathcal M^{(s/X,\beta)}(t;X,y)\right\rangle
               =(t/R)^\ell d_\beta(R,y).
 \quad}                                                          \tag{X9}
\]
特别 \(d=\langle\mathcal M\rangle,\ d(1/2,1)=1\)。它和 \(d_\beta\) 的齐次次数是 \(p-\ell\)。由 C35，对 \(t\ge t_0>0\) 有
\[
       |d_\beta(t,y)|\le d(t,y)\le
                     e^{-c_*(t-t_0)/y}d(t_0,y).                  \tag{X10}
\]

先证零纵频率的断言。只需看 \(X\) 足够大，\(t,y>0\) 固定。在时间纵向平面上取最短原始向量，长度为 \(r\)，余高 \(U=tX/r\)。则
\[
 t\le r\lesssim\sqrt{tX},\quad U\gtrsim\sqrt{tX},\quad
  |\{\alpha:r\le L\}|\lesssim L^2/(tX)
                           \quad(t\le L\le\sqrt{tX}).
\]
末式对 \(1\le q\le L/t\) 的 \(\|q\alpha\|\le L/X\) 求并即可。先取有理 \(\alpha,\beta\) 作 K49 的换基。在缩放前的实际有限形状中，转到空间的 \(r\) 列沿旁观边 \(y\) 可有倾斜，约去整圈后实际位移在 \([-y/2,y/2]\)，所有长度都以 \(T\) 为单位。余下时间缝在此空间平面中。去掉时间缝的费用在第一次平均后至多
\[
              2\mathcal M(c U;r,y),\qquad c>0
\]
其中 \(c\) 只依赖 \(t,y\)。事实上 [T1](../physical-stress113/README.md) 两种号相加给相对无缝空间的倍率，双曲距离至多 \(2\operatorname{arsinh}(y/(4r))\)。只有平面标记非零的根需要比较。继而把 \(r\) 当时间去掉空间缝，费用至多 \(2\mathcal M(r;U,y)\)。最后无缝同面积差的上端由 C17 给出，是这两种热和之一的两倍以内。在 \(r\ge L\) 上，由 C35 及固定热时间的二次上端，这些费用之和至多 \(C_{t,y}(1+X^2)e^{-c'_{t,y}L}\)。在 \(r<L\) 上直接用 \(0\le\Delta\le 2\mathcal M\) 及 \(0\le H^{\alpha,\beta}\le2\mathcal M\)。上述估计通过角连续性对实角同样成立，等号分界可以从任一侧放宽 \(L\)。

取 \(L=C_{t,y}'\log X\) 且系数充分大，得到
\[
 \int_0^1\left|\Delta(t,X;y)-H^{\alpha,\beta}(t;X,y)\right|d\alpha
   \lesssim_{t,y} X^{-1}+X^{-1}\log^2 X\,\mathcal M(t;X,y).
\]
两项在第二次平均都趋零。这一步可先固定任意有理 \(\beta\)，常数与分母无关。取 \(\beta\) 及 \(\beta=0\) 两式相减，所得角均值之差恰是 \(m_x=0\) 行在第二个整数上的平移亏量。再对 \(\beta\) 平均或直接取双角平均，所有非零平面标记都被删去。由此 \(d=\langle\mathcal M\rangle\)，且 \(m_x=0\) 的非零平面标记在第二次平均后无质量。此论证避免了在全零标记的正能量谱上设任何下端。

最后在固定实际位移 \(s\) 处，换基直接用 \((t,s)\) 那一列作空间，\(r=R,\ U=tX/R\)。去掉转出时间缝仍只需 \(2\mathcal M(c U;R,y)=O(e^{-c''X})\)，**保留**空间缝 \(\beta\)，重新以 \(R\) 为时间即为 \(H^{0,\beta}(R;U,y)\) 的读法。因此
\[
 \Delta(t,X;y)-H^{s/X,\beta}(t;X,y)
       =\Delta(R,U;y)-H^{0,\beta}(R;U,y)+O(e^{-c''X}).
\]
本式及 X8 给 X9。对于实角可以先用稠密有理缝，再用 K42 及固定短时间热和上端。X10 直接由 C35 在 \(X\ge y,\ Ty\ge Z\) 的有限形状先估计。这里不把首次平均的紧盒误差当成 \(X\) 一致误差。

### 3.3　同体积的三个方形差

记
\[
  L(t,y)=(ty)^{-\ell}[d(t,y)-d(y,t)].
\]
则 \(L(t,y)+L(y,z)+L(z,t)=0\) 对一切正实 \(t,y,z\) 成立。事实上用同一个大体积参数 \(V\)，三对中各自的长边依次取 \(X=V/(ty),\,V/(yz),\,V/(zt)\)。第一对的差
\[
 \Delta(t,V/(ty);y)-\Delta(y,V/(ty);t)
\]
在第一次取平均以前，恰为边长 \(\sqrt{V/t},\sqrt{V/t},t\) 与 \(\sqrt{V/y},\sqrt{V/y},y\) 两份普通值之差，三根轴仍同乘 \(T\)，第四根 \(Z\) 固定。三对相加为零。用 X8 对 \(V\) 作第二次平均即得所述恒等式。因为 \(L\) 的齐次次数是 \(p-3\ell<0\)，必有某常数 \(B\) 使
\[
 L(t,y)=b_0(t)-b_0(y),\qquad b_0(t)=B t^{p-3\ell}.
\]
例如令 \(f(t)=L(t,1)\)，交换两因子的次序计算 \(f(tu)=f(t)+t^{p-3\ell}f(u)\) 即得。由 X10 和 \(t\to\infty\) 时的幂次比较，\(B\ge0\)。若 \(B=0\)，则 \(d\) 对称。由 K7 和 X8 可知 \(t^\ell d(t,y)\) 沿 \(t\) 非增，若对称则两轴都可用。两轴同时伸长 \(r>1\) 时应有 \(r^{p-\ell}d(t,y)\le r^{-2\ell}d(t,y)\)，违反 \(d(1/2,1)=1\)。因此 \(B>0\)。

保留第二轴的实角。若 \((t,y,\beta)\) 沿时间与第二空间边的平面换基旋转为 \((U,r,\beta')\)，\(ty=Ur\)，则 K49 在每个有限形状给出
\[
 \boxed{\quad
 d_\beta(t,y)+(ty)^\ell b_0(y)
        =d_{\beta'}(U,r)+(Ur)^\ell b_0(r).
 \quad}                                                          \tag{X11}
\]
具体把 \(\Delta(t,X;y)-H^{0,\beta}(t;X,y)\) 和转后的同一表达式相减。带缝项相等，余下两份方形之差在第二次平均后即 \((ty)^\ell L(r,y)\)。未对形状无关但可能很大的普通读数本身取平均。

固定实际位移 \(s,v\)，在 X9 用 \(\beta=v/y\)，再在 X11 用 \(r=\sqrt{R^2+v^2},\,U=Ry/r\)。由 X10 余项指数小，故
\[
 \lim_{y\to\infty}y^{-\ell}
       \left\langle\mathcal M^{(s/X,v/y)}(t;X,y)\right\rangle
   = B t^\ell(t^2+s^2+v^2)^{-(3\ell-p)/2}.                       \tag{X12}
\]
三个参数均保留。相应的非负计数极限测度 \(\mu(dE,d^2P)\) 支撑在 \(E\ge |P|\)。有限形状中的变量是
\[
   E=T E_i(TX,Ty,Z),\qquad
   P=(2\pi m_{ix}/X,\ 2\pi m_{iy}/y).
\]
确实 K42 保留了该支撑，逐次取极限时每个紧窗用正热和支付，远尾用半时间。角变量一律取上述实际位移，傅里叶和热变换的唯一性给出唯一极限。可以先在每一步对乘固定短时热权后的有限测度作弱提取。这也给出 X9 所在一步的测度 \(\mu_y\)，其第二动量仍按精确整数 \(k\) 分行。

### 3.4　锥支撑给出的第一个幂次限制

令 \(s_0=(3\ell-p)/2>0,\ q=|P|>0\)。X12 在两个位移上作高斯反演，能量热权后的动量密度为
\[
 S(q,t)=\frac B{4\pi\Gamma(s_0)}t^\ell
       \int_0^\infty z^{s_0-2}\exp(-t^2z-q^2/(4z))\,dz.            \tag{X13}
\]
这里可以先将 X12 的负幂写成 Gamma 积分，直接核对右式的 Fourier 变换，零动量处不必先假设有界。对每个 \(q>0\)，\(e^{t q} S(q,t)\) 随 \(t\) 非增。这由锥支撑先对动量小球上的密度积分得到，再用 \(q>0\) 处的连续性。取 \(z=(q/(2t))e^w\)，指数为 \(-qt\cosh w\)。固定 \(q\)，由 \(\cosh w\ge1+w^2/2\) 作高斯支配，令 \(w\sqrt{qt}\) 为新变量得到
\[
 e^{tq}S(q,t)\asymp_q t^{\ell+1/2-s_0}\quad(t\to\infty).
\]
因此
\[
 \eta=s_0-\ell-1/2=(\ell-1-p)/2\ge0 ,
               \qquad 3/2\le 1+p\le\ell\le2.                     \tag{X14}
\]
若只保留一个动量方向，前因子的幂会少 \(1/2\)。

还需要阈值上方的一阶系数。记 \(a=s_0-3/2=\ell+\eta-1>0\)。精确到一个正常数 \(C\)，有
\[
       S(q,t)=C t^\ell\int_q^\infty e^{-tE}(E^2-q^2)^a\,dE .
\]
直接核对时，将
\(e^{-t\sqrt b}=\frac{t}{2\sqrt\pi}\int_0^\infty z^{-3/2}e^{-t^2/(4z)-bz}dz\)
代入分部积分所得
\(t^{-1}\int_0^\infty e^{-t\sqrt{q^2+u}}a u^{a-1}du\)，再将 \(z\) 换成 \(1/(4z)\) 即得 X13。高斯恒等式可对参数求导后解一阶方程，或直接配方求积。

写 \(F(q,\Delta)\) 为动量 \(P\) 处计数在 \(E\le\sqrt{q^2+\Delta}\) 的密度。先令 \(h=\sqrt{q^2+\Delta}-q>0\)。当 \(\ell<2\) 时上式除以 \(t\)，把一次 \(t\) 交给导数，把 \(t^{\ell-2}\) 写成卷积，再用热变换唯一性得
\[
 F(q,\Delta)=\frac C{\Gamma(2-\ell)}
     \int_0^h(h-u)^{1-\ell}
             \frac{d}{du}\big[(2qu+u^2)^a\big]\,du .               \tag{X15}
\]
在 \(\ell=2\) 时用 \(C\,\frac d{dh}[(2qh+h^2)^a]\)。这些公式在 \(\Delta>0\) 光滑，包含可能的阈值原子。具体可先对 \(q\) 离零的任意紧动量测试使用 Laplace 唯一性，再由正宽处的连续性确定每一个 \(q>0\) 的版本。

将 \(u=h z\) 后在 \(h/q=0\) 附近展开。括号导数是 \(a(2q)^a u^{a-1}[1+(a+1)u/(2q)+O((u/q)^2)]\)。积分的 \(z\) 一次矩比为 \(a/(a+2-\ell)=a/(1+\eta)\)。由 \(h=\frac{\Delta}{2q}(1-\Delta/(4q^2)+O(\Delta^2/q^4))\)，得
\[
 \begin{split}
 F(q,\Delta)&=C' q^{\ell-1}\Delta^\eta
            [1+c\,\Delta/q^2+O(\Delta^2/q^4)],\\
 c&=\frac{(\ell-1)(\ell+2\eta)}{4(1+\eta)},\qquad
                      2c\le\ell-1 .                              \tag{X16}
 \end{split}
\]
余项在 \(\Delta/q^2\) 上为解析展开的尾，允许作一次对数导数。可以直接把 X15 的积分换到 \([0,1]\)，除去前幂后在一个实际正半径的圆盘内由同一可积 Beta 权支配。若 \(\ell=2\)，\(F\) 正比于 \(\sqrt{q^2+\Delta}\,\Delta^\eta\)，同样得到 \(c=1/2\)。

### 3.5　从有限形变传到两个连续动量

取单位向量 \(v,n\in\mathbb R^2\)，令 \(H=I-\epsilon v n^{\mathsf T}\)，\(\epsilon\ge0\) 充分小。记
\[
 \lambda=\det H,\quad \cosh d_H=1+\epsilon^2/(2\lambda),
 \qquad P_*=H^{-\mathsf T}P,\qquad
 E_*=P_*\cdot n+e^{-d_H}(E-P\cdot n).
\]
以下 \(E=\sqrt{q^2+\Delta}\)，\(\Delta>0\)，取 \(\epsilon\) 使 \(\Delta_*=E_*^2-|P_*|^2>0\)。有
\[
 \boxed{\quad F(|P_*|,\Delta_*)\le
                      \lambda^{1-\ell}F(q,\Delta).\quad}          \tag{X17}
\]
先在原有限格基用 [T1 的有限形变](../physical-stress113/README.md) 和 [V2 之前的换基](../physical-cone114/README.md)。将 \(He_2\) 转向正竖轴，写 \(OH=\bigl(\begin{smallmatrix}g&0\\ j&f\end{smallmatrix}\bigr)\)，\(f,g>0,\ gf=\lambda\)。原列长为 \(TX,Ty\)，新第一列减去距 \(jX/(fy)\) 最近的整数 \(n_0\) 倍第二列，余下空间缝至多 \(Tfy/2\)。标记变成 \((m_x-n_0 m_y,m_y)\)，映射双射，平面非零性不变。在撤去余缝以前，T1 给出新能量的下端 \(P_*\cdot n+e^{-d_H}(E_i-P\cdot n)\)，能量均已乘 \(T\)。撤缝的倍率为 \(\exp(O(fy/(gX)))\)，新矩形动量为 \(O P_*+O(y/X)\)，后一个误差在初始动量正紧盒上一致。这里 \(O\) 单独作矩阵时是上面的正交转动。

所以先对 \(T\) 平均，再固定 \(y\) 对 \(X\) 平均，矩形 \((gX,fy)\) 的终点计数要乘 \(g^\ell\)。此时余缝误差消失。最后除以 \(y^\ell\) 送 \(y\to\infty\)，又得到 \(f^\ell\)。从终点读出的入窗计数不超过原端对应的入窗计数。可取原动量在一个离零的小球上，终点取其经 \(O H^{-\mathsf T}\) 的像，在初端与终端分别使用 \(E\) 和随动量变化的 \(E_*\) 为上端。对终端先作内缩开窗，对原端作外扩闭窗，统一取一个正余量覆盖撤缝误差。两次平均与 \(y\) 极限之后再消去余量。X15 在正宽处连续，球面及其像为动量零测集。中间的定 \(y\) 极限不需要在原子处使用闭窗收敛，可以全程以连续内、外逼近传递。终点动量面积因子为 \(\lambda^{-1}\)。将球半径送零，正得 X17。不能在形变前后重新选择平均所用的表。

在 X17 取 \(P=(q,0)\)，\(v=(\sqrt{1-b^2},b),\ n=(\sqrt{1-b^2},-b),\ b^2=3\Delta/q^2\)，并令 \(q\) 充分大。对 \(\epsilon=0+\) 作差商，点号只表示几何量的导数。有
\[
 \dot{\log |P_*|}=1-b^2,\quad
 \dot{\log \lambda}=-(1-2b^2),\qquad
 \dot\Delta_*=-2(E-q\sqrt{1-b^2})^2
               =-8\Delta^2/q^2+O(\Delta^3/q^4).
\]
将 X16 代入 X17 的对数差商，消去两边相同的 \(\ell-1\)，再除以 \(\Delta/q^2\) 送 \(q\to\infty\)，得到
\[
       3(\ell-1)-2c\le8\eta .
\]
由 X16，\(8\eta\ge2(\ell-1)\)。配合 X14 得 \(p=\ell-1-2\eta\le(\ell-1)/2\)。X7 得证。

### 3.6　临界点和确切的零行空窗

反设只剩 \(p=1/2,\ \ell=2,\ \eta=1/4\)。此时 X9 的变换在精确的第二整数 \(k\) 上为
\[
 \int e^{-tE+i s q}\,d\mu_{y,k}(E,q)
          =\frac{t^2}{t^2+s^2}\widehat d_k(\sqrt{t^2+s^2},y).
\]
在这一步 \(q\) 是有符号的第一动量。用 [#109 D19–D22](../../2026-12-14/physical-double109/THRESHOLD.md) 的单动量正测度证明，得到非负测度 \(\omega_k(y)\)，令 \(K=(2\pi k)^2\)，则
\[
 \begin{aligned}
  d\mu_{y,k}(E,q)&=2\,dq\int
  [\mathbf1_{E\ge R_a}\,dE+R_a\delta_{R_a}(dE)]\,d\omega_k(y)(a),
                                  &&R_a=\sqrt{q^2+a},\\
 \widehat d_k(t,y)&=\int g(t,a)\,d\omega_k(y)(a),
                                  &&g(t,a)=8t^{-2}\Phi(t\sqrt a),\\
  \operatorname{supp}\omega_k(y)&\subset[K/y^2,\infty),&
          \omega_0(y)[0,c_*^2/(2y^2))&=0 .                        \tag{X18}
 \end{aligned}
\]
这里 \(\Phi(u)=\int_0^\infty z e^{-z-u^2/(4z)}dz\)。所引证明只用正测度、锥支撑和上述变换。沿能量卷积 \(u\,du\) 后变换依赖洛伦兹二次型，在 \(a=E^2-q^2\) 坐标中乘 \(2E\) 后有形式 \(dr(a)\,dq\)。作两次分布导数并在大 \(q\) 处用正性得 \(r''\ge0\)，积分回来即为首式。第二式见 [L7](../physical-light112/MEASURE.md)。最后分别使用 K42 和 C34 的质量平方下端。有限形状上 \(k=0\) 时，平面标记非零要求 \(m_x\ne0\)，纯第三方向标记已在第一次平均消失。这里用 C35 的能量下端配合第一式在 \(q\) 邻近零处的支撑也足够。

X11 给出模不变函数
\[
 J^\beta(t,y)=B t^2y^{-7/2}+d_\beta(t,y),
 \qquad \tau=\beta+i t/y,\qquad
 J^\beta(rt,ry)=r^{-3/2} J^\beta(t,y).
\]
还要核实 \(\omega_k\) 服从 [V1](../physical-cone114/README.md)。在 X17 的证明中先不送 \(y\to\infty\)，保持 \(k\)。对固定第二动量 \(p_2=2\pi k/y\)，第一动量 \(q>0\) 的小区间在终端长度缩为 \(1/g\) 倍，因转后第一动量是 \((q-jp_2/f)/g\)。X18 在能量上端 \(E\) 内的计数密度为 \(2E\,\omega_k(y)[0,E^2-q^2]\)。记
\[
 F_k(y,\Delta)=\omega_k(y)[0,K/y^2+\Delta],
 \qquad E=\sqrt{q^2+p_2^2+\Delta}.
\]
计入 \(g^\ell=g^2\)，正好得到
\[
                      F_k(fy,\Delta_*)\le\frac{E}{gE_*}F_k(y,\Delta).
\]
上端若碰原子，先给终端少量正余量，原端以稍大余量支付，再从上收紧两端。上半连续性也可直接由齐次性和 X18 得到，具体
\(\omega_k(ry)=r^{1/2}S_{1/r}\omega_k(y)\)，其中 \(S_b\) 将 \(a\) 推到 \(b^2 a\)。故可原样应用 V2–V4 的有限比较，不用在极限谱中保留整数性。于是对 \(A>0\)，沿
\[
 y=A\sqrt u/(u+K)^2,\qquad \Delta=u/y^2
\]
有 \(F_k(y,\Delta)/(y\Delta^{1/4})\) 随 \(u\) 非减。

为说明最后的刚性，给出同轮 [V5、V10](../physical-cone114/README.md) 在这里的核对。由 X10、齐次性，当 \(U\gtrsim r\) 时
\[
       |d_\beta(U,r)|\le C r^{-3/2}e^{-c U/r}.
\]
把时间与 \(y\) 的平面换到最短空间长度 \(r\)，\(U=ty/r\)，得到 \(|J^\beta(t,y)|\le C(ty)^2r^{-11/2}\)。对固定 \(t\) 且 \(y\to\infty\)，用 §3.2 的短弧长度上端，\(r\ge H\) 部分的角均值除以 \(y\) 后至多 \(C_t H^{-7/2}\)。各最简中心 \(a/d\) 上写 \(\beta=a/d+v/y\)，把该原始列转为空间。由 X11 得
\[
 y^{-2}J^{a/d+v/y}(t,y)
       \longrightarrow B\,t^2 d^{-11/2}(t^2+v^2)^{-11/4}.
\]
故逐一取 Fourier 系数并除以 \(y\)，极限与模型
\[
 \mathcal E(t,y,\beta)=B(ty)^{-3/4}
        \left[(\Im\tau)^{11/4}
          +\sum_{\substack{d\ge1,\,b\in\mathbb Z\\\gcd(d,b)=1}}
                    \frac{(\Im\tau)^{11/4}}{|d\tau-b|^{11/2}}\right]
\]
相同。模型系数按 V10 §4.2 的高斯反演为
\[
 \widehat{\mathcal E}_k(t,y)
 =\mathbf1_{k=0} B t^2 y^{-7/2}
   +y C_k\int g(t,K/y^2+v)\,d(v^{1/4}),
 \quad
 C_k=\frac{4\pi B}{21\pi^{3/2}}
          \frac{\sigma_{-9/2}(k)}{\zeta(11/2)}>0 .
\]
零整数处取 \(\sigma_{-9/2}(0)=\zeta(9/2)\)。对正时间核 \(g\) 使用 V5 §2.3 的唯一性，半时间控制尾，得到每个 \(\Delta>0\) 上
\[
       \lim_{y\to\infty}F_k(y,\Delta)/y=C_k\Delta^{1/4}.
\]
在 V1 的比值中利用齐次性，\(F_k(y,\Delta)/(y\Delta^{1/4})=F_k(1,u)/u^{1/4}\)。它随 \(u\) 非减，上端为 \(C_k\)，所以模型逐个 Fourier 系数都不小于实表。两表之差 \(D=\mathcal E-J\) 模不变。固定面积 \(ty\) 和 \(v=t/y\le1\)，
\[
 |D(\beta+i v)|\le D(iv)=D(i/v)\lesssim (ty)^{-3/4}v^{7/4}.
\]
在 \(i/v\) 处只保留实表首项，模型余项用每个分母的最大项加积分估计。模群底行取 \((n,1)\) 使任意给定点的新虚部趋零，即得 \(D=0\)。其零 Fourier 系数去掉首项后正比于 \(y t^{-5/2}\)，违反 X10 或 X18 的零行空窗。矛盾。至此 \(p<1/2\)，取 \(0<\delta<1/2-p\) 即得 X6。

## 4　下端若触零，低能根必须同时满足的限制

在一张表上固定 \(Z\)，先用层移使 \(1\le Z\le2\)。令
\[
 m_G(Z)=\inf_{\substack{X,Y>0\\\mathbf m_i\ne0}} E_i(X,Y,Z).
\]
由 C35，若 \(m_G(Z)=0\)，则趋零必须沿 \(X,Y\) **同时**趋于无穷的列。以下的 \(p\) 是 §3 的上增长幂，已经证明 \(0\le p<1/2\)。

### 4.1　任意一次高下端都要付出计数

若 \(m_G(Z)=0\)，对每个固定 \(0<\theta<1\)，存在 \(c_\theta>0\) 对所有 \(T>0,\ 1/2\le\lambda<1\) 成立
\[
 \boxed{\qquad H_\lambda(T)\ge c_\theta(1-\lambda)^4
                              e^{\theta b(T)} .\qquad}            \tag{X19}
\]
证明只用 X3–X4 和 K7。固定 \(q>1,\ 1/q<\rho<1,\ \rho\ge1/2\)。在 X3 取终点 \(qT,qT\)，再把热时间从 \(T\) 延至 \(\rho qT\)。迭代 \(n\ge1\) 次，第一次的起始比例用 \(\lambda\)，其余用 \(\rho\)。于是
\[
 \frac{H_\rho(q^nT)}{H_\lambda(T)}
 \le \frac{(2^{19}q^4)^n}{(1-\lambda)^4(1-\rho)^{4(n-1)}}
        \exp\!\left[-(\rho-1/q)\sum_{j=1}^n b(q^jT)\right].        \tag{X20}
\]
按 K7 逐轴伸长，\(b(q^jT)\ge q^{-j}b(T)\)。故指数中 \(b(T)\) 的系数至少为 \((\rho-1/q)(1-q^{-n})/(q-1)\)。先取 \(q\) 使 \(1/q>\theta\)，再取充分接近一的 \(\rho\) 及充分大的**固定** \(n\)，即可使该量大于 \(\theta\)。末端按 X4 有 \(H_\rho(q^nT)>2^{-256}(1-\rho)^{32}\)，这就得到 X19，常数独立于表。这里先按 \(\theta\) 选择有限串，未把 \(n\) 与 \(T\) 同时取限。

对任意 \(A>p,\ \epsilon>0\)，仍在 \(m_G(Z)=0\) 时，有
\[
 \boxed{\begin{gathered}
 c_{A,\epsilon}\exp((2-\epsilon)b(T))\le
 \#\{i:\mathbf m_i\ne0,\ T E_i(T,T,Z)\le A\log T\}
                \lesssim_{A,\epsilon} T^{p+\epsilon},
                       \qquad T\gg_{A,\epsilon}1,\\
 \limsup_{T\to\infty}\frac{b(T)}{\log T}
             \le p/2<1/4 .
 \end{gathered}}                                                  \tag{X21}
\]
具体取 \(\lambda,\theta\) 充分接近一，\(\lambda+\theta>2-\epsilon\)，再取小的固定 \(\tau>0\) 使 \((\lambda-\tau)A>p\)。§3 的定义和 X3 给出每个固定 \(\tau,\epsilon'>0\) 的 \(H_\tau(T)=O_{\tau,\epsilon'}(T^{p+\epsilon'})\)。超过 \(A\log T\) 的 \(H_\lambda\) 尾至多为 \(T^{-(\lambda-\tau)A}H_\tau(T)=o(1)\)。X19 仍留下固定正比例，每个单位副本至多贡献 \(e^{-\lambda b(T)}\)。反向计数用 \(T^{\tau A}H_\tau(T)\) 并可另取任意小的 \(\tau,\epsilon'\)。最后取对数再送 \(\epsilon\downarrow0\)。对于这些能窗，\(T\) 充分大时第三整数一定为零。

在热时间恰为 \(T\) 处还有
\[
            H_1(T)\gtrsim_\epsilon (1+\log T)^{-2-\epsilon}
                    \qquad(T\ge1,\ \epsilon>0).                   \tag{X22}
\]
取 \(\lambda=1-1/[4(1+\log T)]\) 及 \(a=2(1-\lambda)\)。由 Hölder 不等式，\(H_\lambda\le H_{1/2}^a H_1^{1-a}\)。因 \(H_1\ge e^{-b}\)、X21 及 X6，右侧至多为 \(C H_1\)。有界 \(T\) 段直接用 X19 和该段热和上端。于是
\[
 H_1(T)\ge\max(e^{-b(T)},c_\theta'(1+\log T)^{-4} e^{\theta b(T)}).
\]
取两项几何加权消去 \(b(T)\)，再选 \(\theta\) 使 \(4/(1+\theta)<2+\epsilon\) 即可。

### 4.2　长程平均和一个定量的紧性归约

在 \(m_G(Z)=0\) 时，X20 给任意 \(q>1\)、\(1/q<\rho<1,\ \rho\ge1/2\) 及固定 \(T>0\) 的
\[
 \limsup_{n\to\infty}\frac1n\sum_{j=1}^n b(q^jT)
       \le \frac{\log(2^{19}q^4(1-\rho)^{-4})}{\rho-1/q}.
\]
特别沿每条这样的几何序列，\(b\) 必反复回到有界段。下面给出一个更小的绝对常数。固定 \(s=121/100,\ t=T/s\)，在 X1 第一行取 \(X=4T\)。以 \(a=\sqrt s=11/10\) 作 C16 的步长。比值 \(R_j=8s^{1-j}\) 从 \(j=0\) 至 \(10\) 均不小于 \(s\)，末比 \(1\le R_{11}<s\)。前十一项 C17 各由 \(2M(t;T)\) 支付，因为热时间和空间边从 \(t,T\) 同时伸长 \(a^j\)。余下的同面积差直接用 C17 和 K7，转出的时间 \(z\ge t\)，空间 \(L\) 满足 \(zL\ge tT\) 且 \(L/z\le s\)，故仍由 \(2M(t;T)\) 支付。连同 \(M(X;t)\le M(t;T)\)，得到
\[
 \frac{M(t;4T)}{M(t;T)}
  \le 4+\frac{2}{s(s-a)}\sum_{j=0}^{10}R_j(R_j-a)<3600 .
\]
此式省略的旁观边任意，空行时用未除写法。以同一热时间在两条边各用一次，延热时间到 \(4t\)，于是
\[
 \boxed{\quad
 \limsup_{n\to\infty}\frac1n\sum_{j=1}^n b(4^jT)
             \le \frac{8s}{3}\log3600<27 .
 \quad}                                                          \tag{X23}
\]
这次在 X4 只取固定的 \(\rho=1/s\)。X23 与 X21 分别限制大值出现的次数和单次峰高，均未证明这些限制互相矛盾。

**整族的归约。** 在 C34–C35 的量词下，若所求 \(E_i(X,Y,Z)\ge c/Z\) 对全族失败，经层移及提取可得到**一张固定的表** \(G_0\)、一个 \(Z_0\in[1,2]\)，使 \(m_{G_0}(Z_0)=0\)。确实取表和 \(Z\) 的反例列，令 \(Z\to Z_0\) 并在原层列上对角提取共同聚点。对每个固定 \(T\) 及 \(\rho>0\)，\(H_\rho(T)\) 在该提取中收敛。固定形状先用三轴的有理等距角平均去掉全零标记。分母 \(q\) 漏掉的非零标记满足某个整数绝对值至少为 \(q\)，故由 K42 和半时间上端，误差统一指数小。\(Z\) 的变化可用 K7 夹逼。若 \(m_{G_0}(Z_0)>0\)，则由 X6 和半时间估计 \(H_{1/2}(T)\to0\)，先固定足够大的 \(T\ge2\) 严格通过 X4。反例列最终也通过同一阈值，补上 C35 得共同正下端，矛盾。于是可以在固定表上使用 X19–X23，不必先在反例列上控制任意漂移形状的物理层收敛率。

## 5　不先送任何长轴到无穷，逐一读出两个整数

取 \(p<p_0<1/2\)。在 C34–C35 的整族条件下，任意 \(X,Y\ge t\ge Z>0\)，任意 \((m,k)\ne(0,0)\)，有
\[
 \boxed{\quad
    \sum_{i:(m_{ix},m_{iy})=(m,k)}e^{-t E_i(X,Y,Z)}
                 \lesssim \frac{XY}{t^2}\left(\frac tZ\right)^{p_0}.
 \quad}                                                          \tag{X24}
\]
这里第三整数自由。X3、X6 直接给出的全和上端里 \(XY/t^2\) 要平方。X24 借两个角的平均去掉一次这个因子。以下也允许固定常数倍率的边长余量，常数随之改变。

### 5.1　比较到同体积的普通形状

省略 \(Z\)。将另三根边记作 \(a,b,c\)，其积为 \(V\)，最短边为 \(L\ge c_0 Z\)，\(c_0>0\) 固定。由 X3、X6 和二进层移，当热时间与两根空间边均不短于 \(L\) 时，
\[
        M(a;b,c)\lesssim Z^{-p_0} V^2 L^{p_0-6}.
\]
确实可把时间缩为 \(L\)，对 \(M(L;b,c)\) 用 X3，再用 \(bc\le V/L\)。固定倍率内更小的热时间同样可以使用，\(L/Z\) 在正紧段时用紧形状界。进一步有
\[
  0\le G(a;b,c)-G(V^{1/3};V^{1/3},V^{1/3})
                           \lesssim Z^{-p_0} V^2 L^{p_0-6}.       \tag{X25}
\]
按长短排序，在最短和最长的一对中把一边调到 \(V^{1/3}\)，另一边由乘积定出。新两边仍在旧两边之间，按 (67) 值不增。这一步的差至多是旧两边的同面积方形差，用 C17 和上面的热估计支付。再把余下两边调到相等即可。任一步都没有产生更短的边。

### 5.2　嵌套两次最短向量

设 \(X\ge Y\)，写 \(A=tX,\ V=AY\)，用与两角无关的参考值
\[
        G_\circ=G(\sqrt A;\sqrt A,Y).
\]
只需证
\[
 \int_0^1\int_0^1\big|G^{\alpha,\beta}(t;X,Y)-G_\circ\big|
               \,d\beta\,d\alpha
                \lesssim Z^{-p_0} V t^{p_0-3}.                   \tag{X26}
\]
当 \(X<2t\) 用 X25 和普通热权即可。其余取时间与 \(X\) 平面的最短原始周期 \(r\)，余高 \(U=A/r\)。在 §3.2 记号下 \(t\le r\lesssim\sqrt A,\ U\gtrsim r\)，且任意 \(R>0\) 的 \(|\{\alpha:r\le R\}|\lesssim R^2/A\)。最短列是 \(d(t,\alpha X)-a(0,X)\)，可取 \(d>0\)，因 \(X\ge2t\) 时原来的第一列约去整圈后严格短于 \(X\)。用 K49 在这个平面转轴。现在热时间为 \(U\)，空间平面为两列
\[
                      (r,d\beta Y),\qquad(0,Y).
\]
仍可有时间缝。若有最短周期并列，按只依赖 \(\alpha\) 的固定次序取一条即可。

**在 \(r\ge Y\) 上。** 与 §3.2 相同，先把沿 \(Y\) 的倾斜位移约到半圈内，T1 与 K49 去掉时间缝、空间缝及无缝方形差的总费用至多为
\[
 C\, (U/Y)^2(Y/Z)^{p_0}e^{-c r/Y}.
\]
事实上三笔热权的时间均至少为 \(c' r\)，空间的另一边为 \(Y\)，用 C35 支付指数，再用时间为 \(c'' Y\) 的 X3、X6。对 \(r/Y\) 分二进段，用角集长度界并求和，得贡献至多
\[
          C (A/Y^2)(Y/Z)^{p_0}\le C Z^{-p_0} V t^{p_0-3}.
\]

**在 \(r<Y\) 上。** 记新空间平面的最短向量长为 \(h\)，余高为 \(b=rY/h\)。则 \(h\ge r,\ b\gtrsim h\)。固定 \(\alpha\)，因 \(d\beta\bmod1\) 仍为均匀角，
\[
              |\{\beta:h\le H\}|\lesssim H^2/(rY)
                          \quad(H>0).
\]
沿最短向量补基，把另一列的平行分量约至 \(h/2\) 以内。在这个基里，T1 把去掉时间缝的费用上控为 \(2M(c U;h,b)\)，去掉空间缝再付 \(2M(b;U,h)\)。空间的旋转和整换基对平面非零标记按 [T1 §4](../physical-stress113/README.md) 只会重排。普通值也由 K49 保持。故 X25 给
\[
 \big|G^{\alpha,\beta}(t;X,Y)-G_\circ\big|
 \lesssim Z^{-p_0} V^2
          \big[h^{p_0-6}+U^{p_0-6}
                       +\min(\sqrt A,Y)^{p_0-6}\big].
\]
各次换基可先在有理缝上作，使用空间平面的连续标记和 T1，或用稠密有理格基逼近。最短向量长连续，角集长度估计不依赖分母。

第一项先在 \(H=2^j r\) 分段对 \(\beta\) 求和，得到 \(C r^{p_0-5}/Y\)，再在 \(R=2^j t\) 分段对 \(\alpha\) 求和，得到 \(C t^{p_0-3}/V\)。第二项用 \(U\gtrsim\sqrt A\) 和 \(Y\le X,\ p_0<2\) 即得
\[
                  V A^{(p_0-6)/2}\le t^{p_0-3}.
\]
第三项若 \(Y\ge\sqrt A\) 同理，若 \(Y<\sqrt A\) 则乘上 \(r<Y\) 的角集长度 \(O(Y^2/A)\)，用 \(Y^{p_0-3}\le t^{p_0-3}\)。这证明 X26。取任一非零联合 Fourier 系数，参考值消失，得到 X24。

## 6　任意方向的有限盒质量平方窗

现在允许 \(X,Y,Z>0\) 任取，平面标记 \((m,k)\ne(0,0)\)。定义
\[
 \begin{gathered}
 P=2\pi(m/X,k/Y)^{\mathsf T},\qquad Q=|P|,\quad
 g=\gcd(|m|,|k|),\\
 L=\sqrt{(kX/g)^2+(mY/g)^2},\qquad
 N_{m,k}(\Delta)=\#\{i:(m_{ix},m_{iy})=(m,k),\
                                  E_i^2-Q^2\le\Delta\}.
 \end{gathered}
\]
这里扣去了两个动量的平方。存在只依赖运行的 \(\epsilon_0,c>0\)，使
\[
 \boxed{\begin{aligned}
                E_i^2-Q^2&\ge c^2/\max(Z,L)^2,\\
              N_{m,k}(\Delta)&\lesssim XY Z^{-p_0}(Q+\sqrt\Delta)
                                      \Delta^{(1-p_0)/2}
                    &&(0<\Delta\le\epsilon_0/Z^2).
 \end{aligned}}                                                  \tag{X27}
\]
特别 \((1-p_0)/2>1/4\)。常数不依赖方向及三个整数。对 \(k=0\) 第一式给出与 C34 相同类型的下端。这次没有在 \(Q\to\infty\) 时固定一个原始方向，也没有预先把任一空间边送到无穷。

取 \(t=1/\sqrt\Delta,\ r=\max(1,tQ),\ e=P/Q\)。直接对空间格基施加 \(H=I+(r-1)ee^{\mathsf T}\)。[T1 有限形变](../physical-stress113/README.md) 的距离为 \(\log r\)，新动量为 \(P/r\)。同序号对应根满足
\[
       E_i'\le Q/r+r(E_i-Q)\le \frac{3}{2t}.
\]
若 \(r>1\)，用 \(E_i-Q\le\Delta/(2Q)\)。若 \(r=1\)，直接用 \(E_i\le\sqrt2/t\)。新格基面积为 \(rXY\)。用其最短整周期 \(h\) 补基，记 \(b=rXY/h\)，则 \(b\ge\sqrt3 h/2\)。撤去至多 \(h/2\) 的余缝，T1 给出无缝形状 \(h,b,Z\) 上的对应能量至多 \(C_0/t\)，例如可取 \(C_0=4\)。整换基后所有这些根仍共用一对确定的非零平面整数，且一一对应，第三整数不变。

由 C35，此形状第二长边至多为 \(\max(h,Z)\)，故有根时必有
\[
              C_0/t\ge c_*/\max(h,Z).
\]
原来的整周期 \((-kX/g,mY/g)\) 与 \(P\) 正交，伸长 \(H\) 保持它不变，故 \(h\le L\)。对任一正的开大窗均可使用，缩回端点即得 X27 第一式，含排除 \(E_i=Q\)。选 \(\epsilon_0\) 充分小，当 \(t\ge Z/\sqrt{\epsilon_0}\) 时，有根便迫使 \(h,b\ge c_1t\) 且 \(c_1t\ge Z\)，其中 \(0<c_1<1\) 固定。以热时间 \(c_1 t\) 用 X24，入窗各根贡献至少 \(e^{-c_1 C_0}\)，得
\[
 N_{m,k}(\Delta)\lesssim rXY\,t^{p_0-2} Z^{-p_0}.
\]
用 \(r\le1+tQ\) 即得次式。固定 \(X,Y,Z\) 时，可把 X27 用于 \(m,k\) 和窗宽同时变化的整数计数。若随后再取单长轴极限，按 [LA1](../physical-lightaudit112/README.md) 除去 \(4\pi X\sqrt{Q^2+\Delta}\)，也可读回 [C44](../physical-cusp114/README.md) 同类型的 \(Y\Delta^{(1-p_0)/2}\) 上端。

## 7　若无统一下端，一整段移动纵整数都必须有低能根

用 X19 的反面条件 \(m_G(Z)=0\)，仍以 \(1\le Z\le2\) 为单位，允许 \(X\ge Y\to\infty\)。记
\[
 N=X/Y,\quad L=1+\log N+p_0\log Y,\qquad
 E_m(X,Y,Z)=\inf_{i:m_{ix}=m} E_i(X,Y,Z).
\]
其余两整数自由。给定任意 \(p<p_0<1/2,\ 0<\varepsilon<1\)，有 \(c,C,Y_0>0\)，只依赖所给参数和运行，使
\[
 \boxed{\begin{aligned}
      &Y\ge Y_0,\qquad N\ge C L^2,\qquad 1\le |m|\le cN/L\\
      &\hspace{12mm}\Longrightarrow\quad
        Y E_m(X,Y,Z)\le (1+\varepsilon)L
                             -(1-\varepsilon)b(Y)+C.
 \end{aligned}}                                                  \tag{X28}
\]
例如 \(X/Y=D(1+\log Y)^2\) 取固定充分大的 \(D\)，便有一整段长度至少 \(c_D\log Y\) 的非零纵整数，每行至少一根，且
\[
          Y E_m(X,Y,Z)+(1-\varepsilon)b(Y)
                 \le (1+\varepsilon)p_0\log Y+O(\log\log Y).
\]
在 \(X/Y=Y^\alpha,\ \alpha>0\) 固定时，整数段长至少 \(c_\alpha Y^\alpha/\log Y\)。这是有限形状的必要条件。它不把 [B24](../physical-boundary114/SHELL.md) 中先固定 \(Y,Z\) 的极限断言直接用于增长的 \(Y\)。

### 7.1　任意较长盒的纵非零热和

记 \(P(t;U)=\sum_{m_{ix}\ne0}e^{-tE_i(U,Y,Z)}\)。给定固定 \(0<\tau<1/2<\rho<1,\ 0<\theta<1\)，对 \(U\ge2Y\) 和 \(Y\) 充分大有
\[
 \begin{aligned}
 P(\rho Y;U)&\gtrsim (U/Y)e^{\theta b(Y)},\\
 P(\tau Y;U)&\lesssim (U/Y)^2Y^{p_0}.                              \tag{X29}
 \end{aligned}
\]
第二行用 X3、X6。为证首行，X19 与方盒对称性给 \(P(\rho Y;Y)\gtrsim e^{\theta b(Y)}\)。确实纯第三方向标记的热权由 K42 和半时间上端一致指数小。再在 (67) 取空间 \(\rho Y\)，倍率 \(r=1/\rho\)，时间先取 \(2Y\)。按 X2，保留非零纵整数的每条弦时
\[
 w=\rho Y E_i(Y,Y,Z)\ge 2\pi\rho,\qquad
 B=Y E_i(\rho Y,Y,Z),\quad B-w\ge2\pi(\rho^{-1}-\rho)
\]
由 [K52](../physical-cone110/EXCESS.md) 成立。故 \(f(w)-f(B)\ge c_\rho e^{-w}\)，因为 \(-f'(u)=2e^{-u}(1-e^{-u})\)。按 (67) 左边的差除以时间后非减，时间从 \(2Y\) 伸至 \(U\) 至少得到 \(U/(2Y)\) 倍的原差。它不超过同面积差 \(\mathcal D(\rho Y,U)\)，再用 C17 的 \(2P(\rho Y;U)\) 即可。

由正热和的 Hölder 不等式，当 \(s\ge1\) 落在任一固定紧段且 \(U\asymp X,\ U\ge2Y\) 时，X29 给
\[
 P(sY;U)\gtrsim N\exp\!\left[
      -\frac{s-\rho}{\rho-\tau}L
       +\frac{(s-\tau)\theta}{\rho-\tau} b(Y)\right].              \tag{X30}
\]
常数可依赖所给紧段和 \(U/X\) 的固定上下界。这里较冷时间的**下端**用到了较热时间的上端。

### 7.2　原始绕向中第一项压过其他分母

选稍后固定的 \(B_0>1\)，取 \(t=B_0Y,\ A=tX\)。对 \(r\le\sqrt A\) 令 \(\Phi_A(r)=\mathcal D(r,A/r)\)，其余取零。对 \(m\ne0\)，写 \(K_m(t;X)=\sum_{m_{ix}=m}e^{-tE_i(X,Y,Z)}\)。按 [B16–B17](../physical-boundary114/PRIMITIVE.md) 的有限换基，在 \(N\ge 2B_0\) 时
\[
 K_m(t;X)=\frac1X\int_{\mathbb R}
       \cos(2\pi m w/X)\sum_{d\ge1}c_d(m)\Phi_A(dR)\,dw
       +O\!\big(Y^{p_0} N^2 e^{-c\sqrt N}\big),
 \quad R=\sqrt{t^2+w^2}.                                         \tag{X31}
\]
这里 \(c_d(m)\) 是 Ramanujan 和，\(|c_d(m)|\le d\)。为核对 \(Y\) 的一致性，换基后最短边 \(r\) 至少为 \(t\)，余高 \(U=A/r\gtrsim\sqrt A\)。时间缝费用不超过 \(2P(U;r)\)。用 C35 支付 \(e^{-c U/Y}\)，再以 X3、X6 于热时间 \(Y/2\) 支付 \(C (r/Y)^2Y^{p_0}\)。在 \(r>\sqrt A\) 时，C17 以同一方式支付未截的方形差。原始方向按整体符号取一次，因面积约束，长度严格小于 \(\sqrt A\) 的方向至多一条。按各分母展平角，取 \(w=X(\alpha-a/d)\)，热核余弦相位就与 \(d\) 无关。所有这些误差在角积分之前已一致。未使用 \(\gamma(Y,Z)\) 对 \(Y\) 的一致渐近。

当 \(d\ge2,\ dR\le\sqrt A\)，置 \(U=A/(dR)\)。在 (67) 以热时间 \(dU\)、空间 \(R\)、倍率 \(U/R\) 作 X2 的比较，保留第一整数非零的弦，得
\[
 \Phi_A(R)\ge (d-1)P(R;U)-d P(U;R).
\]
因为此时端点函数是 \(d e^{-w}-e^{-dw}\)。另一方面 C17 和 C35 给
\[
 0\le\Phi_A(dR)\le2P(dR;U)
          \le 2e^{-c_*(d-1)R/Y}P(R;U).
\]
取 \(B_0\) 充分大，使 \(\sum_{d\ge2}2d\,e^{-c_*(d-1)B_0}/(d-1)<1/2\)。上面余下的 \(P(U;R)\) 在 \(U\ge\sqrt A\) 上用 X3、X6、C35 支付，至多 \(C Y^{p_0}N e^{-c\sqrt N}\)。因 \(d\lesssim\sqrt N\)，得
\[
 \sum_{d\ge1}c_d(m)\Phi_A(dR)
 \ge \tfrac12\Phi_A(R)-C Y^{p_0}N^3 e^{-c\sqrt N}
                              \qquad(R\le\sqrt A).                \tag{X32}
\]
此外用 C17 及 C35 在 \(dR\) 的半时间以后付指数，有
\[
 \sum_{d\ge1}|c_d(m)|\Phi_A(dR)
         \le C Y^{p_0}N^2 e^{-c R/Y}.
\]
这里使用 \(U\ge dR\ge Y\)，在固定热时间 \(Y/2\) 计 \(P(Y/2;U)\) 即够。

### 7.3　选角宽和回到能量

固定 \(0<\eta<1\)，在 \(|w|\le\eta Y\) 用 X1 第一行的纵非零版本和 X30，取 \(U=A/(2R)\asymp X\)。设
\[
        a=\frac{\sqrt{B_0^2+\eta^2}-\rho}{\rho-\tau},\qquad
        b_*=\frac{(B_0-\tau)\theta}{\rho-\tau}.
\]
有 \(\Phi_A(R)\gtrsim N e^{-aL+b_* b(Y)}\)，因为反向项 \(2P(U;R)\) 在这里指数小。取 \(D\) 充分大，在 \(|w|\ge D L Y\) 的积分用 X32 后的绝对上端，除以 \(X\) 后至多 \(C Y^{p_0}N e^{-c D L}\)，可小于任一预定小常数乘 \(e^{-aL}\)（\(Y\) 充分大）。在 \(|w|\le D L Y,\ |m|\le N/(6DL)\) 时余弦不小于 \(1/2\)。由 X31–X32，先选 \(C\) 充分大使 \(N\ge C L^2\) 上所有 \(Y^{p_0}N^3 e^{-c\sqrt N}\) 的代价都为 \(o(e^{-aL})\)，再只留 \(|w|\le\eta Y\) 的主项，得到
\[
              K_m(B_0Y;X)\gtrsim e^{-aL+b_* b(Y)} .
\]
反向由 X24 在时间 \(\tau Y/2\) 的上端及 K42 对第二整数的指数尾，\(K_m(\tau Y;X)\lesssim NY^{p_0}\)。最后
\[
   Y E_m\le \frac{(1+a)L-b_* b(Y)+O(1)}{B_0-\tau}.
\]
其中 \((1+a)/(B_0-\tau)\) 随 \(\eta,\tau\downarrow0,\ \rho\uparrow1\) 趋于一，\(b_* /(B_0-\tau)=\theta/(\rho-\tau)\)。先按 \(\varepsilon\) 固定这些数及 \(\theta\)，再选角宽、长宽比下端和 \(Y_0\)，即得 X28。此处一律先有共同的 C35 常数，才固定 \(B_0\)。

## 8　把所有漂移形状和整数归约到一个固定标记的第一根

记 \(E^{[1]}_{m,k,0}(Y)\) 为空间 \((Y,Y,Z)\) 上精确联合标记 \((m,k,0)\) 的**第一根**能量，空行仍取 \(+\infty\)。取 \(1\le Z\le2\)，定义
\[
       W(Y)=Y E^{[1]}_{1,0,0}(Y),\qquad
       A(Y)=H_{1/2}(Y),\qquad
       D(Y)=1+\log_+\big(A(Y/4)/A(Y)\big).
\]
此处 \(A(Y)\) 是单个方盒热和，与原迹二次系数 \(A_G\) 分开。若 \(m_G(Z)=0\)，则对所有充分大的 \(Y\) 成立
\[
 \boxed{\quad
 W(Y)\lesssim D(Y)^5\lesssim(1+\log Y)^5,\qquad
 \limsup_{n\to\infty}\frac1n\sum_{j=1}^n W(4^jY)^{1/5}
                         \le C .\quad}                            \tag{X33}
\]
第一式和平均上端的常数可对运行统一。特别有以下**等价判据**
\[
 \boxed{\begin{aligned}
    m_G(Z)=0
    &\ \Longleftrightarrow\ \lim_{Y\to\infty}E^{[1]}_{1,0,0}(Y)=0\\
    &\ \Longleftrightarrow\ \liminf_{Y\to\infty}
                                Y E^{[1]}_{1,0,0}(Y)<\infty .
 \end{aligned}}                                                  \tag{X34}
\]
反向只用下确界定义。由 K7 改变 \(Z\) 于固定正紧段只有固定倍率代价，故可只检验 \(Z=1\)。结合 §4.2，只要在整族**每一张固定表**上证明 \(Y E^{[1]}_{1,0,0}(Y)\to\infty\)，便得到全族 \(c/Z\) 下端，发散速度无需对表统一。甚至每张表只要在自己的某条 \(4^jY_0\) 上证明该量趋于无穷即可。X33 给出了正比例次数的回返。尚未排除这一固定标记随两边同时伸长而保留有界尺度能量的情形。

### 8.1　用相邻两尺度代替全局幂上端

在 X28 的证明中取 \(m=1,\ \rho=1/2,\ \tau=1/4\)。X29 第一步直接保留 \(A(Y)\)，无需 X19 的指数加强。由 X4，\(A(Y)\) 有绝对正下端，第三标记非零的部分在大 \(Y\) 时至多占一半。写 \(R_Y=\max(1,A(Y/4)/A(Y))\)。对 \(U\ge Y\)，有
\[
         M(Y/4;U,Y)\lesssim(U/Y)^2 R_Y A(Y)
\]
由 X3 以 \(Y/4\) 为起始边长即得。这一上端同时覆盖 X31–X32 的所有误差，那里支付短时热权时空间边均不短于 \(Y\)，必要时用转出的 \(Y\) 与 \(U\) 或 \(R\)。因此 §7 的比较可在每个给定 \(Y\) 上把所有热和、同面积差同除以 \(A(Y)\)，把上端中的 \(Y^{p_0}\) 一律换成 \(R_Y\)。没有改动 C35 的指数常数。更具体地，设 \(L'=1+\log N+\log R_Y\)。在 \(U\asymp X\) 上 X30 的替代下端为
\[
       P(sY;U)/A(Y)\gtrsim N e^{-4(s-1/2)L'} .
\]
X31–X32 的归一误差至多 \(C R_Y N^3 e^{-c\sqrt N}\)，绝对尾积分除以 \(X\) 后至多 \(C R_Y N e^{-c D L'}\)。故只要 \(N\ge C_1(L')^2\)，就有
\[
       K_1(B_0Y;NY)\gtrsim A(Y)e^{-C_2 L'},\qquad
       K_1(Y/4;NY)\lesssim N^2 R_Y A(Y).
\]
确实 \(N/(6DL')\ge1\) 可由放大 \(C_1\) 保证。此处 \(N\) 是实长宽比，不需取整。取 \(N=C_3 D(Y)^2\)，固定充分大的 \(C_3\)，则 \(L'=D(Y)+\log C_3+2\log D(Y)\)，故 \(N\ge C_1(L')^2\)，且 \(L'\lesssim D(Y)\)。

由较热时间上端截去 \(YE>C_4D(Y)\) 的尾，取 \(C_4\) 足够大，较冷时间热和仍保留至少一半。因此在矩形 \((NY,Y,Z)\) 上至少有一根满足
\[
            m_x=1,\qquad YE\le C_4 D(Y),\qquad |m_y|\le C_4D(Y).
\]
由 K7 及 X1，\(A(Y)\le M(1/2;1,Y)\lesssim Y^2\)。配合 \(A(Y)\gtrsim1\) 有 \(D(Y)=O(1+\log Y)\)，所以 \(m_z=0\) 于充分大的 \(Y\)，这一步使用 K42。事实上保留重数时上述短窗至少有 \(c A(Y)e^{-C_5 D(Y)}\) 根。

### 8.2　整圈剪切抹去第二整数

选上段的一根，记 \(k=m_y\)。先按 K7 把 \(NY\) 缩回 \(Y\)，能量至多乘 \(N\)。再把方盒平面列 \((Y,0),(0,Y)\) 改为 \((Y,0),(kY,Y)\)，**在变形基中**保持 \((1,k)\)。T1 相加后能量倍率至多
\[
       \exp(2\operatorname{arsinh}(|k|/2))\le 2+k^2.
\]
新基为原方盒的整数换基，第二列减去 \(k\) 倍第一列后标记变成 \((1,0)\)，第三整数未变。因此
\[
                W(Y)\le C_4D(Y)N(2+k^2)\lesssim D(Y)^5 .
\]
若需保留重数，先在 \(O(D(Y))\) 个第二整数中选根数最多的一行，再作同一剪切，得到方盒上标记 \((1,0,0)\) 在 \(YE\le C D(Y)^5\) 内至少有 \(c A(Y)e^{-C'D(Y)}\) 根。选的是最低能量上端，不需要把不同 \(Y\) 的原始本征向量逐一辨认。

最后由 X3 及热时间单调性有
\[
             A(4Y)\le M(Y;4Y,4Y)\le2^{31}A(Y).
\]
故 \(D(Y)\le1+31\log2+\log A(Y/4)-\log A(Y)\)。沿 \(4^jY\) 相加，最后一项由 X4 的正下端支付，除以 \(n\) 即得 X33。

更具体地，任给 \(Y_0>0\)，令 \(Y_j=4^jY_0\)。至少有下密度 \(1/2\) 的正整数 \(j\) 满足 \(D(Y_j)\le 2(1+31\log2)\)。于是有只依赖运行的 \(c_2,C_6>0\)，在这些充分大的 \(j\) 上
\[
 \#\{i:\mathbf m_i=(1,0,0),\ Y_j E_i(Y_j,Y_j,Z)\le C_6\}
              \ge c_2 A(Y_j)\gtrsim 1 .
\]
所以同一固定联合标记的热和
\(\sum_{\mathbf m_i=(1,0,0)} e^{-Y_jE_i(Y_j,Y_j,Z)}\)
若沿整条几何序列趋零，就足以否定 \(m_G(Z)=0\)。要从原物理层作充分检验，可先固定 \(Y_j\)、\(Z=1\)，对相同首能归零的该联合标记热和取层号上极限，随后才送 \(j\to\infty\)。若所得上极限趋零，所有聚点都通过。确实对固定 \(j\) 用有限角投影逼近和非零标记的热窗收敛，首能校正因子因 \(a_n(S)\to0\) 趋于一。没有将形状与层号同步放大。

### 8.3　其余固定标记

若再用 [#103 相位倍乘 (1)](../../2026-12-14/physical-rigid103/POWER.md)，对每个 \((m,k)\ne(0,0)\) 有
\[
          E^{[1]}_{m,k,0}(Y)\le C(m^2+k^2) E^{[1]}_{1,0,0}(Y).
                                                                    \tag{X35}
\]
事实上先考虑原始整数对 \(v\)，以 \(v^{\mathsf T}\) 为首行补一个行列式一的整数矩阵 \(U\)，第二行可沿首行约到长度 \(O(|v|)\)。把原方盒用 \(U\) 换基，旧标记 \((1,0)\) 即成新基中的 \(v\)。再用实形变将平面改回原方盒，保持 \(v\)。矩阵 \(U^{-1}\) 的奇异值为 \(s,s^{-1}\)，\(1\le s\lesssim |v|\)。转动不改谱，在两条正交方向各用一次 T1，能量至多乘 \(s^2\)。一般 \((m,k)=g v\) 再在同一方盒用相位倍乘，代价为 \(g^2\)。最后这一步先固定空间和整数，在原谱首能归零下使用，再由 \(a_n(S)\to0\) 及非零标记的热窗收敛传至该表。X33、X34 本身不需相位倍乘。特别在 \(m_G(Z)=0\) 时，方盒的**每个固定非零平面标记**的第一根都沿全尺度趋零。

### 8.4　直接传到任意更长的盒和单轴最低能量极限

令 \(e_*(x,Y,Z)\) 为所有纵整数非零的最低能量，允许任意旁观标记，纵整数指 \(x\) 轴。C25 记其在 \(x\to\infty\) 时的极限为 \(\gamma(Y,Z)\)，空行取无穷。由 [U14 的反向比较](../physical-boost114/README.md) 和 K52 可以省去固定 \(Y\) 后等到渐近区间的步骤。若 \(m_G(Z)=0\)，则对所有充分大的 \(Y\)
\[
 \boxed{\quad
     Y\gamma(Y,Z)\le Y\sup_{x\ge Y}e_*(x,Y,Z)
                   \lesssim D(Y)\lesssim 1+\log Y .
 \quad}                                                         \tag{X36}
\]
因此 X34 的两个等价条件中，\(E^{[1]}_{1,0,0}(Y)\) 都可换成 \(\gamma(Y,Z)\)，也都可换成 \(\sup_{x\ge Y}e_*(x,Y,Z)\)。X33 的长期平均对这两个量乘 \(Y\) 后甚至不用取五次方根。

确实由 X1 第一行保留非零纵弦，再用 C17，在 §7 的记号下
\[
 P(s/2;s)\le2P(s/2;2s)+2P(s;s/2).
\]
K52 在同一非零整数内给 \(s E_i(s/2)-(s/2)E_i(s)\ge3\pi\)。故对每个 \(s>0\)，有
\[
                   P(s/2;2s)\ge c_3 P(s/2;s),
             \qquad c_3=(1-2e^{-3\pi})/2>0 .
\]
这一步保留整份热和，不在每个二进点只取一个最低副本。设 \(s_j=2^jY,\ v_j=s_j/2,\ u=Y/4,\ B_j=P(v_j;s_j)/A(Y)\)。由 §8.1，\(B_0\gtrsim1\)，且 \(P(u;s_{j+1})/A(Y)\le C4^j R_Y\)。对同一空间 \(s_{j+1}\)，在三个时长 \(u<v_j<v_{j+1}\) 上用 Hölder，得到
\[
 -\log B_{j+1}\le
    \kappa_j(-\log B_j-\log c_3)
        +(\kappa_j-1)\log(C4^jR_Y),\qquad
    \kappa_j=\frac{v_{j+1}-u}{v_j-u}.
\]
两侧除以 \(v_{j+1}-u\)，用 \(\sum_{j\ge0}(1+j)2^{-j}<\infty\) 求和得
\[
       (-\log B_j)/(v_j-u)\lesssim D(Y)/Y .
\]
再由 \(B_j\le C4^j R_Y\exp(-(v_j-u)e_*(s_j,Y,Z))\)，得 \(Y e_*(s_j,Y,Z)\lesssim D(Y)\)。相邻点之间用 K7，最后取 C25 极限即可。这条归约只用 X1、X3–X4、K52、紧盒上端和 C25、C35，省去了双重正权平均与短弧分析。

## 9　反查和复算

* **起点与终点。** X1 用的热时间为终点空间长的两倍，弦下端付的是 \(t E_i(X)\)。X2 下方给出的 \(\sigma=17/16\) 说明改成其他倍率时若漏除普通差，会少算一个 \(16\) 倍。X5 的单位副本要求只对正整数重数使用。
* **三次取限。** X9 先平均共同尺度，再平均第一长轴，X12 最后才放开第二边。X17 的形变和撤缝在这个次序以前逐根完成，X18 中的密度包含曲线上的质量。没有把正权平均的极限当成整数谱。临界点排除并未用 X6 自身作上端。
* **角与标记。** X31 的移位是 \(X(\alpha-a/d)\)，相位与分母无关。X32 先用同面积弦的非负积分压住所有非主分母，再在余弦为正的短弧内保留主项。X33 的整圈回配要从第二整数中减掉 \(k\) 倍第一整数，加号会留下 \(2k\)。若只在方盒上选某个未指定的低能根，第一整数可与第二整数有非平凡公因子，整换基就不能保证送到 \((1,0)\)。
* **复算入口。** 从项目根执行下式。程序只读本稿和本地链接，使用 Python 标准库及内置样本，不写文件。

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-extend114/check.py
~~~

本版共核对 21,471 项，包含 1,061 项弦及反向样本、2,874 项伸长、8,379 项两次最短向量、5,919 项有限形变、273 项幂系数、2,024 项移动整数、844 项单位标记、52 项编号和链接，以及 45 组独立的高斯和能量积分。最后一项用浮点求积，最大相对偏差约 \(6.66\times10^{-16}\)。有限算例不验证谱极限、实形状全纯延拓、原物理历史或实际费用假设。
