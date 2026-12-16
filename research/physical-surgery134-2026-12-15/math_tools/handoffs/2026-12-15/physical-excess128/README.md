# 第 128 轮 P2　双墙亲和度的增长率、严格位移界与截断动量的全阶费用

沿用 [普通 S1 的全尾假设](../physical-spectra116/RECORDS.md)、[#107 (3)](../../2026-12-14/physical-mark107/README.md)、[M1–M6](../physical-move119/README.md)、[P1–P7](../physical-wall120/README.md) 和 [SH4–SH11g](../physical-shape127/README.md)。固定原群、表示、同一条 Wilson 历史、完整 Gauss 谱和所有整数重数，四向只减同一无限体积密度。每次固定有限物理前缀的一切形状、时长、分母及试验，在同一原历史对齐整格，先于各原外盒加细，再沿原外盒取限，最后才沿物理层取列。在已有的实表上可逐层选择有限但增长的前缀。凡在有限原格上使用的核正性、判别或实平移，均只在实际整步使用。本文的谱多项式、复时间和动量偏置都不作为新的裸格正核。

## 1　结论

以 \(u_n=2^nu_0\) 为单位，旁观边为 \(8,32\)。令
\[
 Z(t,y)=\sum_i e^{t\lambda_i(y)}=\sum_j e^{y\mu_j(t)},\qquad
 A(y)=\lambda_1(y),\qquad B(y)=A(y)-q_0y,\qquad
 q_0=256u_n^4P(\infty,\infty,8u_n,32u_n).
\]
\(A,B,q_0\) 均带层号。取 \(x=4,\ X=X_n(4)\to\infty,\ h=h_n=X+O(1),\ L=\log h\)，在 \(c_n(4)\ge c_*>0\) 的层上用校准峰 \(T=T_n(x)\asymp L\)。这里 \(TA(x)=L+O(1)\)，\(Z(T,x)=2h+O(T)\)。有 \(A(x)\ge a_*>0\)，而且 \(A\) 在 \(x\) 的稍宽紧段上有一致 Lipschitz 上界和严格负的斜率上界，允许碰撞。记 \(m\) 为沿周长 \(T\) 的整数标记，\(P=2\pi m/T\)。本页先证明以下两个必要条件。

**可以过 \(s=x\) 的端点。** 存在只依赖这条运行的上端及 \(a_*\) 的 \(0<\epsilon<x/2,\ \xi>0\)，记 \(s_*=x-\epsilon\)。在 SH11a 的一段实际负谱
\[
 \mathcal H=\{-DT\le\mu_j(T)\le-dT\},\qquad
 \nu_j={\bf1}_{\mathcal H} e^{x\mu_j(T)}/Z_{\mathcal H},\qquad
 Z_{\mathcal H}=h(1+O(e^{-\xi T})),\qquad 0<d<D,
\]
对所有 \(2\le q\le T/s_*\) 有
\[
 \boxed{\quad
       \left|E_\nu e^{2\pi i l m/q+z\mu}\right|\le C e^{-\xi T}
       \quad(1\le l<q,\ |z|\le r_0)
       \quad}                                                     \tag{EX1}
\]
其中 \(r_0>0\) 固定。于是负向平方差权、\(\nu\) 的动量模 \(q\) 都以指数精度均匀，即使把 \(\mu\) 加一份 §4.1 指定的带限、固定分辨率的独立读数误差同时报告，也有此结论，见 §4。特别有严格的改进
\[
                   \liminf E_\nu P^2\ \ge\ \pi^2/s_*^2
                                  \ >\ \pi^2/x^2 .                \tag{EX2}
\]
SH11g 前的错位子律根密度也有 EX1 在 \(z=0\) 处的结论和 EX2。所有 \(q\) 都用同一段 \(\mathcal H\)。§3 还给出斜轴的原首指数与原轴的严格差。没有调用 [K49](../physical-cone110/EXACT.md) 或 [K58](../physical-cone110/SHELL.md)，那些公式所用的首指数趋零前提在这里缺少。

**从一次偏置到一整段偏置。** 取任意预定的 \(V>0\)，令 \(p=\min(|P|,VT)\)，
\[
 m_k=(E p^k)^{1/k},\qquad
 \Lambda_T(\gamma)=T^{-1}\log E\cosh(\gamma p),\qquad
 \mathcal I_T(u)=\inf_{\rho:\ E_\rho(\sigma p/T)=u}T^{-1}
                         D_{\rm KL}(\rho\Vert\widetilde\nu),
\]
其中 \(\widetilde\nu\) 为相应动量律再加独立公平号 \(\sigma\in\{\pm1\}\)。\(m_k\) 是矩的方根或高次根，和整数标记 \(m\) 区分。在 \(\nu\)、负向平方差权和上述根密度上均有
\[
 \boxed{\begin{aligned}
   &\sum_{k=1}^{\lfloor T\rfloor}m_k^{-1}\le C_V,\\
   &\int_0^\Gamma
       \log_+\frac{1}{\Lambda_T(\gamma)+T^{-1}}\,d\gamma\le C_V
                              &&(\Gamma<\infty),\\
   &\int_{1/T}^{v_0}\mathcal I_T(u)\,\frac{du}{u^2}\le C'_V
                              &&(0<v_0<V\text{ 充分小且固定}).
 \end{aligned}}                                                   \tag{EX3}
\]
第一式对**截断后**的动量成立。第二式的常数连 \(\Gamma\) 也可不依赖。只需 SH11b 的一个固定实节点区间，独立于 EX1 的严格改进。任何局部一致的偏置极限在零附近都不能由 \(C\exp[-c/\gamma]\) 上控。相应的极限熵价也不能在小 \(u\) 上一直高于 \(c u/\log(1/u)\)。§7 的非负根密度对照允许 \(\exp[-c/\gamma^\alpha]\) 量级的偏置上端，对每个 \(0<\alpha<1\) 都可构造，且实节点全为精确零。仅从节点和根密度非负性无法推出多项式的偏置下端。

**不选峰的整尾判据。** §3.2 与 §4.6 把首指数问题缩到一只普通盒 \((J,4,8,32)\)。以 \(K_J\) 记两张相对墙的联合密度开方所得的核。只平移第二堵墙半周，记 \(S\) 为这次平移。对预定的任意 \(J=J_n\to\infty\)，即使 \(J_n\) 远小于 \(\log h_n\)，有
\[
 \frac1J\log\left(1+
          \frac{\|K_J-SK_J\|_{\rm HS}^2}{2\|K_J\|_{\rm op}^2}\right)
              = B_n(4)+o(1),\qquad
 \tfrac{47}{64}A_n(4)\le B_n(4)\le A_n(4).
\]
每层先在有限格上读完整墙核，按原限序取值。无需测量平台高度、斜盒或共同减法。左端在整条后尾趋零与立方首指数趋零等价。普通 S1 与 L1 的其他接口仍须保留。本文给此检验的必要性、充分性和在高平台上的分辨率限制，未从 Wilson 作用证明检验通过。

**三种可直接选用的读数。**

* §3.3 的 EX11e 只用两项最优二选一判别。对任意预定 \(J_n\to\infty\)，第一项获益除以第二项剩余损失后的正对数为 \(o(J_n)\)，等价于立方首指数整尾趋零。后者在普通 S1 及 L1 的全部接口下足以返回严格初值。
* §4.8–4.9 只用一个短位移和一次半周位移。正首指数子列要求单格步的最优平方损失获益除以格步平方及半周亲和度亏量后，下极限严格超过 \(\pi^2/16\)。原格步极限在每层内先取。
* §3.4、§4.10–4.11 另加 #108 P1 的接口。取 \(J=n,\ x=4\)，若无严格初值，**完整热概率**须有 \(\liminf E\min\{P^2,1\}>0.32619217904959758\)。只要在一条无穷子列上给出不超过该数的上端，便能返回严格初值。这里 \(P=2\pi m/J\) 属于周长 \(J\) 的墙内平移。EX13l 用有理数夹住从实节点得到的最优常数。若用整尾上极限及 EX13m，任意慢的 \(J_n\to\infty\) 上可只取奇动量后的条件律，且不加 P1。

## 2　保留负谱的实差分

### 2.1　足够宽的固定负谱带

用 [SH11a 之前的三迹差](../physical-shape127/README.md)
\[
    D_\ell(y)=\sum_j e^{y\mu_j}(1-e^{\ell\mu_j})^2.
\]
这里 \(\mu_j=\mu_j(T)\)。取 \(\ell>0\) 充分小且固定。由 M3–M6 得
\[
 D_\ell(x)=h(1+O(e^{-bT})),\qquad D_\ell(x+\ell)\le C h e^{-bT},
 \qquad Z(T,x-\ell)\le C h e^{C_0T}.
\]
固定小 \(d>0\) 使 \(\ell d<b/2\)，再取 \(D>d\) 充分大使 \(\ell D/2>C_0+1\)。在 \(\mu>-dT\) 上，\(D_\ell(x)\) 的质量至多 \(e^{\ell dT}D_\ell(x+\ell)\)。在 \(\mu<-DT\) 上用末式。在 \(\mu\le-dT/2\) 上平方差因子与一相差指数小。因此 \(\nu\) 与归一平方差权在完整标记上的 TV 指数小，且
\[
        \sum_{-dT<\mu<-dT/2}e^{x\mu}\le C h e^{-b'T}.             \tag{EX4}
\]
可以继续减小 \(d\)、增大 \(D\)。若需要让窗口两端避开同层的个别谱根，可在固定的严格余量内移动。固定层先取原限或在原格用前述三迹误差上端均可。

### 2.2　负谱带内接近一，所用较短迹的系数绝对和却指数小

取 \(a>0\) 使 \(e^{ad/2}\ge16\)，置
\[
 r=e^{-aD},\quad b_0=e^{-a(D-d)},\quad
 N=\lfloor\ell T/(2a)\rfloor,\qquad
 Q_N(v)=\sum_{j\ge b_0N/2}^{N}{N\choose j}v^j(1-v)^{N-j}
       =\sum_k c_k v^k .
\]
在 \([b_0,1]\) 上 \(1-Q_N\le e^{-b_0N/8}\)，在 \([0,b_0/16]\) 上 \(Q_N\le e^{-b_0N/4}\)。前者用二项变量 \(J\) 的 \(E e^{-J}\le\exp[-(1-e^{-1})vN]\)，后者用 \(E e^J\le\exp[(e-1)vN]\)。在 \([0,1]\) 上 \(0\le Q_N\le1\)。展开每项、再对绝对值求和给
\[
 \sum_k |c_k|r^k\le
 \sum_{j\ge b_0N/2}{N\choose j}r^j(1+r)^{N-j}
 \le e^{-b_0N/2}(1+(1+e)r)^N\le e^{-b_0N/4}.                    \tag{EX5}
\]
这里 \(c_k\) 由实际展开给出。EX5 的非零小因子来自 \(r\)，直接对 \(c_k\) 收费会失去它。

记 \(Z^\theta(y;T)=\sum_j e^{y\mu_j}e^{2\pi i m_j\theta}\)。对 \(\mu\in\mathcal H\) 有 \(v=r e^{-a\mu/T}\in[b_0,1]\)，对 \(\mu\ge-dT/2\) 则 \(v\le b_0/16\)。中间用 EX4。在 \(v>1\) 只能用 \(|Q_N(v)|\le(2v)^N\)。因 \(2r<1\)，这段的绝对和至多
\[
 \sum_{\mu<-DT}e^{(x-aN/T)\mu}
 \le e^{-\ell DT/2} Z(T,x-\ell).
\]
结合 \(Z(T,x)=O(h)\)，对全部实缝有
\[
 \sum_{\mathcal H} e^{x\mu_j}e^{2\pi i m_j\theta}
   =\sum_k c_k r^k Z^\theta(x-ak/T;T)+O(h e^{-\eta T}).           \tag{EX6}
\]
实表上只在有整数标记时写任意实缝。余下仅用有理缝。每个 \(k\) 只需固定层的正时刻，\(x-\ell/2\le x-ak/T\le x\)。

### 2.3　消去余缝后的同面积比较

把 \(l/q\) 约为 \(b/p\)，\(p\ge2\)，令 \(s=T/p\)。[SH6 的真实换基](../physical-shape127/README.md) 给
\[
                  |Z^{b/p}(y;T)|\le Z(s;py)= Z(Ty/s,s).
                                                                    \tag{EX7}
\]
先取 \(b b'\equiv1\bmod p\)，由 \((T,0),(bT/p,y)\) 换到 \((T/p,b'y),(0,py)\)。换轴后缝仍是酉平移，故可取模去掉。对准的是 \(y\) 对应的同一四体积。

若 \(s\in[x-\epsilon,x+\epsilon]\)，用 M3 和一致 Lipschitz 界，因 \(y\le x\)，有
\[
 Z(Ty/s,s)\le h+C(1+T)^2 e^{T(y/s)A(s)}
                  \le C(1+T)^2 h e^{C_1\epsilon T}.
\]
取 \(C_1\epsilon<b_0\ell/(32a)\)，并留足 M3 的紧段余量。EX5–EX7 即给 EX1 的 \(z=0\) 版本。对 \(s\ge x+\epsilon\)，直接用 SH10 的原范围，分母取 \(p\) 即可，再用 EX4 前的 TV 估计。这也说明过端点时不能把 \(Z(Ty/s,s)\) 直接在 \(y=x\) 作一次比较。真正的节省来自对一组较短时刻的带权差分。

有限格用 \(U\) 的整数主代表和实际平移。按各层有限的共同分母对齐，选比目标足够近的时刻及长度。若要在同一格保留精确等步长，可把 \(a/T\) 向下调到邻近允许整步，把 \(a\) 同步改为 \(a_{\rm grid}\)，预先把 \(e^{ad/2}\) 留严格余量。也可先从实表取有限个迹界，固定层后对负谱窗只用三迹截断，两端留出余量。没有用增长的 \(N\) 把固定层未控制的误差放大到物理层。


## 3　原轴与斜轴首指数的严格分离

本节只在已取完原限的每层实表上作长时间极限。斜坐标用 [#87 SECOND](../../2026-12-13/physical-shift87/SECOND.md) 的 \(U=t_{\rm old}+x_{\rm old},\ V=x_{\rm old}-t_{\rm old}\)，**没有**除以 \(\sqrt2\)。记无缝迹为 \(Z_\lozenge(U,V)\)，短边 \(y\) 的原首指数为
\(\Lambda_\lozenge(y)=\lim_{T'\to\infty}(T')^{-1}\log Z_\lozenge(y,T')\)。
斜两轴可互换，物理面积是 \(UV/2\)。

对正紧段中的 \(y\) 和任意 \(b_*>0\)，只要 \(B(y)\ge b_*\)，就有统一 \(\eta>0\) 使
\[
 \boxed{\quad
   \tfrac12 A(y)+\eta\ \le\ \Lambda_\lozenge(y)\
                     \le\ A(y/2)-\eta .
 \quad}                                                          \tag{EX8}
\]
右式只需 \(B(y/2)\ge b_*\)。特别在本页的峰列，\(\Lambda_\lozenge(2x)\le A(x)-\eta\)。两种比较不要求首根单重，也不要求 \(T'\) 追踪峰心。

**无严格余量时的几何。** 在原轴取 \(T'=2j y\)，用周期 \((y,y),(0,T')\)。换到斜坐标，第二列减 \(j\) 倍第一列，得到斜无缝 \((2y,T')\)。所以
\[
 Z_\lozenge(2y,T')=Z^{y/T'}(y;T')\le Z(y,T').
\]
反过来，从斜坐标中同样的两个周期换回原坐标，得到 \((0,y),(-T'/2,T'/2)\)，即无缝 \(Z(y,T'/2)\)。这是 \(Z_\lozenge(y,T')\) 上的一道缝。依次取首指数给
\[
     \tfrac12 A(y)\le\Lambda_\lozenge(y)\le A(y/2),\qquad
     B(y)/2\le B_\lozenge(y):=\Lambda_\lozenge(y)-q_0y/2
                         \le B(y/2).
                                                                    \tag{EX9}
\]
每个固定 \(j\) 在同一实表可读，斜核只用合法偶步。

**两套表共用的差分证明。** 暂把本坐标的普通迹乘 \(e^{-q_0 v T'}\) 或斜迹乘 \(e^{-q_0 v T'/2}\)，称为 \(W(v,T')\)，其短端首指数分别为 \(H(v)=B(v)\) 或 \(H(v)=B_\lozenge(v)\)。这仅是同面积的公共标量相乘，EX7 原样成立。\(H\) 凸，因为沿 \(v\) 有正热谱，再把长边送到无穷。由 [R4](../physical-pos116/README.md) 与 EX9，\(0\le H(v)\le C/v\) 于 \(v\ge1\)，紧段上也有一致上端。故在指定正紧段内 \(H(y)\ge b_*/2\) 时，存在统一 \(\ell,d>0\) 使
\[
 H(y+\ell)\le H(y)-2d\ell,\qquad H(y-\ell)-H(y)\le C_0.
\]
确实取同一个充分大的 \(R\) 使 \(H(R)<b_*/4\)，作右割线即可。固定层、固定 \(y\) 后，\(W(v,T')\le C_{n,v}\exp[T'H(v)]\) 于 \(T'\ge1\)，而 \(W(y,T')\ge e^{T'H(y)}\)。将 \(W(y,T')\) 按 \(v\) 方向的谱指数 \(\widetilde\mu\) 分解。 \(\widetilde\mu>-dT'\) 的权至多 \(e^{d\ell T'}W(y+\ell,T')\)，故只占指数小的比例。另一端用 \(W(y-\ell,T')\) 选 \(D\)，与 §2 相同。

现在重复 EX5–EX7，改用 \(\widetilde\mu\)，短边为 \(y\)，\(p=T'/y=2j\)。差分时刻记为 \(v=y-ak/T'\)。换轴后的上端是 \(W(y,T'v/y)\le C_{n,y}e^{T'H(y)}\)。斜轴也有这次整数换基，见 [SECOND §1](../../2026-12-13/physical-shift87/SECOND.md)。于是全带缝迹满足
\[
            |W^{y/T'}(y;T')|
                      \le C_{n,y}'e^{T'[H(y)-\eta]} .             \tag{EX10}
\]
因为此时窗外普通热权已全部指数小。先固定层送 \(j\to\infty\)，可消掉这些依赖层的常数，指数余量只依赖共同的 \(d,D,\ell\)。还原两个面积因子，在原轴的 \(y/2\) 和斜轴的 \(y\) 分别应用即得 EX8。其中斜轴所需的 \(B_\lozenge(y)\ge b_*/2\) 用 EX9。对单层只要相应 \(B>0\)，也可取依赖该层的严格差。

**可回传的读数。** 仍取 \(x=4\)，在整条后尾上令 \(G_n=A_n(x)-\Lambda_{\lozenge,n}(2x)\ge0\)。由 M2， \(B_n(x)\ge(47/64)A_n(x)\)。结合 EX8–EX9、压强单调与 [#116 S5](../physical-spectra116/RECORDS.md) 所用的层移，
\[
 \begin{split}
 G_n\to0
 &\quad\Longleftrightarrow\quad A_n(x)\to0
 \quad\Longleftrightarrow\quad b_n^{\rm cube}\to0,\\
 b_{n+5}^{\rm cube}/1024
 &\le A_n(x)\le 1024\,b_n^{\rm cube},\qquad
 b_n^{\rm cube}=u_n^4P(\infty,u_n,u_n,u_n).
 \end{split}                                                       \tag{EX11}
\]
在 [#115 L1](../physical-scaling115/CLOSE.md) 的全部接口和普通 S1 下，整尾 \(G_n\to0\) 因而足以给严格有限初值和指定支撑相的共同正隙。若只求热秩有界，则只要 \(G_n\) 在每条 \(X_n\to\infty\) 的层列上趋零，无界时 S5 的纪录列会与 EX8 矛盾。有界时这个后一个条件空真。两处都未证明真实运行给所需的趋零。

### 3.1　只看一份普通矩形的两堵墙，长边可任意缓慢增加

这给 EX11 一个不必测量两套真空归一的形式。取 \(x=4,\ J=2j x,\ j\in\mathbb N\)。\(J\) 是此处的长边，和普通 S1 中的两圆费用 \(J_n\) 区分。在普通盒 \((J,x,8,32)\) 读两堵对径竖墙的完整切向边。以 \(K_J\) 记它们联合密度的逐点平方根，底为相应的积 Haar。把第二堵墙沿周长 \(J\) 平移 \(x\)，记为 \(S_x\)。定义
\[
 \begin{split}
   \mathcal A_n(J)&=\langle K_J,S_x K_J\rangle,\qquad
   \mathcal R_n(J)=\|K_J^2\|_{\rm HS}^{-2},\\
   Y_n(J)&=\mathcal R_n(J)\big(1-\mathcal A_n(J)\big)
         =\frac{\|K_J-S_xK_J\|_{\rm HS}^2}{2\|K_J^2\|_{\rm HS}^2}.
 \end{split}                                                       \tag{EX11a}
\]
这里 \(K_J^2\) 为算子合成。 \(\mathcal A\) 是联合律和移后联合律的亲和度，\(\mathcal R\) 是同一根密度给出的热秩。只要一个位移和一份四次迹。所有量先从原格上读，其原先后限由下式确定，不需要在连续场上另选一个积 Haar。

令 \(A=A_n(x),\ A_2=A_n(2x)\)，\(\ell_J=(\log h_n)/J\)。则对所有充分晚层一致，在 \(J\to\infty\) 的上述离散时刻有
\[
 \boxed{\quad
   \frac{\log(1+Y_n(J))}{J}
     = A+\max(A,\ell_J)-\max(A_2,\ell_J)+o(1)
                   \ \in\ [A,2A]+o(1).
 \quad}                                                          \tag{EX11b}
\]
这里 \(A_2\le(115/128)A\) 用 M2 和 R4。特别，对任意预定 \(j_n\to\infty\)，包括增长任意缓慢的序列，
\[
  \boxed{\qquad
    \frac{\log(1+Y_n(2j_n x))}{2j_n x}\longrightarrow0
               \quad\Longleftrightarrow\quad b_n^{\rm cube}\to0 .
  \qquad}                                                        \tag{EX11c}
\]
仍在 L1 与普通 S1 的接口下，左式足以给严格有限初值和指定支撑相的共同正隙。若仅求热秩有界，可按已有的短圆 \(X_n\) 选 \(j_n=f(X_n)\)，正整数值 \(f\) 在有界段有界且在无穷处趋于无穷。此时
\(\sup_n Y_n(2j_nx)<\infty\) 等价于 \(\sup_n X_n<\infty\)。若 \(X_n\) 无界，沿 S5 的正首指数纪录列用 EX11b 即得反面。若 \(X_n\) 有界，用下证的紧盒上端即可。后面这个有界性版本为了选 \(j_n\) 另读了短圆，EX11c 不用它来选 \(j_n\)。

**证明。** 记 \(Z_0=Z(J,x),\ Z_2=Z(J,2x),\ Z_d=Z_\lozenge(2x,J)\)。同一原格上 \(K_J=R_{x/2}/\sqrt{Z_0}\)，故平移内积与核合成给
\[
                \mathcal A_n=Z_d/Z_0,\qquad
                \mathcal R_n=Z_0^2/Z_2,\qquad
                Y_n=Z_0(Z_0-Z_d)/Z_2 .
\]
第一式用 §3 的斜无缝整数基。只在最后一个表达式的分析中使用共同四体积减法，三式的左边本身均对该减法不变。若在格上对齐 \(J=2j x\)，每个 \(j\) 先固定，双墙方向只需 \(x/2,x,2x\) 的实际步长。

对 \(Z_i,\ i=0,2,d\)，写 \(\alpha_i=A,A_2,\Lambda_\lozenge(2x)\) 分别对应。三者非负，且有
\[
 Z_i\ge e^{J\alpha_i},\qquad
 h_n-C(1+J)\le Z_i\le h_n+C(1+J)^2 e^{J\alpha_i}.
\]
原轴用 M3 的初值估计。斜轴只须在 \(J=2x,4x,6x\) 处先得 \(Z_d=h_n+O(1)\)，这些点恰是原轴的有理缝，按 #107 (3) 非零标记总权支付。沿 \(J\) 用凸割线和中心二差得 \(4x\) 时一、二阶导数共同上端。继续向右积分，二阶导数最多放大 \(e^{(J-4x)\alpha_d}\)。这就证明三个上端。故
\[
               J^{-1}\log Z_i
             =\max(\alpha_i,\ell_J)+O(\log(2+J)/J)
\]
一致成立。下端在 \(h_n\ge2C(1+J)\) 时直接用 \(h_n/2\)，否则 \(\ell_J=O(\log(2+J)/J)\)，用 \(h_n\ge1\)。

余下须先把 \(h_n\) 消去，不能对 \(1-\mathcal A_n\) 单独取粗上端。因 \(\alpha_d\le A\)，有
\(0\le Z_0-Z_d\le C(1+J)^2 e^{JA}\)。若 \(A\ge a>0\)，由 M3 及 EX8 的固定严格余量，在 \(J\ge J_0(a)\) 有
\(Z_0-Z_d\ge e^{JA}/2\)，即使 \(h_n\) 远大于 \(e^{JA}\) 仍成立。故 EX11b 在这批层上有双向估计。在 \(A<a\) 的层上，目标主项介于零和 \(2a\)，上端仍由刚才的差估计给出，下端用 \(\log(1+Y_n)\ge0\)。最后送 \(a\downarrow0\) 即得全尾一致式。

这一步让两墙检验可以放在远短于热峰的圆上。这时 \(1-\mathcal A_n\) 自身可以指数小。没有证明在物理运行上能用少量样本估准这样的差。


### 3.2　把秩因子降到最大谱权重的倒数，直接读出 \(B_n\)

还是 §3.1 的同一只普通盒。置 \(\rho_J=K_J^2\)，其迹为一，以 \(p_J=\|\rho_J\|_{\rm op}=\|K_J\|_{\rm op}^2\) 记最大谱权重。于是 \(1/p_J\le\mathcal R_n\)，因为 \(\operatorname{Tr}\rho_J^2\le p_J\)。用两墙核直接作
\[
       Y^\star_n(J)=\frac{1-\mathcal A_n(J)}{p_J}
          =\frac{\|K_J-S_xK_J\|_{\rm HS}^2}{2\|K_J\|_{\rm op}^2}.
\]
有更简单的整尾公式
\[
 \boxed{\quad
      J^{-1}\log(1+Y^\star_n(J))=B_n(x)+o(1) .
 \quad}                                                           \tag{EX11d}
\]
使用 §4.6 后，\(J\) 可任意增长，\(S_x\) 可直接换为 \(S_{J/2}\)。此时还有精确等式
\[
      Y^\star_n(J)=2\sum_{m_i\ {\rm 奇}} e^{-xw_i(J)},
                \qquad w_i(J)=A_n(J)-\mu_i(J).
\]
即只数奇动量，按本盒的实际最大权重归一。未要求最大权重的全部重数只有一个。若只知道实热表，可按 \(2\le k<\infty\) 在每层读取 \(\operatorname{Tr}\rho_J^k=Z(J,kx)/Z_0^k\)。先取各个固定 \(k\) 的原限，再用
\[
 (\operatorname{Tr}\rho_J^k)^{1/(k-1)}
       \le p_J\le(\operatorname{Tr}\rho_J^k)^{1/k}
\]
令 \(k\to\infty\) 夹定原限 \(p_J=e^{xA_n(J)}/Z_0\)。这里只是核范数经原限的证明。直接从整核求算子范数时无需制备另一份场。

**证明与分辨率。** 在 §3.1 取 \(Z_0-Z_d\)，或在 §4.6 取 \(Z(x,J)(1-\mathcal A_J(1/2))\)。记相应的差为 \(\Delta\)。两种情形都有
\[
  0\le\Delta\le C(1+J)^2e^{JA},\qquad
  \Delta\asymp_a e^{JA}\quad(A\ge a>0,\ J\ge J_0(a)).
\]
正下端时的一致上端直接用 M3 以及斜迹下端 \(h_n-C(1+J)\)，半周时用 EX13a。由 R4，\(0\le B_n(J)\le x B_n(x)/J\) 于 \(J\ge x\)。精确相消得到
\[
       Y^\star_n(J)=\Delta\,e^{-x A_n(J)}
                   =\Delta\,e^{-q_0 x J-x B_n(J)} .
\]
当 \(A\ge a\) 时连 \(Y^\star_n(J)e^{-J B_n(x)}\) 都有一致正上下端。当 \(A<a\) 时用全尾上端及 \(0\le B_n(x)<a\)，送 \(a\downarrow0\) 即得 EX11d。故 EX11c 的整尾等价和 §3.1 的 \(j_n=f(X_n)\) 有界性检验都保留。

若有 \(h_n\to\infty,\ A_n(x)\ge a>0\) 的子列，在 \(J\to\infty,\ J=o(\log h_n)\) 上有
\[
 p_J=\frac{e^{q_0 xJ+O(1/J)}}{h_n}(1+o(1)),\qquad
 1-\mathcal A_n(J)\asymp_a \frac{e^{JA}}{h_n}.
\]
因此对任何固定 \(\alpha<1\)，将 \(p_J^{-1}\) 降为 \(p_J^{-\alpha}\) 后，该乘积反而趋零。再一般些，给定任一正函数 \(g(t)\to\infty\)，沿同一假设子列可以选 \(J_n\to\infty\) 足够慢，使 \(Y^\star_n(J_n)/g(1/p_{J_n})\to0\)。确实先固定 \(J=2jx\)，则 \(1/p_J\to\infty\)，而 \(Y^\star_n(J)\) 有只依赖 \(j\) 的上端。逐个 \(j\) 令比值小于 \(1/j\) 后才递增 \(j\)。这是对**所有慢长边一律有效**的归一化限制，未排除在指定速度上少付，也未构造真正有这条子列的运行。


### 3.3　两个二选一判别，无须测谱与四次迹

由同一只普通盒的两墙联合律 \(\pi(da,db)=\pi_1(da)P_a(db)\) 取条件律。在有限格上先作以下两个公平二选一试验，记隐藏的公平号为 \(\sigma=\pm1\)，预测损失为 \((\sigma-f)^2\)。最优预测是条件均值。每次比较两种条件律 \(P,Q\) 时，先抽号再按对应的律抽 \(b\)。若以 \(p,q\) 记相同底下的密度，则获益和剩余损失分别为
\[
 g(P,Q)=E[E(\sigma\mid b)^2]=\tfrac12\int\frac{(p-q)^2}{p+q},\qquad
 e(P,Q)=1-g(P,Q)=\int\frac{2pq}{p+q},
\]
零分母取零，条件中的已给记录省略。

* 抽 \(a\sim\pi_1\) 并出示，判别 \(P_a\) 和只移第二墙半周的 \(S P_a\)。记平均获益 \(G=E_a\,g(P_a,S P_a)\)。
* 独立抽 \(a,a'\sim\pi_1\) 并都出示，判别 \(P_a,P_{a'}\)。记平均剩余损失 \(E=E_{a,a'}\,e(P_a,P_{a'})\)。

若写 \(F(P,Q)=\int\sqrt{pq}\)，由逐点比较及 Cauchy，
\[
  1-F\le g\le 2(1-F),\qquad F^2\le e\le F .
\]
最后的下端从 \(\sqrt{pq}=\sqrt{2pq/(p+q)}\,\sqrt{(p+q)/2}\) 直接得到。若 \(u=\sqrt{d\pi_1/da}\)，同一原格精确给
\[
 \begin{aligned}
 E_a F(P_a,S P_a)&=\mathcal A_J(1/2),\\
 E_{a,a'}F(P_a,P_{a'})^2&=\|K_J^2\|_{\rm HS}^2,\\
 E_{a,a'}F(P_a,P_{a'})&=\langle u,K_J^2u\rangle\le p_J .
 \end{aligned}
\]
第二式在 \(u(a)u(a')>0\) 用 \(F(P_a,P_{a'})=K_J^2(a,a')/[u(a)u(a')]\)。故在半周版 EX11a、EX11d 下有
\[
    \boxed{\qquad
             Y^\star_n(J)\ \le\ \frac GE\ \le\ 2Y_n(J).
     \qquad}                                                     \tag{EX11e}
\]
若第二个判别改用错判率，取其最优错误概率的两倍作分母，等于 \(E_{a,a'}\int\min(p,q)\)。用 \(e/2\le\int\min(p,q)\le F\)，右侧因子换成四。第一项保持平方损失，直接用正确率的提升没有上述双向比较。

对每个物理层先取原先后限的上极限或下极限，EX11e 左右端收敛，故两种读法都满足
\[
 B_n(x)-o(1)\le
       J^{-1}\log(1+G/E)
       \le 2A_n(x)+o(1)\qquad(J\to\infty).
\]
这样 EX11c 连同 \(j_n=f(X_n)\) 版本都成立，即使两种最优判别的概率本身未给定唯一原限。按 §4.6，可将第一步的平移改成任意 \(2\le q\le J/x,\ 1\le l<q\) 的 \(l/q\) 周。这是同一只盒的归一化试验，未假设不同盒的标签可以配对。它要求给第一项的最优获益上端和第二项的最优剩余损失下端。只给两种实际预测器的表现，两个界的方向都会反过来。


### 3.4　长边稍快时只作第一个判别，稀疏子列即可

这一节另用 [#108 P1 的第二项及其 §3](../../2026-12-14/physical-windcheck108/PRESSURE.md) 的全部前提。固定 \(1<\beta\le2\)。选择 \(J=J_n\) 使
\[
          \frac{J}{\sqrt{n+1}\log(2+n)}\longrightarrow\infty .
\]
例如 \(J=n\)。若无严格有限初值，则对所有充分晚的层，同时对**全部** \(2\le q\le J/(\beta x),\ 1\le l<q\)，有
\[
 \boxed{\quad
 \mathcal A_J(l/q)\le
     \exp\!\left[-c_\beta\,J/\sqrt{n+1}\right].
 \quad}                                                           \tag{EX11f}
\]
这里 \(\mathcal A_J(\theta)\) 是只移第二堵墙 \(\theta J\) 的亲和度。没有分母上的秩因子。公平地在 \(q\) 个平移中选一个，给出两堵墙的记录，记最小错判概率为 \(e_q\)。同样有
\[
             e_q\le \tfrac12(q-1)
                       \exp[-c_\beta\,J/\sqrt{n+1}] .
\]
这些上端若在有限格试验中使用，取逐层原先后上极限。未要求 \(e_q\) 有唯一极限。于是只在任一无穷子列上，对其中任一预定的 \(q=q_n\)，若有
\[
           \frac{\sqrt{n+1}}{J}\log(1/e_q)\longrightarrow0 ,
\]
即足以回传严格初值和指定支撑相共同正隙。可以只用半周的 \(q=2,\ J=n\)，此时任一固定幂的错判概率下端已足够。也可把上述 \(e_q\) 换为一次非平凡位移的亲和度。须下估最优错判率，单个分类器的错判率只给上端。

**保留小 \(A\) 的同面积上端。** 仍用 \(A=A_n(x)\)。约去 \(l/q=b/p\) 后设
\(z_1=\min(J/p,px),\ z_2=\max(J/p,px)\)，则 \(\beta x\le z_1\le\sqrt{Jx}\)。有
\[
 \begin{split}
    Z(z_2,z_1)&\le h_n+C(1+J)^4
                          \exp[z_1 A+z_2 A_n(z_1)],\\
    z_2 A_n(z_1)&\le r_\beta JA,\qquad
    r_\beta=\frac{17}{64}+\frac{47}{64\beta^2}<1 .
 \end{split}                                                       \tag{EX11g}
\]
第二式用 R4。第一式的关键是把外推时间的起点从一改到 \(x\) 右边。在 \(x\le t\le2x\) 上，R4 或凸性及 \(A_n(2x)\le A\) 给 \(A_n(t)\le A\)。先沿 \(z_1\) 用 R5 的实轴证明，
\[
 |Z(t,z_1)-h_n|\le C(1+z_1)^2e^{z_1 A}.
\]
再以 \(z_1\) 为空间，在 \(t=3x/2\) 用端点 \(x,2x\) 的割线和二差控制一、二阶导数，继续积分至 \(z_2\ge\sqrt{Jx}\)。二阶导数至多放大 \(e^{z_2 A_n(z_1)}\)。这就得第一式。若用 \(e^{C\sqrt J}\) 代替 \(e^{\sqrt{Jx}A}\)，当 \(A\) 很小时可能不够用。

由 EX7、原格平移的非负亲和度及 \(Z(J,x)\ge e^{JA}\) 得
\[
  \mathcal A_J(l/q)
       \le h_n e^{-JA}
        + C(1+J)^4\exp[-(1-r_\beta)JA+\sqrt{Jx}A] .
\]
若无严格初值，P1、EX11 和 \(X_{n+5}\asymp X_n\) 给
\(A_n(x)\ge c/\sqrt{X_n}\ge c'/\sqrt{n+1}\)，其中 \(h_n=X_n+O(1)=O(1+n)\)。故 \(\log(2+J)+\log(2+n)=o(JA)\)，得 EX11f。若读 \(X_n\)，上述判别可把所有 \(n+1\) 换为 \(X_n\)，把长边条件换为 \(J\to\infty,\ J/(\sqrt{X_n}\log(2+X_n))\to\infty\)。对 \(q\) 选一的错误率，密度总和减去最大项至多为所有无序对的密度最小值之和。再用最小值不超过几何平均，除以 \(q\) 即得系数。这里 \(q\) 的多项式因子在两种长边条件下都可吸收。

如果只想整尾排除 \(A\) 有正下端的子列，则无需 P1。只要 \(J\to\infty,\ \log h_n=o(J)\)，上式迫使这类子列的亲和度为 \(O(e^{-cJ})\)。因此整尾的一次 \(-\log\mathcal A_J(1/2)=o(J)\) 就够 EX11 的回传。这与前面允许长边任意缓慢增加、要按谱权重或第二次判别归一的版本分开。


### 3.5　半周归一检验的有限长边误差

EX11b、EX11d 的半周版中 \(o(1)\) 均可取 \(O(\log(2+J)/J)\)，不用 P1。确实换基仍有余缝，
\(Z^{1/2}(x;J)=Z^{1/2}(J/2;2x)\)。右边用 §4.6 的 EX13b，在固定空间 \(2x\) 的三个时长 \(J/2,3J/4,J\) 从时间一积分，给
\[
       |Z^{1/2}(x;J)-h_n|
               \le C(1+J)^2 e^{J A_2}.
\]
另一方面，普通 \(Z(J,x)\) 先摘下首项再对剩余凸函数在时间一取切线，得
\(Z(J,x)-h_n\ge e^{JA}-C(1+J)\)。因 \(A_2\le(115/128)A\)，只要 \(JA\ge C_0\log(2+J)\)，取 \(C_0\) 充分大，就有
\[
       e^{JA}/2\le\Delta\le C(1+J)^2e^{JA}.
\]
否则 \(JA=O(\log(2+J))\)，直接用全尾上端与非负性。回代 §3.1–3.2 即得误差。在此引理中用全迹对扭迹只作单向比较会留下 \(h_n\)，故保留 EX13b。


## 4　同一个负谱窗的能量和位移

### 4.1　小复时间盘及带噪的能量

定义 \(F(z)=E_\nu e^{z\mu+2\pi i l m/q}\)。对 \(|z|\le1\) 有 \(|F(z)|\le e^{DT|z|}\)。实 \(z\) 在足够小的固定区间时，EX6 右侧将每个短时刻改为 \(x+z-ak/T\)，余量损失至多 \(e^{D|z|T}\) 及高尾的 \(e^{D|z|T}\) 量级。后一项直接用
\[
       e^{-(\ell+z-aN/T)DT} Z(T,x-\ell).
\]
在 \(\mu\ge-dT/2\) 的部分仍有 EX5 前的低端节省，所乘的总量 \(Z(T,x+z)\) 用 M3 支付。EX7 后的上端只增加 \(e^{C|z|T}\)。若 \(s\ge x+\epsilon\)，可以同样使用这套差分。此时 \(w=py=T y/s\)，\(y=x+z-ak/T\)，有
\[
 \min(w,s)\ge x+\epsilon,\qquad ws=Ty\le T(x+|z|),
\]
这里预先把 \(\ell,\epsilon,|z|\) 取得足够小，使 \(2(x-\ell)\ge x+\epsilon\)。用 [SH5 证明](../physical-shape127/README.md) 中的 \(u=\min(w,s)\le\sqrt{T(x+|z|)}\)，有
\[
 \max(w,s) A(u)
 \le TA(x)\,(1+|z|/x)
            \big[17/64+(47/64)(x/u)^2\big]\le (1-\eta')L
\]
于充分小的 \(|z|\) 和充分晚的层成立。其余 \(e^{O(\sqrt T)}\) 仍可吸收。因此全分母均有 \(|F(v)|\le C e^{-\eta''T}\) 于某个实区间 \([-r,r]\)。

在以此实区间为底、半宽和高都是 \(r\) 的上下半矩形，用两常数估计。上半矩形底边调和测度至少为
\(\cos(\pi\Re z/(2r))\sinh(\pi(r-\Im z)/(2r))/\sinh(\pi/2)\)，
底边中点附近可任意接近一，故固定小圆盘内仍有严格指数余量。下半矩形同理。得到 EX1，缩盘后还控制任意预定阶的导数。**此处只复化热时间**。

取 \(0<\omega<r_0/2\)，独立加一份误差 \(N_\omega\)，密度为
\[
     f_\omega(v)=\frac{1-\cos(\omega v)}{\pi\omega v^2},
          \qquad \widehat f_\omega(t)=(1-|t|/\omega)_+ .
\]
在 \(v=0\) 连续取值，核与变换可由区间指示的卷积直接验算。则
\[
 \boxed{\quad
 {\rm TV}\big(\mathcal L_\nu(\mu+N_\omega,m\bmod q),\
    \mathcal L_\nu(\mu+N_\omega)\otimes{\rm Unif}_q\big)
                      \le C e^{-\xi' T}.
 \quad}                                                          \tag{EX12}
\]
确实每个非平凡角色的带号密度是 \(F(it)\widehat f_\omega(t)\) 的 Fourier 逆变换。用 EX1 和 Cauchy 控前两导数，在两段上分别分部积分两次。在 \(-\omega,0,\omega\) 的导数跳跃同样指数小，故密度模至多 \(C e^{-\xi T}/(1+v^2)\)。再对余类反演，只损 \(q=O(T)\)。这也允许在带噪读数的任何概率至少 \(e^{-\xi' T/2}\) 的事件后再查余类，不包含对单个无噪本征值的条件结论。

### 4.2　回到同一批错位原场

保留 SH7 的 \(K=R_{x/2}/\sqrt{Z(T,x)},\ K_0=K{\bf1}_{C=0},\ K_1=K-K_0,\ K_+=R_{x/2+\ell}/\sqrt{Z(T,x)}\)。若需换小 \(\ell\)，用 SH7 引用的交叉内积，不改 \(C\) 的原阈值。对平移 \(S\) 只动第二堵墙。用 EX1 在 \(z=0\) 的式子和 §2.1 的 TV 估计，
\[
 |\langle K-K_+,S^l(K-K_+)\rangle|\le C e^{-\xi T}.
\]
由 \(\|K-K_+-K_0\|_2\le C e^{-\xi T}\) 以及 SH7 后对 \(K_1\) 的任意单墙平移不变性，得
\[
 0\le \langle K_0,S^l K_0\rangle
     \le\langle K_0,S^l K\rangle\le C e^{-\xi T}
     \qquad (1\le l<q,\ 2\le q\le T/s_*).                         \tag{EX13}
\]
因此 SH8–SH10 的整墙判别、余类公式均可用新门槛。在 \(Q=\mu_{\rm field}|_{\{D=1,C=0\}}\) 的两墙边缘上取任一被它支配、质量至少 \(a_0>0\) 的子律，归一根密度 \(\Psi\) 满足 \(0\le\Psi\le K_0/\sqrt{a_0}\)。其平移动量律有 EX1 在 \(z=0\) 的全部界。此处 \(D,C\) 是原判别，\(\mu_{\rm field}\) 是场律，和标记热根 \(\mu\) 区分。未将 \(\Psi\) 放进 \(\mathcal H\)，也未把删口后依赖其他布局的结论改到 \(s=s_*\)。

沿任一二阶矩有界的子列，取弱极限，特征函数一致 Lipschitz。对每个 \(s>s_*\) 用最近的 \(q\sim T/s\) 得极限特征函数 \(\varphi(s)=0\)，连续性和反射给 \(|s|\ge s_*\) 也为零。对 \(n\ge2\)，\(\varphi(js_*/n)\) 为次数至多 \(n-1\) 的非负三角多项式的系数。按 [SH11c](../physical-shape127/README.md)，首系数模至多 \(\cos(\pi/(n+1))\)。由 \(1-\cos v\le v^2/2\) 及下半连续性给 EX2。若无二阶矩有界的子列则自动成立。[#87 MOMENTS §1](../../2026-12-13/physical-shift87/MOMENTS.md) 的同一紧支因子分解还给每个固定 \(p>0\) 的 \(\Lambda_p/s_*^p\) 下端，那里 \(\Lambda_p\) 是单位区间变分常数。以上实节点版本在有限格上取主整数代表也适用，因为对齐后每个节点的相位准确。


### 4.3　无噪能量分格的名单上端和同窗逐余类下端

还有一种完全确定的读法。以 \(0<\Delta\le1\) 分格，令
\(J_\Delta=\lfloor\mu/\Delta+1/2\rfloor\)，只在 \(\nu\) 上使用。给每个能量格 \(j\) 一张至多含 \(k\) 个余类的任意名单 \(\mathcal L_j\)，对 EX1 的全部 \(q\) 有
\[
 \boxed{\quad
   \Pr_\nu\{m\bmod q\in\mathcal L_{J_\Delta}\}
                 \le\min\{1,Ck/(q\Delta)\},\qquad
   H_\nu(m\bmod q\mid J_\Delta)\ge\log(q\Delta)-C .
 \quad}                                                          \tag{EX12a}
\]
特别在 \(q=\lfloor T/s_*\rfloor\) 时，若每格只给固定长度名单而命中率有正下端，必要分辨宽度是 \(\Delta=O(1/T)\) 或更细。此宽度指原指数 \(\mu\)，换成 \(\mu/T\) 就是 \(O(T^{-2})\)。

取 \(0<4\beta<r_0\)，用
\[
 K(v)=\tfrac12\left[
    \left(\frac{\sin(\beta v)}{\beta v}\right)^2+
    \left(\frac{\sin(\beta v+\pi/2)}{\beta v+\pi/2}\right)^2\right],
                    \qquad K(v)\asymp (1+v^2)^{-1}.
\]
可去奇点取连续值。两分子平方之和为一，给出无零点和双向界。这里 \(K\) 仅为标量函数。\(K,K^2\) 都是支撑于 \([-4\beta,4\beta]\)、总变差至多一的测度的 Fourier 变换，由区间平均及卷积即可。对任意中心 \(b\)，任意余类 \(l\) 和 \(i=1,2\)，EX1 给
\[
 E_\nu[K(\mu-b)^i{\bf1}_{m\equiv l\bmod q}]
               =q^{-1} E_\nu K(\mu-b)^i+O(e^{-\xi T}).            \tag{EX12b}
\]
置 \(p_j=\nu(J_\Delta=j),\ p_{jl}=\nu(J_\Delta=j,m\equiv l\bmod q)\)，
\(h_j=E_\nu K(\mu-j\Delta)\)。则 \(\sum_j h_j\le C/\Delta\)，
\(p_{jl}\le C(h_j/q+e^{-\xi T})\)，非空格共 \(O(T/\Delta)\)。因此
\(\sum_j\max_l p_{jl}\le C/(q\Delta)\)。名单式直接求和，熵式用
\(\sum_j p_j[-\log(\max_l p_{jl}/p_j)]\) 和 Jensen。空格不参与。

现在取 \(\Delta=1\)。任意固定 \(\tau>0\) 下存在只依赖 \(\tau\) 及运行常数的 \(R,C,c>0\)，有一批能量格总概率至少 \(1-\tau\)，对其每一格同时有
\[
 \boxed{\quad
      \#\{i\in\mathcal H:|\mu_i-j|\le R,\ m_i\equiv l\bmod q\}
                      \asymp_\tau p_j h e^{-xj}/q
              \quad(2\le q\le T/s_*,\ 0\le l<q).
 \quad}                                                          \tag{EX12c}
\]
这里按整数重数计，\(\mathcal H\) 保持不变。选 \(p_j\ge h_j/M,\ p_j\ge e^{-\eta T}\) 的格，\(M\) 足够大， \(0<\eta<\xi/4\) 足够小。丢掉的质量至多 \(C/M+O(T e^{-\eta T})\)。在所选各格 \(E K(\mu-j)^2\ge c p_j\)，而 \(|\mu-j|>R\) 时 \(K^2\le C K/R^2\)。按 EX12b，每个余类的尾贡献至多 \(C M p_j/(qR^2)+O(e^{-\xi T})\)。取 \(R\) 足够大即得窗内概率下界，上界用窗内 \(K\) 的正下端。还原 \(e^{x\mu}\) 的固定窗倍率和总热权给 EX12c。这里可令 \(\eta<a_*/4\)，右边于是仍为指数多。若改按 \(K(\mu-j)^2\) 对 \(\nu\) 重加权并归一，在这些格上非平凡角色仍统一指数小，所以 §5–6 也同时约束这些重加权后的动量律。直接硬截窗只用了 EX12c 的常数比较。

至少一格可取 \(p_j\ge c/T\)。若把峰沿 \(3\le x\le4\) 移动，还可对除去任意小固定比例的短边选到 \(p_j\ge c/\sqrt T\)，常数依赖所舍比例。确实 M2–M6 及 \(A(2x)/A(x)\le115/128\) 在整段上统一，以上证明可用同一 \(\ell,d,D,\epsilon\)。由 [M7–M10](../physical-move119/README.md) 和 EX4 前的截断，
\[
       \int_3^4\operatorname{Var}_{\nu_x}(\mu/T(x))\,dx
                                                           \le C/L .
\]
具体地，负谱平方差律的前两矩是 \(2m(x),2r(x)\) 加指数小误差，\(m,r\) 用 M5 的定义。两端截断的矩仍指数小，用 §2.1 各留一半指数及 \(|\mu/T|^j\) 的指数上端即可。于是方差为 \(2(r-2m^2)+O(e^{-\xi T})\)。用 Markov 和 \(T\asymp L\)，在保留的各 \(x\) 上 \(\mu\) 本身的方差为 \(O(T)\)。Chebyshev 使至少 \(3/4\) 质量落在长 \(O(\sqrt T)\) 的区间。取 \(\tau<1/4\)，该区间与好格相交的总质量至少一半，故有上述格。若对形状的可测选择有疑问，可直接按 M10 的连续上包络 \(2|r-2m^2|+C e^{-\xi T}\) 删短边。没有声称 \(x=4\) 本身避开碰撞层。


### 4.4　\(1/T\) 的能量分辨率在 EX1 下可达

取偶整数 \(T\)，令 \(N=T^3\)，\(B_N\) 为独立公平位之和。先令 \(k=B_N-N/2\)，再取
\[
             \mu=-2T+k/T,\qquad m=\sigma k
\]
其中 \(\sigma\) 为独立公平号。把 \(|k|>T^2\) 的质量删去再归一。对所有 \(2\le q\le T,\ 1\le l<q\) 和 \(|z|\le1/8\)，都有 EX1 型的指数小界。可是 \(\Delta=1/T\) 时，\(J_\Delta\) 精确给出 \(k\)，每格的两个候选余类可全部命中。

证明取 \(\theta=2\pi l/q\)。删去前固定正号，带权特征函数为
\[
        e^{-2Tz}\cosh\big((z/T+i\theta)/2\big)^N .
\]
负号只需把 \(\theta\) 反射。写 \(a=\Re z/(2T),\ b=(\theta+\Im z/T)/2\)。有
\(|\cosh(a+ib)|^2=1+\sinh^2a-\sin^2 b\)，
\(\operatorname{dist}(b,\pi\mathbb Z)\ge(\pi-1/16)/T\)，
故平方模至多 \(1-3/T^2\)。初始指数的模至多 \(e^{T/4}\)。删去段的概率至多 \(2e^{-2T}\)，用 \(E e^{t k}\le e^{Nt^2/8}\) 优化即可。对删去段的带权和作 Cauchy，费用至多 \(\sqrt2 e^{-T} e^{T/4+T/256}\)。故归一后仍有指数余量。

若要在这一只负谱窗保留整数重数，记删后每对 \((\mu,m)\) 的概率为 \(p_{\mu,m}\)，给它 \(\lfloor e^T p_{\mu,m}e^{-x\mu}\rfloor\) 份。未归一热权除以 \(e^T\) 的一范误差至多 \(C T^2 e^{-(1+x)T}\)，补带权因子至多 \(e^{3T/8}\)。故 EX1 型界保持，读数仍只需两项。按整数标记取对称重数。这个例子只核查 EX1 到 EX12a 的推理，没有规定别的空间及完整热时间上的换轴。

### 4.5　首根孤立时的逐余类固定宽度计数

再加 \(\liminf w_2(x)>0\)，其中 \(w_2\) 是从首根起算、保留重数的第二能量。写 \(a_n=A_n'(x)\)。存在固定 \(R\) 对 EX1 全部 \(q,l\) 同时有
\[
   \boxed{\qquad
  \#\{i:|\mu_i(T)-T a_n|\le R,\ m_i\equiv l\bmod q\}
    \asymp \frac{\exp\{T[A_n(x)-x a_n]\}}{q\sqrt T}.
     \qquad}                                                     \tag{EX12d}
\]
此处包括零余类。给出对 [#116 R5–R12](../physical-pos116/README.md) 的负斜率调整，明确哪里需要额外前提。

固定紧段中的正首根具有同一局部全纯延拓及导数界，见 R5–R6。那里选择最小点只为给出正斜率的例子，行列式证明用到的是首根正下端、与第二根的间隔和紧盒控制。这里将 R7 改为向右取差的 \(D_\ell\)。在 \(x\) 的固定小复圆盘内及任意充分大的 \(t\) 上有
\[
 Z(t,z)-2Z(t,z+\ell)+Z(t,z+2\ell)
            =e^{t A_n(z)}(1+O(e^{-\kappa t})).
\]
实轴用紧段内的统一间隔、R5 及 \(A_n\) 严格下降，公共 \(h\) 精确抵消。复轴用 R5 及两常数估计。导数在缩盘后保持指数误差。二差权归一给均值 \(ta_n+O(e^{-\kappa t})\)，方差 \(tA_n''(x)+O(e^{-\kappa t})\)。

若沿子列 \(A_n''(x)\to0\)，可取 \(t=t_n\to\infty\) 足够慢使 \(tA_n''(x)\to0\)，并在 \(t,t+1\) 同时用这组公式。对任意固定 \(R'>0\)，在 \(t\) 处 \(|\mu_i(t)-ta_n|\le R'\) 的总计数于是为
\((1+o(1))e^{t[A_n(x)-xa_n]}\)。确实在该固定窗内平方差因子趋一，\(\mu_i(t)-ta_n\) 在归一二差律下均方趋零。\(t+1\) 同理。由 [#85 R2](../../2026-12-12/physical-thermal85/ROOTS.md)，同序号的 \(q_0 t+B(1)-\mu_i(t)\) 在 \(t,t+1\) 之间的双向倍率至多 \(t/(t-1)\)。在 \(t+1\) 的宽度一窗里这个量为 \(O(t)\)，所以全部编号注入 \(t\) 的某个固定宽度窗。相对计数却至少趋向大于一的下端，因为 \(A_n(x)-xa_n\ge a_*\)。矛盾给 \(A_n''(x)\ge c>0\)。这里辅助 \(t\) 无须等于峰时。

回到 \(T\)。以 \(\varphi_T(v)\) 记二差律下 \(\mu-Ta_n\) 的特征函数。在小实段有
\[
  \varphi_T(v)=e^{T(-A_n''(x)v^2/2+O(|v|^3))}
                 (1+O(e^{-\kappa T})),\qquad
        |\varphi_T(v)|\le C e^{-cTv^2}.
\]
按 EX1 及二差律与 \(\nu\) 的指数小 TV 差，在上式期望中再插任一余类指示，恰为 \(\varphi_T(v)/q+O(e^{-\xi T})\)。取
\(K_b(z)=(\sin(bz)/(bz))^2\)，\(b>0\) 充分小，使 Fourier 支撑在这段内。于是对任何 \(w\) 有
\[
 E[{\bf1}_{m\equiv l\bmod q}K_b(\mu-Ta_n-w)]\le C/(q\sqrt T)
\]
且 \(w=0\) 时下端同阶。下端由三角 Fourier 密度在零点取 \(1/(2b)\)，以 \(\sqrt T v\) 换元积分，主项为
\((2bq)^{-1}\sqrt{2\pi/(T A_n''(x))}\)，误差 \(o(1/(q\sqrt T))\) 一致。于是任一单位窗的概率有同阶上端，原点外 \(|\mu-Ta_n|>R\) 对这个核的总贡献至多 \(C/(qR\sqrt T)\)。取固定大 \(R\) 后还原二差权得到 EX12d。未把孤立输入用于 EX12a–c。


### 4.6　任意增长的长边，各实剪切亏量相对一致

下面把 EX1–3 的谱检验从峰心推广到**任意** \(J\to\infty\)。只需普通 S1 全尾，取 \(A_n(x)\ge a_*>0\) 的层，\(x=4\) 固定。不要求 \(X_n\to\infty\)。§3.1 的长边现在允许任意正实数，各层先固定实际形状。令
\[
 \mathcal H_J=\{-DJ\le\mu_i(J)\le-dJ\},\quad
 M_J=\sum_{\mathcal H_J}e^{x\mu_i},\quad
 \nu_J(i)=e^{x\mu_i}{\bf1}_{\mathcal H_J}/M_J,\quad
 \mathcal A_J(\theta)=Z^\theta(x;J)/Z(x,J).
\]
这份亲和度按 EX11a 做，位移为 \(\theta J\)。存在共同的 \(d,D,\xi,r_0,\epsilon>0\)，仍记 \(s_*=x-\epsilon\)，使 \(M_J\asymp e^{J A_n(x)}\)。对 EX1 的所有 \(q,l,z\)（将 \(T\) 换为 \(J\)）同时有
\[
 \boxed{\begin{aligned}
 \left|E_{\nu_J}e^{z\mu+2\pi i l m/q}\right|&\le C e^{-\xi J},\\
 Z(x,J)\,[1-\mathcal A_J(l/q)]
                    &=M_J(1+O(e^{-\xi J})).
 \end{aligned}}                                                    \tag{EX13a}
\]
因此不同非平凡 \(l/q\) 的亏量之比到一的误差为 \(O(e^{-\xi J})\)，即使亏量本身极小。整尾的 EX11b–d 中 \(\mathcal A\) 可改用任一 \(2\le q\le J/x\) 的非平凡角色，包括只平移半周，\(J\) 不要求是 \(2x\) 的倍数。对这个改写须核对 \(A<a\) 的统一上端，见后文。本节不把峰心场的两态判别或 \(Q\) 移到任意 \(J\)。

**任意面积下控制去常数的扭迹。** 由 [L7](../physical-long120/README.md) 得
\[
 \sum_{m\ne0}e^{u\mu_i(w)}
 \le C\sum_{\alpha\in\{1,3/2,2\}}|Z(\alpha u,w)-h_n| .            \tag{EX13b}
\]
这里 \(m\) 沿周长 \(w\) 取值。时长 \(u\) 通过选择半程核确定。每层先在有限前缀消掉一格亏量，才有这个没有 \(\sqrt{Z D_{\rm step}}\) 的式子。于是任意角的 \( |Z^\theta(u;w)-h_n| \) 也由右侧的固定倍控制。若 \(u,w\ge c_0>0\)，记 \(z_1=\min(u,w),\ z_2=\max(u,w)\)。用 [SH5 中的长边外推](../physical-shape127/README.md)，
\[
      |Z(u,w)-h_n|\le C(1+z_2)^C
                            \exp[C z_1+z_2 A_n(z_1)] .
                                                                    \tag{EX13c}
\]
若 \(z_2<1\) 用紧盒界即可。其余情形先在短时间 \(b\in[1/2,2]\) 上读 \(Z(b,z_1)-h_n\)，用交换后的一时二阶矩与紧空间首指数付 \(C(1+z_1)^2e^{Cz_1}\)。再以 \(z_1\) 为空间，由时间一的两侧差分支付初值及前两导数，二阶导数继续积分到 \(z_2\)。这一步不需面积正好为 \(T x\)。

沿用 EX7，设 \(s=J/p\ge x-\epsilon\)， \(p\ge2\)，\(y\in[x-\ell_0,x+\delta]\)。换轴后 \(u=s,\ w=py\)。在 EX13b 的每一项取 \(z_1=\min(\alpha s,py)\)，\(z_2=\max(\alpha s,py)\)。此时 \(z_1=O(\sqrt J)\)。从 R4 得
\[
 \frac{z_2 A_n(z_1)}{J A_n(x)}
 \le \frac{\alpha y}{x}
   \left[\rho_n+(1-\rho_n)\frac{x^2}{z_1^2}\right],
 \quad \rho_n=\frac{q_0 x}{A_n(x)}\le\frac{17}{64}
                                  \quad(z_1\ge x).                \tag{EX13d}
\]
当 \(\alpha=3/2,2\)，\(z_1\ge\min(\alpha(x-\epsilon),2(x-\ell_0))\)。在 \(\epsilon=\ell_0=\delta=0\) 时，上端分别至多 \(341/384\) 和 \(115/128\)。先取 \(\ell_0\) 充分小，保留严格余量。对 \(\alpha=1\)，若 \(z_1<x\)，则 \(x-\epsilon\le z_1<x\)，直接用紧段 Lipschitz 界。合起来有
\[
 |Z^{b/p}(y;J)-h_n|\le
 C\exp\{J A_n(x)+C_2 J(\epsilon+\delta)+O(\sqrt J+\log J)\}.       \tag{EX13e}
\]
先选好 \(\ell_0\) 后，\(\epsilon,\delta\) 可以任意减小。这里保留了余缝，单用去缝以前的全迹上端会在 \(h_n\gg e^{J A_n(x)}\) 时丢失结论。

**先作二差，再用 EX5 的多项式。** 用 §2.1 的 \(D_{\ell_0}\)，长边改为 \(J\)。由 M3 中减去 \(h_n\) 的展开和负斜率，
\[
 D_{\ell_0}(x)\asymp e^{J A_n(x)},\quad
 D_{\ell_0}(x+\ell_0)\le C e^{J(A_n(x)-b)},\quad
 D_{\ell_0}(x-\ell_0)\le C e^{J(A_n(x)+C_0)} .
\]
相消在每个读数的三项之间完成。按 §2 先固定 \(d,D,a,b_0,N\)，把 \(T,\ell\) 改成 \(J,\ell_0\)。可使 \(M_J\asymp e^{J A_n(x)}\)，二差权在 \(\mathcal H_J\) 外只占指数小的比例。现在另选固定 \(0<\tau<\ell_0\)。用
\[
 (1-e^{\tau\mu})^2 Q_N(r e^{-a\mu/J})
\]
替代 EX6 左式的带内指示。带内误差一致指数小。带外若 \(\mu\ge-DJ\)，就用 \(0\le Q_N\le1\) 与 \((1-e^{\tau\mu})^2\le(1-e^{\ell_0\mu})^2\)。更负端用 \(e^{-\ell_0 D J/2}D_{\ell_0}(x-\ell_0)\)。所以总替代误差至多 \(M_J O(e^{-\eta J})\)，其中 \(\eta\) 允许依赖 \(\tau\)。

展开后每个 \(k\) 对应三次带缝读数，时刻 \(y=x-ak/J+j\tau,\ j=0,1,2\)，系数 \(1,-2,1\)。对每份先减去 \(h_n\)，不改三项和。于是 EX5 与 EX13e 可用 \(\delta=2\tau\)。在 \(a,b_0,\ell_0\) 固定后才令 \(C_2(\epsilon+2\tau)< b_0\ell_0/(32a)\)。这就给带内的实缝指数界。若在每个 \(y\) 上再加同一个实 \(v\)，可取 \(|v|<\tau\)，同一个三项和仍抵消 \(h_n\)，并在 EX13e 用 \(\delta=3\tau\)。预先把 \(\tau\) 再缩小即可。带内及 \(\mu\ge-DJ\) 的替代误差最多多付 \(e^{C|v|J}\)，因 \(\mu\le A_n(J)=O(J)\)。更负尾仍用 §4.1 的带余量估计。最后选 \(|v|\) 足够小，按 §4.1 传入复圆盘，得 EX13a 首式。

**只取非零标记来还原亏量。** 在 \(u=x+\ell_0,\ w=J\) 用 EX13b，因 \(A_n(\alpha u)<A_n(x)\) 对三个 \(\alpha\) 均有固定余量，非零标记热和至多 \(Ce^{J(A_n(x)-b')}\)。在 \(u=x-\ell_0\) 则至多 \(Ce^{J(A_n(x)+C'_0)}\)。这些用 M3 或从一时直接积分即可。预先选 \(d,D\) 时把这两项也列入，使 \(\ell_0 d<b'/2,\ \ell_0D/2>C'_0+1\)。故 \(m\ne0\) 而不在 \(\mathcal H_J\) 的 \(x\) 时热权至多 \(C M_J e^{-\xi J}\)。亏量只数非零标记，结合首式得 EX13a 末式。若 \(A<a\)，在 \(u=x\) 用 EX13b 及 \(A_n(3x/2),A_n(2x)\le A_n(x)\)，仍有 \(Z(x,J)(1-\mathcal A_J(\theta))\le C(1+J)^2 e^{J A_n(x)}\)。因此 §3.1 最后一步也适用。为使 EX11c 覆盖任意趋零的正下端，取固定半周或更一般取 \(q\le J/x\) 即足够，超过 \(J/x\) 的严格增量可能依赖 \(a_*\)。

### 4.7　同一份墙律的奇动量，不用估计负谱窗

设 \(S_{J/2}\) 仍只平移第二堵墙，取归一振幅
\[
             \Phi_J=\frac{K_J-S_{J/2}K_J}
                        {\|K_J-S_{J/2}K_J\|_{\rm HS}} .
\]
在 EX13a 的正首指数列，分母最终严格正。振幅允许正负号。其动量概率就是 \(\mathbf1_{m\ {\rm 奇}}e^{x\mu_i}\) 归一后的律，因为
\(|1-(-1)^m|^2=4{\bf1}_{m\ {\rm 奇}}\)。对每个奇整数 \(3\le q\le J/(2s_*)\)，全部非平凡角色的均值绝对值至多 \(Ce^{-\xi J}\)。用 \(2{\bf1}_{m\ {\rm 奇}}=1-(-1)^m\) 展开，\(l/q\) 及 \(l/q+1/2\) 都非整，分母至多 \(2q\)。在 \(\mathcal H_J\) 上应用 EX13a，带外用上段非零标记估计，归一分母为 \(M_J(1+O(e^{-\xi J}))/2\)。

故即使只从同一普通墙律的 \(\Phi_J\) 读动量，也有 EX3 三式，将 \(T\) 换为 \(J\)。§5 的选点允许只取奇分母，\([2x,3x]\) 仍有正比例多节点。每个固定 \(V>0\) 的截断都在动量谱上作，不能只从 \(m\bmod q\) 的一个边缘恢复。这个版本不要求预知 \(h_n,\mathcal H_J\) 或选峰，也不要求 \(X_n\) 发散。比如，若在一条预定的 \(J_n\to\infty\) 上，奇动量截断的第一项和趋于无穷（分母为零的层以无穷计），则不存在 \(A_n(x)\) 有共同正下端的子列。于是由 EX11 与普通 S1，在 L1 的全部接口下可得严格有限初值。该速度尚未从原作用证明。


**逐个非零余类也成立。** 令 \(r\ge2,\ 1\le b<r\)，用 \(S_{J/r}\) 的有限角色投影 \(E_{r,b}\) 从 \(K_J\) 得到 \(m\equiv b\bmod r\) 的振幅，并把振幅按二范数归一。反射只会改变选用的符号。对 \(r\le J/s_*\)，EX13a 和带外估计给
\[
     Z(x,J)\|E_{r,b}K_J\|_{\rm HS}^2
       =\sum_{m_i\equiv b\bmod r} e^{x\mu_i}
       =\frac{M_J}{r}(1+O(e^{-\xi'J})).
\]
于是 EX11a 的 \(1-\mathcal A\) 可改为 \(r\|E_{r,b}K_J\|_{\rm HS}^2\)，EX11b–d 在 \(r\le J/x\) 内仍成立。小 \(A\) 的上端至多多付 \(O(J)\) 因子。这里没有投影到可能含平台的零余类。

在此振幅的动量律上，\(k=(m-b)/r\) 对每个 \(2\le q\le J/(r s_*)\) 模 \(q\) 指数精度均匀。确实 \(k\) 的各余类就是 \(m\bmod rq\) 中相应的一个余类，分母仍在上式的范围。实际动量仍为 \(P=2\pi m/J\)，在 \(s=J/(rq)\) 处 \(e^{isP}=e^{2\pi i b/(rq)}e^{2\pi i k/q}\)。故只要 \(J/r\to\infty\)，EX2 的常数 \(\pi^2/s_*^2\) 也保留，EX3 用时间参数 \(J/r\)，包括截断高度 \(VJ/r\)，常数对这些 \(r,b\) 统一。任一固定 \(r\) 时可以仍用时间参数 \(J\)，在 EX3 首式改用截断常数 \(rV\) 和 §5 末尾给出的固定倍阶数，再用 §6。取 \(r=2,b=1\) 就使 \(\Phi_J\) 除了全阶费用外也有 EX2 的同一严格常数。


### 4.8　把实际平移缩到更短，或只比两个位移

写 \(d_J(r)=1-\mathcal A_J(r/J)\)，\(0\le r\le J\)，仍取 \(x=4\)。先考虑任意 \(r=J/(2k)\)，\(k\) 为正整数。由二范数三角不等式和酉性，
\[
 d_J(r)\ \ge\ k^{-2}d_J(J/2).
\]
上端由 EX13b 的非零标记热和给出。故在 \(\log k=o(J)\) 时，EX11b–e 的整尾增长率和判据都可用这个 \(r\) 代替半周，第二项判别不变。允许 \(r\) 以任意次幂变小。§3.5 的误差上端多付 \(2\log k/J\)。

以下在 \(A_n(x)\ge a_*>0\) 的子列上，给同一只普通盒的**两个位移之比**。取整数 \(Q=Q_J\to\infty\)，令 \(r_J=J/Q\to r>0\)。还要求每个固定正整数最终都整除 \(Q\)。可以先选 \(L\to\infty,\ L!=o(J)\)，再把 \(J/r\) 舍到最近的 \(L!\) 倍。令 \(k=\lceil s_*/r\rceil\)。若 \(k r=s_*\)，将 \(Q\) 向下舍。则
\[
 \boxed{\qquad
     \liminf\frac{d_J(r_J)}{d_J(J/2)}
               \ge 1-\cos\frac{\pi}{k+1} .
 \qquad}                                                         \tag{EX13f}
\]
例如 \(r=x/2\) 的右侧至少为 \(1/2\)。证明取 \(\nu_J\) 下 \(e^{ir_JP}\) 的任意圆周极限。对每个固定 \(j\ge k\)，相位第 \(j\) 次幂的期望按 EX13a 趋零，因为 \(Q/j\le J/s_*\) 是整数。极限的首项模由 SH11c 的三角多项式比较给出。分子只保留 \(\mathcal H_J\)，分母用 EX13a 即得结论。对任意给定的 \(r>0\) 可预先向下舍，且可把右侧的 \(k\) 改成较大的 \(\lceil x/r\rceil\)，不用预知 \(a_*\)。

还有 \(r_J\to0\) 的版本。选 \(M_J',N_J'\to\infty\) 为整数，都能被每个固定正整数最终整除，且 \(J/M_J'\to1\)。取 \(Q=M_J'N_J'\)，\(r_J=J/Q\)。可以令 \(N_J'\) 任意慢地趋于无穷，也可非常快。则
\[
 \boxed{\quad
     \liminf\frac{d_J(r_J)}{r_J^2\,d_J(J/2)}
             \ge \frac{\pi^2}{2s_*^2}>\frac{\pi^2}{2x^2}.
 \quad}                                                           \tag{EX13g}
\]
把 \(\nu_J\) 的动量折回到 \([-\pi/r_J,\pi/r_J)\)，记为 \(P'\)。若左边有界，因 \(1-\cos v\ge 2v^2/\pi^2\) 于 \(|v|\le\pi\)，有 \(E_{\nu_J}(P')^2=O(1)\)。对每个正有理数 \(a/b>s_*\)，令 \(q=M_J'b/a\)。此时 \(q\) 最终为整数，\(Q/q=N_J'a/b\) 亦然。因此在 \(J/q\to a/b\) 的实节点，折回前后的特征函数值**完全相同**。按 EX13a 取极限，用稠密性和一致 Lipschitz 即得极限特征函数在 \(|s|\ge s_*\) 为零。按 §4.2，极限律有二阶矩至少 \(\pi^2/s_*^2\)。将 \((1-\cos(r_J P'))/r_J^2\) 先在紧段取极限，再逐段放开即可。没有从未折回动量的二阶矩下端直接推小步长的下端。

测 EX13g 不必让首指数和热秩先收敛。例如在整尾的上述预置形状上，该比的上极限若至多为 \(\pi^2/(2x^2)\)，则不能有 \(A_n(x)\) 具正下端的子列，按 EX11 和 L1 即给严格初值。分母为零的层在这项充分检验中可按比值零处理，因为在每条正首指数子列上分母最终严格正。


### 4.9　只动一个原格步，平方损失保留导数的完整系数

这一次把位移缩小放在**逐层原限内**。记 \(\delta\) 为原格步长除以 \(u_n\)，周长 \(N\delta\to J\)。以 \(G_\delta\) 记 §3.3 第一项中只移一个原格步的最优获益。以方括号 \([\,\cdot\,]_-\) 表示固定物理层先加细再扩盒时的逐次下极限。则
\[
 \boxed{\quad
 [G_\delta/\delta^2]_-\ \ge\
       \frac{1}{Z(x,J)}
            \sum_i\left(\frac{2\pi m_i}{J}\right)^2 e^{x\mu_i(J)} .
 \quad}                                                           \tag{EX13h}
\]
直接用 \(g\ge1-F\) 只给一半的系数。这里不假设原格的动量二阶矩有原极限，也不要求非负核逐点有固定下端。

**有限循环证明。** 固定一个预置整数 \(Q_0\ge2\)，先沿 \(Q_0\mid N\) 的共同整格对齐。对任一非负实列 \(u_j\) 在 \(N\) 循环上取 \(N^{-1}\sum_j u_j^2=1\)，记正交 Fourier 系数为 \(\widehat u_m=N^{-1}\sum_j u_je^{-2\pi i m j/N}\)。写 \(b_{Q_0}(m)=\min_{k\in\mathbb Z}|m-kQ_0|\)。对所有这类列一致有
\[
 D_\delta(u):=\frac{1}{2N\delta^2}
      \sum_j \frac{(u_{j+1}^2-u_j^2)^2}{u_{j+1}^2+u_j^2}
     \ \ge\
   \sum_{m\bmod N}\left(\frac{2\pi b_{Q_0}(m)}{J}\right)^2
               |\widehat u_m|^2-o_{Q_0,J}(1).
\]
右边有固定上端，故只需沿 \(D_\delta=O(1)\) 的任意列证明。此时
\(\sum_j |u_{j+1}-u_j|^2\le 2N\delta^2 D_\delta=O(1/N)\)，最大单次跳动也趋零。固定 \(\eta>0\)，令 \(v_j=(u_j-\eta)_+\)。在 \(v_{j+1}\ne v_j\) 的边，至少一端的 \(u\) 大于 \(\eta\)，于是
\[
 \frac{(u_{j+1}+u_j)^2}{2(u_{j+1}^2+u_j^2)}
 =1-\frac{(u_{j+1}-u_j)^2}{2(u_{j+1}^2+u_j^2)}=1-o(1)
\]
一致。截断不放大差值，故
\[
 D_\delta(u)\ge(1-o(1))\sum_{m\bmod N}
             \frac{4\sin^2(\pi m/N)}{\delta^2}|\widehat v_m|^2 .
\]
模 \(N\) 的最小绝对值代表不小于 \(b_{Q_0}(m)\)。正弦在半段单调，后者至多 \(Q_0/2\)，故频率因子以下端
\((2\pi b_{Q_0}(m)/J)^2-o(1)\) 代入即可。对有界乘子将 \(v\) 换回 \(u\) 只损 \(O_{Q_0,J}(\eta)\)，再送 \(\eta\downarrow0\)。若列未归一，误差乘该列的平均平方。

在每个墙记录对上取 \(u_j=K_J(a,S^j b)\)。用第二墙 Haar 的平移不变性积分，左侧正是 \(G_\delta/\delta^2\)，总误差只乘一。右侧按模 \(Q_0\) 求和后的权是步数 \(N/Q_0\) 平移的有限角色振幅平方，原限由 \(Q_0\) 个真实缝迹决定。因此得到右侧把 \(m_i\) 换为 \(b_{Q_0}(m_i)\) 的版本。再令 \(Q_0\to\infty\) 用非负项下极限。沿原历史取被平移方向 \(N\) 偶数的格点逼近，先固定本物理层与 \(Q_0\) 过原限，最后才送 \(Q_0\to\infty\)。若 \(Q_0\nmid N\)，可在循环不等式中改用频率乘子
\[
     (2\pi m/J)^2{\bf1}_{|m|\le Q_0}
\]
作用于模 \(N\) 的主整数代表。上面的证明不变。固定 \(Q_0\) 时，积分后这些有限频率的权可由 [#87 ALIAS](../../2026-12-13/physical-shift87/ALIAS.md) 和 [READOUT](../../2026-12-13/physical-shift87/READOUT.md) 的逐固定物理盒标记取限。只对固定盒用热尾截断。这样 EX13h 也可沿原网格逐次取下极限。

在正首指数子列及任意 \(J\to\infty\) 上，EX13h、EX13a 和 EX2 给
\[
    \liminf\frac{[G_\delta/\delta^2]_-}{d_J(J/2)}
       \ge \frac{\pi^2}{s_*^2}>\frac{\pi^2}{x^2}.
\]
若分母改为 §3.3 第一项的半周获益逐次上极限，右边除以二仍成立，由 \(g\le2(1-F)\) 即得。整尾上极限若分别至多为 \(\pi^2/x^2\)、\(\pi^2/(2x^2)\)，仍然能按 EX11 接回严格初值。无须选峰或估计秩。零分母的约定同 §4.8。相应的单步亲和度亏量除以 \(\delta^2\) 时 EX13h 右端直接乘 \(1/2\)，可用 \(2(1-F)\ge g\) 得到。未由任何有限差的小量自动得出所需的真实上端。


### 4.10　稀疏子列上的有界动量检验

现在专用 §3.4 的长边条件和 P1 前提。以 \(\pi_J^{\rm th}\) 表示完整 \(e^{x\mu_i(J)}/Z(x,J)\) 热概率，无须挑能量窗或标记扇区。若无严格有限初值，对每个固定正整数 \(k\) 有
\[
 \boxed{\qquad
    \liminf E_{\pi_J^{\rm th}}\min\{|P|,2k/x\}^2
       \ \ge\ \frac{2k^2}{x^2}\left(1-\cos\frac{\pi}{k+1}\right).
 \qquad}                                                         \tag{EX13i}
\]
固定 \(r>x/k\)，在 EX13f 的证明中取 \(r_J\to r\)。对所有固定 \(j\ge k\)，\(jr_J\ge\beta x\) 最终成立，\(\beta>1\) 可取足够靠近一。因此用 EX11f 直接对完整热概率取圆周极限，得到
\(\liminf E(1-\cos(r_JP))\ge1-\cos(\pi/(k+1))\)。因 \(r_J\ge x/k\)，
\(1-\cos(r_JP)\le (r_J^2/2)\min\{|P|,2k/x\}^2\)。送 \(r\downarrow x/k\) 即得。原格只需对每层有限盒读有上限的动量，按 §4.9 的标记接口取值。

例如取 \(J=n,\ x=4,\ k=2\)，无严格初值要求
\[
             \liminf E_{\pi_J^{\rm th}}\min\{P^2,1\}\ge1/4 .
\]
若截断高度 \(V_J\to\infty\) 任意慢，则把 EX13i 对每个固定 \(k\) 使用后送 \(k\to\infty\)，得 \(\liminf E\min\{|P|,V_J\}^2\ge\pi^2/x^2\)。同样由 EX13h，\(\liminf[G_\delta/\delta^2]_-\ge\pi^2/x^2\)。任何一项严格低于相应门槛，即使只沿一条无穷子列，也够回传。不等号在这里须严格，因为 P1 允许 \(A_n(x)\to0\) 的子列，未得到与这些层无关的 \(s_*<x\)。


### 4.11　有界动量的更强下端与任意移动区间

EX13i 不必只用一个 Fourier 系数。以下令 \(a=x\) 时用 §4.10 的完整热概率和全部前提，令 \(a=s_*\) 时用 EX13a 的 \(\nu_J\) 或峰上的 EX13 归一振幅动量律。两种情况均有下述比较。任取固定 \(V>0\) 及逐层任意实数 \(c_J\)，定义
\[
 f_0(p)={\bf1}_{|p|\le V},\qquad
 f_2(p)=(1-p^2/V^2)_+,\qquad
 H_i(t)=\frac1{2\pi}\int f_i(p)e^{ipt}\,dp .
\]
核 \(H_i\) 连续、实且偶。记 \(L_i(a,V)\) 为 \(L^2[0,a]\) 上核 \(H_i(u-v)\) 的最大特征值。则
\[
 \boxed{\qquad
       \limsup E f_i(P-c_J)\le L_i(a,V)<1
                       \qquad(i=0,2).
 \qquad}                                                         \tag{EX13j}
\]
因此每个固定宽度的动量区间，即使中心随层逃到无穷，都至少漏掉固定正质量。取 \(i=2\)，又得截断二阶矩下端 \(V^2(1-L_2(a,V))\)，允许绕任意中心计算。不要求整份动量律紧。在 §4.7 的非零余类律上，当 \(J/r\to\infty\) 时同样可用 \(a=s_*\)，按该节把节点的长度改成 \(J/r\)。

**证明。** 固定整数 \(k\) 足够大使 \(r=a/k<\pi/V\)。先把 \(r\) 轻微放大成 \(r'>r\)，仍有 \(r'V<\pi\)。用 §4.8 的取整让 \(r_J\to r'\)，对圆周相位 \(e^{ir_J(P-c_J)}\) 取弱极限。其所有 \(|j|\ge k\) 的 Fourier 系数为零，乘中心相位不改模。故极限律有非负三角多项式密度，按 SH11c 的根配对证明可写成
\(\left|\sum_{j=0}^{k-1}b_j e^{ijv}\right|^2dv/(2\pi)\)，其中 \(\sum |b_j|^2=1\)。原实轴上的 \(f_i(P-c_J)\) 不超过将相位折到 \([-\pi,\pi)\) 后的 \(f_i(v/r_J)\)。取极限使用圆周密度无原子，\(i=0\) 的两个端点也不影响。于是
\[
      \limsup E f_i(P-c_J)
       \le\lambda_{\max}
             \big[(r' H_i((j-l)r'))_{0\le j,l<k}\big] .
\]
有限矩阵连续，送 \(r'\downarrow r\)。每个这样的 \(k\) 单独就给一条上端。再让 \(k\to\infty\)，把矩阵作为 \([0,a]\) 上等长 \(k\) 格的分段常值核算子，有限矩阵正是归一格指示下的矩阵。由 \(H_i\) 在紧段上一致连续，核在平方积分范数收敛，得到 EX13j 的第一项。

积分算子紧且正半定，单位向量 \(b\) 的二次型是
\(\int f_i(p)|\int_0^a b(u)e^{ipu}du|^2 dp/(2\pi)\)。由 Plancherel 至多为一。若达到一，内层整函数在带外全为零，故 \(b=0\)，矛盾。正最大值由紧性达到，因而严格小于一。还可得 \(L_i(a,V)\) 随 \(a\) 严格增加。若增大区间而最大值不变，原最大向量补零后仍为最大向量。其卷积像在新增区间为零，而像是整函数，只能恒零。于是正首指数分支获得的 \(s_*<x\) 也给每一固定 \(V\) 的严格改进。

**可手算的门槛。** 在 §4.10 取 \(J=n,\ x=4,\ V=1,\ k=2,\ r=2\)。用
\(H_2(0)=2/(3\pi)\)，\(H_2(t)=2(\sin t-t\cos t)/(\pi t^3)\) 于 \(t\ne0\)，得
\[
 \boxed{\quad
   \liminf E_{\pi_J^{\rm th}}\min\{(P-c_J)^2,1\}
       \ge 1-\frac4{3\pi}-\frac{\sin2-2\cos2}{2\pi}>0.298 .
 \quad}                                                          \tag{EX13k}
\]
最后严格数值可由交错级数和 \(3.14159<\pi\) 核对。这里只用了两阶矩阵。右侧仍未用真实共同条件桥，不能由这些下端单独否定大平台。


**这个截断量的实节点最优常数。** 仍取 \(x=4,\ V=1\)。EX13j 给的是
\[
 \boxed{\quad
  0.32619217904959758 < 1-L_2(4,1) < 0.32619217904959759 .
 \quad}                                                           \tag{EX13l}
\]
这两个严格有理界在附带程序中按下述有限证书复算。核 \(H_2(t)\) 在 \(|t|\le4\) 严格正，因为 \(\sin t-t\cos t\) 在 \(0<t\le\pi\) 增加，在 \(\pi\le t\le4\) 减少且末值严格正。故最大特征向量可取非负，可对任一严格正试函数 \(u\) 检验上下界 \(\lambda_-u\le H_2 u\le\lambda_+u\)，乘该非负特征向量积分即可。

把区间换成 \(s\in[-1,1]\)，\(u(s)=\sum_j b_j s^{2j}\)。在程序中 \(b_0=10^{18}\)，其余 11 个有符号整数写在函数 window_certificate 中。它们只用作试函数，可由卷积迭代后取整选得。令 \(b_j=0\) 于 \(j>11\)，\(m_*=b_0-\sum_{j>0}|b_j|>0\)。经变量变换的算子核为
\[
 2H_2(2s-2t)=\frac4\pi
      \sum_{r=0}^\infty
       \frac{(-4)^r(s-t)^{2r}}{(2r)!(2r+1)(2r+3)} .
\]
从 \(r=1\) 起后项模与前项模之比至多 \(16/[(2r+2)(2r+5)]<1\)。截到 \(m=14,15\) 是上、下端。将 \(\pi\) 分别换为有理下、上端 \(\pi_\mp\)，上端仍上控，下端即使出现负值也仍下控，因为实核为正。用 \(\pi=16\arctan(1/5)-4\arctan(1/239)\) 的交错和夹住 \(\pi\)，恒等式由正切加法和所在象限得到。截断核作用在 \(u\) 上所得 \(s^{2j}\) 系数为
\[
 c_j=\frac4{\pi_\mp}\sum_{r=j}^m
      \frac{(-4)^r{2r\choose2j}}{(2r)!(2r+1)(2r+3)}
                  \sum_l\frac{2b_l}{2r-2j+2l+1}.
\]
因此对应的上下端为
\[
     c_0/b_0\ \pm\ m_*^{-1}\sum_{j=1}^m |c_j-b_j c_0/b_0| .
\]
两次用整数分数运算即得 EX13l。由此，§4.10 的单个有界读数在 \(J=n\) 上只要有一条无穷子列的上端不超过 \(0.32619217904959758\)，就能回传。这样的实物上端尚未证明。

常数 \(1-L_2(4,1)\) 在只用实节点和非负振幅时不能提升。将上面的非负最大向量在 \([0,4]\) 外补零，周期化到 \(J>8\) 的圆，按 §7 取其归一平移动量。自相关在离 \(J\mathbb Z\) 至少四处为零。取 \(c_J=0\) 时 \(E f_2(P)\) 是紧区间的 Fourier 平方积分 Riemann 和，趋于 \(L_2(4,1)\)。这还只是一份平移表示和非负振幅，未给斜谱、全热时间、条件桥或真实作用。若已有严格 \(s_*<4\)，则用 \(L_2(s_*,1)\) 能取得更强下端。


### 4.12　任意慢长边上只读半周和有限个墙内频率

这个版本不加 P1。记 \(c_\sharp=1-L_2(4,1)\)。在 §4.7 的奇振幅 \(\Phi_J\) 上读
\[
 \begin{split}
 \mathcal C_n(J)
   &=E_{\Phi_J}\min\{P^2,1\}\\
   &=1-
   \frac{2\sum_{m\ {\rm 奇},\ |m|\le J/(2\pi)}
              (1-4\pi^2m^2/J^2)\|\Pi_m K_J\|_{\rm HS}^2}
        {1-\mathcal A_J(1/2)} ,
 \end{split}
\]
其中 \(\Pi_m\) 为第二墙上的整数频率投影，分母为零时置 \(\mathcal C_n=0\)。分子只涉及有限个标记，按 §4.9 在每一层固定后读其原限，求标记投影仍可能需要整圈原格平移。对预定任意 \(J_n\to\infty\)，
\[
 \boxed{\quad
 \limsup_n \mathcal C_n(J_n)\le c_\sharp
       \quad\Longrightarrow\quad b_n^{\rm cube}\to0 .
 \quad}                                                           \tag{EX13m}
\]
确实若有 \(A_n(x)\ge a_*>0\) 的子列，§4.7 用 \(r=2,\ b=1\) 使 EX13j 的节点论证适用于 \(\Phi_J\)，取 \(a=s_*<x\)，得到该子列的下极限至少为 \(1-L_2(s_*,1)>c_\sharp\)。反证后用 EX11。分母即使远小于一，也是在同一只盒上比较。若只为排除无界热秩，有界性检验可沿 S5 的纪录候选列作。

当 \(J_n\) 满足 \(\log h_n=o(J_n)\) 时，EX13m 的 \(\mathcal C_n\) 可直接改成**完整** \(E_{\pi_J^{\rm th}}\min\{P^2,1\}\)。在 \(A_n(x)\ge a_*>0\) 的子列上，§4.6 的二差及带外界给
\[
 M_J=Z(J,x)-h_n+O(e^{J(A_n(x)-b)})
\]
于某个 \(b>0\)。因为对 \(x+\ell_0,x+2\ell_0\) 的两份迹先各减去 \(h_n\)，用负斜率支付。故 \(\pi_J^{\rm th}\) 与 \(\nu_J\) 的 TV 指数小。特别 \(J=n\) 时，若只是要整尾上极限通过 \(c_\sharp\)，可不用 P1。只检验一条稀疏子列时仍用 §4.10 的 P1 与严格小于 \(c_\sharp\) 的上端。两个判据的量词和等号位置不同。


## 5　一段指数小的剪切节点怎样限制所有矩

本节只用某个 \(0<a_1<a_2<\infty,\ b>0\) 及
\[
  |E e^{i(T/q)P}|\le e^{-bT}
  \qquad (T/a_2\le q\le T/a_1,\ q\in\mathbb N).                   \tag{EX14}
\]
可取 \([a_1,a_2]=[2x,3x]\)。常数前因子并入 \(b\)。与 SH11d 的单次解析插值不同，下面使用实部，逐次追踪一列导数零点。无需给原动量加上任何矩上端，亦不要求其律对称。

### 5.1　一个有限阶零点估计

设实函数 \(g\in C^n[0,a_2]\)，\(|g(0)|\ge1/2\)，在区间内有 \(n\) 个不同零点，且 \(\sup|g^{(j)}|\le M_j\) 于 \(0\le j\le n\)，\(M_j>0\) 对数凸，\(M_0=2,\ M_1\ge1\)。则
\[
                  \sum_{j=1}^n M_j^{-1/j}\le C(1+a_2).            \tag{EX15}
\]
给出有限阶证明以说明常数和零点数无关。由 Rolle 逐层取相邻零点间的零点，每层取最左一枚，得 \(0<z_0<\cdots<z_{n-1}\le a_2\)，\(g^{(j)}(z_j)=0\)。设 \(z_{-1}=0\)。在 \([z_{j-1},z_j]\) 上置
\[
             H(t)=\max_{j\le k\le n}
                     \frac{|g^{(k)}(t)|}{e^k M_k}.
\]
接点处去掉的项为零，函数连续。起点至少 \(1/4\)，终点至多 \(e^{-n}\)。在 \(H>e^{-q}\) 处，达到最大值的阶数 \(k<q\)。对 \(q\le n\) 用对数凸性，活动各项的变化率绝对值至多
\[
             e (M_{k+1}/M_k)H(t)\le e(M_q/M_{q-1})H(t).
\]
在严格超过阈值的开集内可局部删除第 \(n\) 阶，故有限最大值局部 Lipschitz，此界也控制 \(|(\log H)'|\)。每次从 \(e^{1-q}\) 首次走到 \(e^{-q}\) 至少需 \(M_{q-1}/(eM_q)\) 长度，用 \(q=3,\ldots,n\) 的不交阶段并从内部取端点极限。前两项 \(M_{q-1}/M_q\le2\)。令 \(r_j=M_{j-1}/M_j\)，则
\[
 \sum_{j=1}^n M_j^{-1/j}\le
 \sum_{j=1}^n\Big(\prod_{k=1}^j r_k\Big)^{1/j}
 \le \sum_{j=1}^n\frac e{j^2}\sum_{k=1}^j k r_k
 \le 2e\sum_{k=1}^n r_k .
\]
中间用 \((j!)^{1/j}\ge j/e\) 和算术几何平均。于是 EX15 成立。

### 5.2　先扣掉误差插值，再把大动量放回

以 \(p=\min(|P|,VT)\) 记截断值，\(p_{\rm tail}=\Pr\{|P|\ge VT\}\)，
\[
       R=\min\{bT,-\log p_{\rm tail}\},\qquad -\log0=+\infty .
\]
若 \(R\) 有固定上界且 \(T\) 足够大，则 \(m_k\ge VT e^{-R/k}\) 直接给 EX3 首式。以下取 \(R\) 超过充分大的固定常数。函数
\[
       f(t)=E[{\bf1}_{|P|<VT}\cos(tP)]
\]
在 EX14 的每个节点绝对值至多 \(2e^{-R}\)，且 \(f(0)\ge1-e^{-R}\)。可以选 \(n=\lfloor\delta R\rfloor\) 个节点 \(t_i\)，按序满足
\[
        |t_i-t_j|\ge c_1|i-j|/n,\qquad 0<\delta\ll1 .
\]
因为可在固定比例长的整数 \(q\) 区间等步长取点，\(|(T/q)'|\asymp1/T\)。先使 \(\delta b\) 充分小。令 \(J\) 为 \(f\) 在这些点的实 Lagrange 插值多项式。在到 \([0,a_2]\) 距离至多一的复域，分子每因子至多 \(a_2+1\)，第 \(i\) 项分母至少
\((c_1/n)^{n-1}(i-1)!(n-i)!\)。于是
\[
       |J|\le C_1^n e^{-R}\le e^{-R/2},\qquad
       \sup_{[0,a_2]}|J^{(j)}|\le e^{-R/2} j! .
\]
最后再缩小 \(\delta\)。所得 \(g=f-J\) 有 \(n\) 个精确零点，\(|g(0)|\ge1/2\)。用
\[
         M_j=E p^j+j!,\qquad M_0=2
\]
控制导数。该列是两份正测度相加的矩，第二份为密度 \(e^{-t}\) 的正半轴测度，故对数凸。按 EX15，
\[
                    \sum_{j\le n}\frac1{j+m_j}\le C .              \tag{EX16}
\]
若 \(R=bT\)，其余 \(n<j\le T\) 用 \(1/j\) 求和只付常数。若 \(R<bT\)，则 \(j>n\) 时 \(m_j\ge VT e^{-R/j}\ge VT e^{-1/\delta}\)，代价也有界。这里把截断外的质量放在 \(VT\) 至关重要。

由 \(m_j\) 非减，前 \(k\) 项和至少为
\(\log((k+1+m_k)/(1+m_k))\)。因此 \(m_k\ge c k-1\)。又 EX14 任意一个节点都给 \(m_1\ge c'>0\)，因为 \(1-\cos(tP)\le\min(2,a_2|P|)\le(a_2+2)p\) 于 \(VT\ge1\)。故 \(m_k\ge c''k\) 对所有这些阶成立，EX16 给出 EX3 第一式。证明实际允许把上限换为任一 \(C_*T\)，常数可依赖 \(C_*\)。

## 6　偏置曲线、相对熵和一列检验

置 \(L_T(\gamma)=T\Lambda_T(\gamma)\)。若 \(L_T(\gamma)\le k\)，则用 \(v^k\le(k/(e\gamma))^k e^{\gamma v}\) 于 \(v\ge0\)，有 \(m_k\le2k/\gamma\)。所以
\[
 \int_0^\infty\log_+\frac{T}{1+L_T(\gamma)}\,d\gamma
 \le\int_0^\infty\sum_{k\le\lfloor T\rfloor}
               \frac{{\bf1}_{\{L_T(\gamma)\le k\}}}{k}\,d\gamma
 \le 2\sum_{k\le\lfloor T\rfloor}m_k^{-1}\le C_V .                 \tag{EX17}
\]
第一步是调和和的积分下界，\(L_T=0\) 时从 \(k=1\) 开始。特别对于每个固定 \(\gamma>0\)，有 \(\Lambda_T(\gamma)+1/T\ge e^{-C_V/\gamma}\)，首式同时作用于所有偏置。各 \(\Lambda_T\) 都是 \(V\)-Lipschitz 凸函数，过原点。用 Fatou 可把 EX17 传给任意局部一致极限 \(\Lambda\)，得
\[
    \int_0^1 \log_+(1/\Lambda(\gamma))\,d\gamma<\infty,
       \qquad \gamma\log_+(1/\Lambda(\gamma))\longrightarrow0 .
\]
后一项用被积函数非增。因而即使每个固定正偏置都检验通过，也可能被这一整段检验否定。只有非一致的逐点下端不能代替 EX17。

按 §5， \(m_{\lfloor T\rfloor}\ge cT\)。取 \(0<v_0<c/2\)，将这一阶矩按 \(p<v_0 T\) 和其余两段分开，得 \(\Pr\{p\ge v_0 T\}\ge e^{-C T}\)。在后一个事件再选 \(\sigma=+1\)，相对熵至多 \(CT+\log2\)。该条件律与原律混合，故 \(J_T(u)=\mathcal I_T(u)/u\) 在 \(0<u\le v_0\) 有共同上端 \(\Gamma\)。它非负、非减，因 \(\mathcal I_T\) 凸且在零取零。熵变分给
\[
       \Lambda_T(\gamma)=\sup_v[\gamma v-\mathcal I_T(v)] .
\]
对任意律减去按 \(e^{\gamma\sigma p}\) 倾斜的概率律的相对熵，即可核对这个等号。若 \(0\le\gamma\le J_T(u)\)，所有 \(v\ge u\) 贡献至多零，其余贡献至多 \(\gamma u\)。故
\[
 \begin{aligned}
 \int_{1/T}^{v_0} J_T(u)\,\frac{du}{u}
 &=\int_0^\Gamma\int_{1/T}^{v_0}
                 {\bf1}_{\{\gamma\le J_T(u)\}}\,\frac{du}{u}\,d\gamma\\
 &\le\int_0^\Gamma
          \log_+\!\frac{v_0(1+\Gamma)}{\Lambda_T(\gamma)+1/T}\,d\gamma
 \le C'_V .
 \end{aligned}                                                     \tag{EX18}
\]
这证明 EX3 第三式。特别在 \(T^{-1}\le u<v_0\) 上有 \(J_T(u)\le C'_V/\log(v_0/u)\)。在 \(u<T^{-1}\) 可用单调性。任何点态极限也有可积性，换成 \(u=v_0e^{-w}\) 后对非增函数积分即得 \(J(u)=o(1/\log(1/u))\)。没有声称对任意 \(u=u_T\) 都有后一种小量速度。

**检验的量词。** 例如若同一批错位子律有共同正下端，某个固定 \(V>0\) 上 EX3 三项中任一项无界，便已矛盾。对峰窗 \(\nu\) 的逆否使用要在每条候选高秩高首指数列排除这类共同上端，或沿每条这样的列再取费用发散的子列，然后才可由 S5 排除无界热秩。仅沿一条无关低秩列观测到费用很大，对峰列没有约束。所有不等式对单次选定的 \(V\) 成立，常数可随 \(V\downarrow0\) 恶化。


## 7　实节点与非负振幅能容许多平的偏置

这是对 EX14 推出偏置下界这一步的反查。给定 \(0<\alpha<1\)，置 \(r=1/\alpha>1\)。任取 \(0<\sigma_0<s_*\)，\(V>0\) 固定，\(N=\lceil VT\rceil\)。在实线上取一个中心在零、宽 \(\sigma_0/4\) 的均匀密度，再和以下 \(2N\) 个中心在零的均匀密度卷积，记结果为 \(u_T\)。它们的全宽为
\[
       w_j^+=\frac{c}{j(1+\log j)^r},\qquad
       w_j^-=\frac{c}{j(1+\log(N/j))^r},\qquad 1\le j\le N .
\]
两列宽度之和分别至多 \(C_r c\)。第一列可用积分，第二列按 \(2^{-k-1}N<j\le2^{-k}N\) 分段，每段至多 \(C c(1+k)^{-r}\)。选固定 \(c>0\) 充分小，使总支撑长度不超过 \(\sigma_0\)。将非负 \(u_T\) 周期化到长度 \(T>2\sigma_0\) 的圆，取该圆上归一根密度 \(u_T/\|u_T\|_2\) 的平移动量律
\[
     \Pr\{P=2\pi m/T\}
           =\frac{|\widehat u_T(2\pi m/T)|^2}{T\|u_T\|_2^2},
       \qquad \widehat u_T(p)=\int e^{-ipt}u_T(t)\,dt .
\]
Parseval 给总质量一， \(\|u_T\|_2^2\ge1/\sigma_0\)。特征函数是圆上归一自相关，在平移离 \(T\mathbb Z\) 不小于 \(\sigma_0\) 时恰为零。因此 \(q\le T/s_*\) 的所有非平凡余类测试都为精确零。若在一份额外的独立能量读数上作相同试验，任意能量角色也保留这些精确零点。

记 \(p_*=\min(|p|,VT)\)。若 \(p_*>0\)，有
\[
 |\widehat u_T(p)|^2
 \le \frac{C}{1+p^2}
  \exp\!\left[
       -c_1\frac{p_*}{(1+\log(1+p_*))^r}
       -c_1\frac{p_*}{(1+\log(N/p_*))^r}
       \right].                                                  \tag{EX19}
\]
在零点按连续值。初始密度贡献第一因子。每个宽 \(w\) 的因子是
\(\sin(pw/2)/(pw/2)\)，在 \(|p|w\ge4\) 时模至多一半。对正号列，取
\(j\le a p_* /(1+\log(1+p_*))^r\)，\(a\) 充分小即满足。对负号列设 \(b=1+\log(N/p_*)\)，取
\[
     \frac{a p_*}{2 b^r}\le j\le\frac{a p_*}{b^r}.
\]
则 \(1+\log(N/j)\le b+\log(2/a)+r\log b\le C_{a,r} b\)。因为
\(a(1+\log(2/a)+r)^r\to0\)，可使 \(|p|w_j^-\ge4\)。两个计数取整只损固定常数，得到 EX19。

由第一指数项，所有 \(k\ge1\) 有
\[
             (E p_*^k)^{1/k}\le C_r' k(1+\log(1+k))^r.             \tag{EX20}
\]
确实 \(\sum_m[T(1+(2\pi m/T)^2)]^{-1}\) 有统一上端。余下取上确界。若 \(p_*=k(1+\log(1+k))^r v,\ v\ge1\)，则第一指数的正损失至少 \(c_r k v/(1+\log v)^r\)，吸收 \(v^k\) 只需固定常数的 \(k\) 次幂。 \(v\le1\) 直接成立。

由第二指数项，对 \(0<\gamma\) 充分小，取 \(z=p_*/T\le V\)，
\[
 \begin{split}
 \Lambda_T(\gamma)
 &\le \frac{C}{T}
     +\sup_{0<z\le V}
       \left[\gamma z-\frac{c_1 z}{(1+\log(2V/z))^r}\right]\\
 &\le \frac{C}{T}+C\gamma\exp[-c_2/\gamma^\alpha].
 \end{split}                                                       \tag{EX21}
\]
第二步只保留括号正的 \(z\)。由 EX17，每个局部一致偏置极限仍在正半轴严格正。EX21 表明不能从这些节点推出小偏置的任何固定幂下界。取 \(\gamma=c_3/(1+\log(1/u))^r\) 且 \(c_3>0\) 充分小，在每个固定小 \(u>0\) 上还得
\[
               \liminf_T \mathcal I_T(u)\ge
                             \frac{c_3 u}{2(1+\log(1/u))^r}.
\]
用 \(\mathcal I_T(u)\ge\gamma u-\Lambda_T(\gamma)\) 即可。这说明 EX18 的对数边界只用节点时不能再强加固定的正幂改进。反查只给一个平移表示及非负根密度。没有同时构造 \(Z\) 的全部热时间、两轴转移、整数能级与同一局部 Wilson 作用。尤其不能把 EX21 当成四维热压的上界。

## 8　物理适用范围、控制和复算

1. **三色紧 \(U(1)\) 与 Maxwell。** 沿用 [#106 分色控制](../../2026-12-14/physical-neutral106/CONTROLS.md)。本页的实换基和差分使用正热迹及整数标记，未见到非交换作用的专属符号。三色 Maxwell 的非零横向振子在固定形状放大时无量纲频率不随总尺度变化，物理能量可按倒长度趋零。固定旁观长度再伸长一边，非零旁观动量可有固定能量下端，零旁观通道仍允许小纵动量。这里的 \(8u_n,32u_n\) 均在放大。紧圆群的通量、零模和裸时钟需另行核查，不能由振子替代。
2. **四维共形。** 固定形状的精确尺度不变表容许 \(X\) 有界、首指数保持正值。满足几何前提时 EX8 与这种行为相容。高秩分支排除本身不处理此种情形。EX11 回传需要整尾趋零及 [L1](../physical-scaling115/CLOSE.md) 的实表和相接口。
3. **有限热临界。** 平台、热容峰和狭窄交换窗口可以发生在有限热圆。这里 \(T\asymp\log h\) 的判别与 §3 固定层先读首指数的长圆有不同量词。动量 \(P\) 属于沿 \(x\) 转移的切向平移。没有将偏置曲率、条件热浴的慢谱或有限温度临界长度充作指定相的转移质量。[双转移](../../2026-12-14/physical-double109/README.md)、[#114 boost](../physical-boost114/README.md) 的实旋转或复角换轴仍需各自前提。

**尚缺的输入。** 未证 \(G_n\to0\)，没有从真实条件桥给 EX3 的反向费用，也未排除持续正错位或全部无界平台。EX8–EX11 可以先用原轴与斜轴两条无缝表检验。EX11d–e、EX13g–i 及 EX13m 只用普通盒的对径两墙或其整数标记。EX12a–c 及 EX3 可在同一负谱上，EX13 及 EX3 可在同一正质量错位场的根密度上检验。后两种概率空间分开使用。若采用 [SH32–34 的两轴高斯对照](../physical-shape127/README.md)，其正的二次偏置主项与 EX17 相容，该对照仍缺实际共同条件桥。

在项目根只读复算

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-excess128/check.py
~~~

只用 Python 标准库及本目录原稿。在完整项目中另查文内相对链接是否存在。不联网，不写入。程序核查同面积基变换及斜面密度、同盒核的谱权重与两个判别、差分多项式的系数与尾部、有限正谱滤波、有限阶零点和矩不等式、能量余类读数、单格步截断、截断偏置与熵变分、反查卷积的有限圆模型。EX13l 的区间证书完全用整数和分数。其他有限测试用于发现常数、符号、归一和限序误读，不构成物理输入或无限极限的验证。

