# 多带分票与逐号能量

2026-12-17。沿[原输入](../physical-stride168/INPUT.md)及 [EX96](../physical-press169/TRIPLE.md)。下文的上界在原号上成立。若要优于 \(1/\log X\) 的一致速率，还须查一份**原圆的多带读数**。只测原短号即可用 NS8。再测两层平切后验，有更强的 NS9。没有假定另加均匀混合、逐场正则性或换轴同号。

## 1　原圆的二值表

令 \(q>1\) 固定，选整数 \(r>2q\)，令 \(\theta=1-2q/r\in(0,1)\)（这里的指数与桥参数无关），固定带数 \(m\ge 2r+1\)。例如 \(q=2,r=5,m=21\)。这里 \(m\) 是带数，\(M=X+O(1)\) 是原号数。物理前缀先定这些常数。按 [B11–12](../physical-bands140/README.md) 的同一两端函数，令 \(t_h\) 为 \((h-1)L/m\) 最近整数，在 \(t_h\pm\lfloor L/(10m)\rfloor\) 读第 \(h\) 个号。记
\[
 I_j={\bf1}_{A=j},\quad b_{hj}={\bf1}_{A_h=j},\quad
 b_j=(b_{1j},\ldots,b_{mj}),\qquad S_j=|b_j|_1 .
\]
\(I_j\) 仍在原 \(\pm L/8\) 两片。每处平切取
\[
 \mathcal K=[L/(5m),3L/(10m)]\cap\mathbb Z,\quad n=|\mathcal K|,
 \quad i=\min\mathcal K,\quad o=\max\mathcal K+1.
\]
整段 \([t_h-o,t_h+o]\) 含源、全部切口和两臂原边。段长 \(s=2o/L\)，隙均为固定正宽，\(n\asymp_m L\)。\(W_s\) 用完整 Gauss 的实际核，\(V=W_{1-s}\)。按 [B1](../physical-bands140/README.md) 固定 \(m\) 后，\(\|W_s-V\|_{\rm HS}^2\le C_m\)，各空隙核算子范数有统一上端。

定义
\[
 \begin{split}
 d_j&=\sum_h E|b_{hj}-I_j|^2+\sum_{h<l}E|b_{hj}-b_{lj}|^2\\
    &\quad + E|I'_j-I_j|^2 + E_{\tau,U}|I_j\circ\tau-I_j|^2,\\
 \delta_j&=M^{-1}+ Xd_j+
  \sum_h\iint (W_s-V)^2 E[B^0_{hj}\mid U_{t_h-o},U_{t_h+o}],\\
 B^0_{hj}&=b_{hj}.
 \end{split}                                                     \tag{NS3}
\]
这里 \(I'_j\) 为半周期移位，\(\tau\) 为均匀全格平移。 \(\pi_{hj}\) 由 [NS1](AUDIT.md) 取内源 \(b_{hj}\)，\(E_*\) 给原场后平均本带的层、桥参数和噪声。积分用原片核测度。\(B^0\) 与稍后的斜率选择无关。由于 \(\sum_j B^0_{hj}=1\)，[FO1](../physical-fisher159/README.md) 与 B12 给
\[
             \sum_j\delta_j\le C_m .                              \tag{NS4}
\]
可免算 NS3 的核差，接下来的整表不等式只须其和有界。逐号决定保留哪些号时仍用 NS3。若将短号换为另一种可读内号，须重新核对 NS4。

## 2　只用原短号的条件

对 \(j\) 固定，候选表 \(f:\{0,1\}^m\to[0,1]\) 在 \(|b|_1\le r\) 时为零，\(|b|_1\ge m-r\) 时为一。令 \(c\) 是除 \(h\) 外的 \(m-1\) 位，记
\[
 \Delta_h f(c)=f(1_h,c)-f(0_h,c),\quad
 M_h(f,c)=\max_{d_{\rm Ham}(c',c)<r}|\Delta_h f(c')|.
\]
定义非负数
\[
 \begin{split}
 w_{hj}(c)&=X\,\Pr\{b_{hj}=1,\ b_{-h,j}=c\},\\
 B_j&=\min_f\sum_{h,c}w_{hj}(c)M_h(f,c)^2,\qquad B=\sum_j B_j .
 \end{split}                                                       \tag{NS5}
\]
最大值保留另外 \(r-1\) 处误判。若所有位为一，外面改动不足 \(r\) 位时改第 \(h\) 位也不离开常值区，故此项代价为零。所有位为零则第一行概率不含该事件。因此 \(B_j\le C_m X d_j\)，\(B=O_m(1)\)。不需要每个 \(j\) 用相同的表。

简单的票数版取 \(k=r+1,\ldots,m-r\)，记
\[
 W_{jk}=X E[S_j{\bf1}_{|S_j-k|<r}],\qquad
 B_j\le\left(\sum_{k=r+1}^{m-r}W_{jk}^{-1}\right)^{-1}
         \le \min_k W_{jk}.                                    \tag{NS6}
\]
若有零项，即取整个上界为零。证明令 \(f(b)=\sum_{k\le |b|_1}v_k\)，只在上述范围有增量，\(v_k\ge0,\sum v_k=1\)。当 \(b_h=1\)，相应的 \(M_h^2\le\sum_{|k-|b|_1|<r}v_k^2\)。求和后优化 \(\sum W_{jk}v_k^2\) 即得。例取 \(m=4r+1,k=2r+1\)，则非零事件至少有 \(r+2\) 个该号，至少有 \(r+1\) 个异号。异号之间无需彼此相同。

这些概率可以直接用真实传递复算。短源两片距为 \(d=2\lfloor L/(10m)\rfloor/L\)，令 \(H_j=W_d\circ{\bf1}_{a=j}\)，\(H_{\neg j}=W_d\circ{\bf1}_{a\ne j}\)，用原函数 \(a\)，空隙 \(g_h=(t_{h+1}-t_h)/L-d\) 按循环升序。则
\[
 E z^{S_j}=X_{\rm cir}^{-1}\operatorname{Tr}
              \prod_{h=1}^m \big[(H_{\neg j}+zH_j) W_{g_h}\big].
                                                                    \tag{NS7}
\]
每个系数均由真实的非负环权给出。逐带用不同的变量可读 NS5 的每个格子。不要求 \(H_j\) 正半定或与空隙对易。

**整表结论。** 令 \(Y_R=\min(E_0,X/R)\)，\(E_0=XL^2H_0\)，原硬号的能量为 \(\mathcal M_R=\sum_j\langle I_j,Y_R I_j\rangle\)。对所有 \(R\ge2\) 同时有
\[
 \boxed{\begin{aligned}
  \mathcal M_R &\le C_{m,q}\left(\frac{B}{\log R}+R^{-1+1/q}\right),\\
  p(T) &\le C_{m,q} T\left(\frac{B}{\log(XT)}+(XT)^{-1+1/q}\right)
                                \qquad(XT\ge2).
 \end{aligned}}                                                   \tag{NS8}
\]
\(p(T)\) 是原辅助扩散走 \(T XL^2\) 的平稳错号概率。若 \(B=O(X^{-\sigma})\)，本批就有 \(p_*=O(X^{-\sigma}/\log X+X^{-1+1/q})\)。例如 \(q=2,r=5,m=21,k=11\)，只要
\[
 \Pr\{\exists j:\ 7\le S_j\le15\}=O(X^{-3/2})
\]
便有 \(p_*=O(X^{-1/2})\)，因 \(\sum_j S_j=m\)。\(B=o(1)\) 已给 \(p_*=o(1/\log X)\)。\(q\) 可以预先取得任意大，变动 \(q\) 后须重新检查所用的带数与读数。这里未证 Wilson 律满足这些小量条件。

## 3　真实铰链的加强与同一批原坐标

以下只在 \(\delta_j\le1\) 读取。考虑第 \(h\) 带外的事件 \(Y_c={\bf1}_{b_{-h,j}=c}\)，令
\[
 D_{hj,c}(t)=X E Y_c[(P_{i,hj}-t)_+-(P_{o,hj}-t)_+].
\]
两份 \(P\) 均只读两张实际空间片，详见 NS1。由 NS1 得 \(0\le D_{hj,c}(t)\le(1-t)w_{hj}(c)\)。置
\[
 \begin{split}
 \varepsilon_j&=\delta_j^\theta/4,\qquad l_j=\log(1/(2\varepsilon_j)),\\
 A_{hj}(t;f)&=(1-t)\delta_j^q+\sum_c D_{hj,c}(t) M_h(f,c)^2,\\
 C_j&=l_j\min_f\sum_h
       \left(\int_{1/2}^{1-\varepsilon_j}
                    \frac{dt}{A_{hj}(t;f)}\right)^{-1}
       \ \le B_j+m\delta_j^q .
 \end{split}                                                       \tag{NS9}
\]
所有分母在固定格上有正下端，两个最小值均在紧集上取得。NS9 比 NS5 多读首末两层的后验，保留铰链差的减项。每个 \(h\) 与 \(j\) 的有效阈值可不同。绝不能把 \(\delta_j^q\) 在固定格上直接丢弃。

设 \(\mathsf A_j=I_j/\sqrt{p_j}\)，\(J\) 为 \(\{\delta_j\le1\}\) 的任意子集。对支撑于 \(J\) 的同一个原系数向量 \(z\)，在每个 \(R>0\) 有
\[
 \boxed{\quad
 \langle\mathsf A z,Y_R\mathsf A z\rangle
 \ \le\ C_{m,q} X\sum_{j\in J}|z_j|^2
           \left(\frac{C_j}{l_j}+\frac{\delta_j}{R}\right).
 \quad}                                                           \tag{NS10}
\]
同一上端用于 \(f_z=Q\mathsf A z\)，\(Q\) 按[原 (55)](../physical-stride168/INPUT.md)，因 \(Q\) 与谱乘子对易。这里和下文 \(C_{m,q}\) 允许变动，\(C_j\) 专指 NS9。对 \(0<d_*\le1\) 有
\[
 \boxed{\quad
 \mathcal M_R\le C_{m,q}\left[
       \frac{1}{Rd_*}
        +\sum_{\delta_j\le d_*}\frac{C_j}{l_j}\right]
 \ \le C_{m,q}\left[\frac{1}{Rd_*}
           +\frac{\sum_{\delta_j\le d_*}B_j+d_*^{q-1}}
                        {\log(2/d_*)}\right].
 \quad}                                                           \tag{NS11}
\]
第一式坏号只用每列能量上端 \(X/R\) 与 \(p_j\le C/X\)。由 NS4，坏号至多 \(C_m/d_*\) 个。末式用 \(l_j=\log2+\theta\log(1/\delta_j)\)。取 \(d_*=R^{-1/q}\) 即得 NS8，第二行由 \(1-e^{-Tx}\le T\min(x,1/T)\) 得到。无需取 \(R\) 后再重选短带或坏号费用表。

另设 \(1\le D\le X\)。只删 \(\delta_j>D/X\) 或 \(B_j>DB/X\) 的原号，共至多 \(C_m X/D\) 个。余下原坐标的同一单位球满足
\[
 \begin{aligned}
 \langle\mathsf A z,Y_R\mathsf A z\rangle
 &\le C_{m,q}\left[
  \frac{D}{R}+\frac{D B+D^q X^{1-q}}{\log(2X/D)}\right],\\
 \|f_z-\mathsf A z\|^2+\|f_z-\mathsf A'z\|^2+
       L^2\|{\cal D}f_z\|^2&\le C_{m,q}D/X .
 \end{aligned}                                                     \tag{NS12}
\]
第二行用 NS10 在 \(R=1\)，再除以 \(X\)。丢掉不变方向的费用用 NS3 中的平移差，\(I'_j\) 同理。两张硬号表逐场之差至多两项。两片可见性直接用 \(\mathsf A z\) 作候选。若 \(D\) 随格增长，保持右端的 \(D\) 因子。以 \(C_j\) 代 \(B_j\) 筛选时可相应采用 NS10 原式。

## 4　NS10 的证明

固定 \(j\) 和表 \(f\)。在第 \(h\) 带取非降函数 \(\psi_h\)，在 \(t\le1/2\) 为零，\(t\ge1-\varepsilon_j\) 为一，中段用
\[
 \psi'_h(t)=
 \frac{ A_{hj}(t;f)^{-1} }{\int_{1/2}^{1-\varepsilon_j} A_{hj}(v;f)^{-1}dv},
 \quad x_{hj}=E_* \psi_h(\pi_{hj}) .
\]
每一格都是有界斜率，斜率不需在格间一致。先证明重复误判的小量。写 \(B_{hj}=|x_{hj}-b_{hj}|^2\)。若 \(b_{hj}=0\)，则 \(B_{hj}=x_{hj}^2\le E_*{\bf1}_{\pi>1/2}\le2 E_*\pi\)。记段两端片为 \(\mathscr P_h\)，由 NS1 的条件独立，\(E[E_*\pi\mid\mathscr P_h]=E[b_{hj}\mid\mathscr P_h]\)，因为段两端都是切口外侧可读的片。因此 \(E[B_{hj}\mid\mathscr P_h]\le3 E[B^0_{hj}\mid\mathscr P_h]\)。这一步也可参看同期[两种内源的核差处理](../physical-einstein170/TABLE.md)。另有
\[
 E B_{hj}\le E\{(1-\pi){\bf1}_{\pi>1/2}
                       +\pi{\bf1}_{1-\pi\ge\varepsilon_j}\}
      \le (2+\varepsilon_j^{-1}) E\pi(1-\pi)
      \le C d_j/\varepsilon_j .                                   \tag{NS13}
\]
第一步用 Jensen 后给 \(Z\)，末步用另一处号在给 \(Z\) 后与内号条件独立。此处 \(x_{hj}\) 是**给原场后**积净所有辅助变量的量。整条带长 \(s\) 固定，故可在同一对端点上对 \(B_{hj}\) 作真实插入，得到 \(K_{hj}\)。不必另抽位置。由 NS2–3，
\[
 \|K_{hj}\|_{\rm HS}^2\le C_m\delta_j/\varepsilon_j,\qquad
 X E\prod_{h\in S} B_{hj}
     \le C_m(\delta_j/\varepsilon_j)^{r/2}
     \le C_{m,q}\delta_j^q\quad (|S|=r).                          \tag{NS14}
\]
第二步在原场的真迹里用两份 HS，余下用算子范数和 \(\|K\|_{\rm op}\le\|K\|_{\rm HS}\)。没出现在 \(S\) 的段接合到空隙。最后用 \(r(1-\theta)/2=q\)。这一步需要同一个 \(j\) 在不同处重复误判，不能把多个不同号的坏质量相乘。

将 \(f\) 多仿射延拓为 \(\widetilde f(x)\)，即以独立 Bernoulli\((x_h)\) 的位向量代入 \(f\) 后取均值。这些位只定义多项式，原场各带从未假设独立。记 \(F_j=\widetilde f(x_{\cdot j})\)。若所有 \(b_{hj}=I_j\)，则虚拟字至少要错 \(r\) 位才可能使输出偏离 \(I_j\)。对所有 \(r\) 元组求并再平方，其他情形由 \(d_j\) 收费，得到
\[
 X\|F_j-I_j\|^2\le C_m X d_j+C_{m,q}\delta_j^q
                     \le C_{m,q}\delta_j.                         \tag{NS15}
\]
类似地，\(\partial_h\widetilde f\) 只读其余位。记 \(Y=|\partial_h\widetilde f(x_{\cdot j})|^2\)，它是 NS1 允许的公共外权。把外侧虚拟字离真实外字的距离按是否小于 \(r\) 分开，得
\[
 Y\le 2M_h(f,b_{-h,j})^2+
     C_m\sum_{S\subset\{1,\ldots,m\}\setminus\{h\},\ |S|=r}
                   \prod_{l\in S}B_{lj}.                         \tag{NS16}
\]
第二项来自独立虚拟位的误判概率乘积，先求和、再平方才有 \(B\)。各项非负且都是公共外权。对这种外权 \(Y'\)，\(D_{Y'}(t)\ge0\)，故 NS16 也可按线性放入 \(D\) 的比较，尽管逐场的铰链差未必非负。首项保留两层差，第二项用 \(D_{Y'}(t)\le(1-t)E Y'\)，再用 NS14，得 \(X D_Y(t)\le C_{m,q}A_{hj}(t;f)\)。由 NS1 及逐边入射，
\[
 XL^2 E Y |{\cal D}x_{hj}|^2
 \le C_m X\int |\psi'_h|^2 D_Y\,dt
 \le C_{m,q}
       \left(\int_{1/2}^{1-\varepsilon_j} A_{hj}(t;f)^{-1}dt\right)^{-1}.
                                                                    \tag{NS17}
\]
无权 NS1 保证型域性。各带导数的支撑在不同原边，故可直接加。取 NS9 的最小表，得到 \(XL^2\|{\cal D}F_j\|^2\le C_{m,q}C_j/l_j\)。

最后须在**同一系数球**核对，单列估计不够。每个 \(h\) 处 \(\sum_j x_{hj}\le1\)，因用同一桥，所有斜率都在 \(t>1/2\) 才起效。各 \(f\) 在全零处都为零，所以 \(\sum_{j\in J} F_j\le\sum_{h,j} x_{hj}\le m\)。取一个固定光滑台阶 \(\sigma\)，在 \([0,1/4]\) 为零，在 \([3/4,1]\) 为一，令 \(G_j=\sigma(F_j)\)。逐场至多 \(4m\) 个 \(G_j\) 或其梯度活跃。NS15、17 对 \(G_j\) 保留常数倍。置 \(\mathsf G_j=G_j/\sqrt{p_j}\)。逐场 Cauchy 后
\[
 \|\mathsf G z-\mathsf A z\|^2
   \le C_{m,q}\sum_j |z_j|^2\delta_j,\qquad
 XL^2\|{\cal D}\mathsf G z\|^2
   \le C_{m,q} X\sum_j |z_j|^2 C_j/l_j.
\]
对差用 \(Y_R\le X/R\)，对试表用 \(Y_R\le E_0\)，即证 NS10。这里不必把试表当作正交投影，也没用不同号之间的导数正交。

## 5　若对数阶无法改进，哪些真实字必须相连

给二进立方体的第 \(h\) 向边 \((0_h,c')\leftrightarrow(1_h,c')\) 赋权
\[
 \gamma_{hj}(c')=\sum_{c:d_{\rm Ham}(c,c')<r}w_{hj}(c).
\]
以 \(|b|_1\le r\) 和 \(|b|_1\ge m-r\) 作两个端集，令 \(G_j^*\) 为最小电能 \(\min_f\sum\gamma|\Delta f|^2\)，\(T_j\) 为两端集间路径的最小边权之最大值。按每个汉明球中最大平方与平方和的比较，和沿路 Cauchy、按阈值断开的集合取指示函数，有
\[
 B_j\le G_j^*\le \left(\sum_{k<r}\binom{m-1}k\right) B_j,\qquad
 2^{-m} T_j\le G_j^*\le m2^{m-1} T_j.                             \tag{NS18}
\]
故一个只有少数稀有字的切口就足以压低该列，无须所有分票都罕见。

若沿某子列 \(p_*\ge c_0/\log X\)，对每组固定的上述几何，取 NS11 中 \(R=X,\ d_*=D_0\log X/X\)，先定足够大的 \(D_0\)。则
\[
 \sum_{\delta_j\le d_*} C_j\ge c_1,\qquad
 \sum_{\delta_j\le d_*} B_j\ge c_2.                               \tag{NS19}
\]
第二式用 \(\sum_{\delta_j\le d_*}\delta_j^q=o(1)\)。因 \(B_j\le C_m\delta_j\)，至少 \(c_3 X/\log X\) 个原号同时满足 \(\delta_j\le d_*\) 且 \(B_j\ge c_4/X\)。由 NS18，每个这样的号须有一条连接两端集的立方体路径。路上每一边都能在其余位改动少于 \(r\) 处后，找到一个该位报一的真实字，原场概率至少 \(c_5/X^2\)。路径数及见证字数仅依赖固定 \(m\)，可再保留固定比例用同一路径和同组见证字。各字在各自事件上发生，不主张一份构形同时给出互斥的字。若换成 NS9 的真实铰链，NS19 首式还需在阈值方向有足够费用。

[严格正圆的反查](MODEL.md) 给出上述强必要条件可以同时成立的模型。它限制的是仅凭这组多带读数继续压价的做法。

## 6　整表可在后验全段选斜率

计整表或只删原坐标时，可进一步同时利用 NS1 的两端。保留 NS3–5 的全部定义，设 \(u(t)=\min(t,1-t)\)，在 \(\delta_j\le1\) 上取
\[
 \begin{split}
 A^\circ_{hj}(t;f)&=u(t)\delta_j^q+\sum_c D_{hj,c}(t)M_h(f,c)^2,\\
 C^\circ_j&=l_j\min_f\sum_h
     \left(\int_{\varepsilon_j}^{1-\varepsilon_j}
                       \frac{dt}{A^\circ_{hj}(t;f)}\right)^{-1}
           \le C_j .                                             \tag{NS31}
 \end{split}
\]
这里 \(\delta_j\) 的核项只需真桥报号概率，因而这一判据完全不用给定外噪声的数值。若只查短源的真字，令
\[
 U_{hj}^a(f)=\sum_c X\Pr(b_{hj}=a,b_{-h,j}=c)\,M_h(f,c)^2
      \quad(a=0,1).
\]
分别在上下半段用 NS1 可得
\[
   C^\circ_j\le\min_f\sum_h
       \left(\frac{1}{\delta_j^q+U_{hj}^0(f)}
             +\frac{1}{\delta_j^q+U_{hj}^1(f)}\right)^{-1}.
                                                                    \tag{NS32}
\]
这允许一处用低阈值，另一处用高阈值，而且不用给真实字的某个概率指定正下端。NS32 的最小化在整张表上同时做。

**整表与原坐标。** NS11 的第一个上端、NS19 的第一个下端均可把 \(C_j\) 换成 \(C_j^\circ\)。给 \(J\subset\{\delta_j\le1\}\)，置 \(H_J=\sum_{j\in J} C_j^\circ/l_j\)。给定 \(D\ge1\)，再删 \(C_{m,q}X/D\) 个以内的原号，在余下单位球有
\[
 \langle\mathsf A z,Y_R\mathsf A z\rangle
         \le C_{m,q}D (H_J+1/R).                                  \tag{NS33}
\]
这里先选 \(J,D\) 再删，与 \(R\) 无关。若要按**各列自己的费用**逐一做 NS10，仍保留上半段版。

证明沿 NS13–17，斜率改用 NS31 的全区间归一倒数。假阳性与漏报的期望平方分别用 \(\pi>\varepsilon_j\) 与 \(1-\pi\ge\varepsilon_j\)，合计至多 \(C d_j/\varepsilon_j\)。又有 \(B_{hj}\le b_{hj}+\varepsilon_j^{-1}E_*\pi\)，故
\[
 E[B_{hj}\mid\mathscr P_h]\le
 (1+\varepsilon_j^{-1}) E[b_{hj}\mid\mathscr P_h].
\]
于是 NS14 的 \(\delta_j/\varepsilon_j\) 不多付一幂。在 NS16 的重复误差中使用 \(D_Y(t)\le u(t)E Y\)，得到
\[
 X\|F_j-I_j\|^2\le C_{m,q}\delta_j,\qquad
 XL^2\|{\cal D}F_j\|^2\le C_{m,q} C_j^\circ/l_j .                 \tag{NS34}
\]
逐列就给了所称两份整表估计。现在 \(\sum_j x_{hj}\le1\) 一般不再成立。为核对 NS33，先在 \(J\) 的整个非负向量上用
\[
   \widehat F_j=\sigma_0\!\left(F_j^2/(1/8+\|F\|_{\ell^2}^2)\right)
\]
作互斥平台，\(\sigma_0\) 在 \(3/5\) 以下为零，\(4/5\) 以上为一，取固定光滑台阶。映射固定零向量与各独热向量，雅可比按归一化、逐分量平方、截断三步有维数无关上端。故 NS34 的两份费用各自在 **\(J\) 上求和后**仍成立，右端分别为 \(O_{m,q}(1)\)、\(O_{m,q}(H_J)\)。按相应总上端乘 \(D/X\) 作阈值同时筛列。两个表的差逐场至多两项，导数至多一项，除以 \(\sqrt{p_j}\) 后直接得到 NS33。没有把整表 Lipschitz 收缩称为逐列收缩。

[NS30](MODEL.md) 检查了双端选斜率之后的边界。即使把整个阈值区间放开，具体有限圆仍可在乘回几何系数后的真实桥费用上保留对数阶。
