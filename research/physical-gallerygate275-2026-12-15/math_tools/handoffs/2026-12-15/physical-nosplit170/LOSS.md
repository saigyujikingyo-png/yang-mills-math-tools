# 把逐面分界的全部细级费用留在两端后验

2026-12-17。接 [NS61–71](BOX.md) 及同轮 [EZ1–16](../physical-einstein170/BRIDGE.md)。另见同期独立的[十五带全宽度判据 EZ64–73](../physical-einstein170/VOTE.md)。本页关心即使原分票不小，后验沿带几乎不变时，还能对哪些量节省费用。

## 1　逐面分界的加强

沿 EZ4 的内源 \(J\)、层 \(i,\ldots,i+w\)、后验 \(P_s=E[J\mid\mathcal A_s]\)、外权 \(Y\) 和网档。设 \(a:[0,1]\to[0,1]\) 非降，\(a(0)=0,\ a(1)=1\)，导数绝对连续，且
\[
    a''\ge l(a')^2\quad\text{几乎处处},\qquad l\ge1.
\]
以下只需每格 \(a''\) 有界的情形，界可随格变动。写
\[
  \Delta_{u,d}^a(Y)=E\,Y[a(P_u)-a(P_{u+d})]\ge0.
\]
对任何只读相隔正宽的其余各段的 \(0\le Y\le1\)，[EZ4](../physical-einstein170/BRIDGE.md) 右端的 \(E YJ\) 可以一并换成 \(\Delta^a_{i,w}(Y)\)。即同一 \(K^\lambda\) 有
\[
 \boxed{\quad
 L^2 l E Y|\mathcal D K^\lambda|^2+
 L^2\sum_{r,z}\frac{\lambda_r}{r^2}E Y|Q_{D_{2r}(z)}K^\lambda|^2
       \le C\Delta^a_{i,w}(Y).
 \quad}                                                          \tag{NS72}
\]
保留 EZ4 的振幅及参照、EZ5 的两边控制。\(a\) 可选 EZ2 原对数。常数仍可依赖固定段长下端和参照精度。这里特别要求所有碰到工作段的网盒不读外权。

**单段。** 设 \(D_a(x,y)=a(x)-a(y)-a'(y)(x-y)\)，则
\[
          |a(x)-a(y)|^2\le 6D_a(x,y).                            \tag{NS73}
\]
若 \(x\ge y\)，则 \(D_a\ge l(x-y)^2 a'(y)^2/2\)，用 \(D_a\le1\) 和平方和。若 \(x<y\)，则
\[
 D_a\ge l\int_x^y(t-x)a'(t)^2dt
     \ge l\int_x^y (a(t)-a(x))a'(t)dt
     = l(a(y)-a(x))^2/2 .
\]
由此 EZ9、13 保留 \(\Delta^a_{u,d}(Y)\)。EZ10 的等号改为负二倍时间导数大于等于该式右边，用 \(a''\ge l(a')^2\) 即可。因此 EZ11 也保留同一支付。导数分段光滑的拼接可取弱导数，或在 \([0,1]\) 内先作 \(p\mapsto\delta+(1-2\delta)p\) 再用半径小于 \(\delta/2\) 的核平滑。缩放和卷积 Jensen 保持此微分不等式，分部后在每格让 \(\delta\downarrow0\)。

**条件尾。** 逐级截取仍用 EZ14。沿 EZ15 的第 \(k\) 段，记 \(E_o=E[\cdot\mid\mathcal A_{u+d}], R_i=a(P_u), R_o=a(P_{u+d}),\ X_k=h_k-h^*_k\)。要保留两墙差，先把二阶项改为
\[
 \begin{split}
 E_o X_k^2&\le4(E_o R_i^2-R_o^2)\\
 &=4 E_o(R_i-R_o)^2+8R_o(E_oR_i-R_o)
      \le 32(E_oR_i-R_o).
 \end{split}                                                      \tag{NS74}
\]
第一步由两份平均与内外后验间的条件 Jensen。末步用 NS73 和 \(E_oP_u=P_{u+d}\)。于是沿任一连续段集 \([v,z]\) 望远镜，在给定最外端 \(\mathcal A_z\) 后，全部 \(X_k^2\) 的条件期望和至多
\(32(E[a(P_v)\mid\mathcal A_z]-a(P_z))\)。

写 \(N=N_n,\ t_n=N_n\delta_n/8,\ q_n=C_\eta\exp(-cN_n\delta_n^2)\)，符号沿 EZ14–15。由外至内在部分和的模首次达到 \(t_n/2\) 处停，条件达到概率至多上项乘 \(4N/t_n^2\)，因逐路径 Cauchy。\(t_n\ge4\) 时超出至多一，要达到 \(t_n\) 还须走至少 \(t_n/4\)。给停时信息，这段余和的概率用 EZ15 第一式，仍为 \(q_n\) 量级。该式只用有界鞅差及 \(|E_o X_k|\le E_oR_i-R_o\)，不依赖原特定对数。小 \(t_n\) 对应固定有限级，放大常数即可。因 \(N/t_n^2=64/(N\delta_n^2)\le C_\eta\)，得到
\[
 \Pr\left(\left|\sum_{[v,z]}X_k\right|\ge t_n
                  \,\middle|\,\mathcal A_z\right)
     \le q_n\big(E[a(P_v)\mid\mathcal A_z]-a(P_z)\big).            \tag{NS75}
\]
这一步在零损失时也成立，不需除以任何条件概率。

**各级合并。** 依次对照 EZ16。

* 零级和固定有限个小级直接用各段 \(\Delta^a_{u,d}(Y)\) 相加。若网盒过大而须用前级截取事件 \(\mathcal E_{n-1}\)，其带权概率按 NS75 至多 \(q_{n-1}\Delta^a_{i,w}(Y)\)，乘网心数及 \(r^{-2}\) 照旧。
* 对删去父段及其邻段后余下的外侧事件 \(A^+\)，有
\[
 \Delta^a_{u,d}(Y{\bf1}_{A^+})
 \le E Y{\bf1}_{A^+}\le q_{n-1}\Delta^a_{v,z-v}(Y)
 \le q_{n-1}\Delta^a_{i,w}(Y).
\]
这里 \([v,z]\) 是外侧连续段，末步只对非负的带权期望望远镜。求和至多另付 \(N_n\)。内侧事件 \(A^-\) 仍取条件概率 \(q_{n-1}\)，乘未限制的单段 \(\Delta^a_{u,d}(Y)\)。末级平分界也如此。
* 级数只增加 \(N_n\) 的固定幂，\(\sum_n N_n^p q_n<\infty\) 对任意固定 \(p\) 成立。由此证 NS72。若只用不带 NS74 的普通二阶界，在外侧事件及大网盒两处都会丢掉后验差。

## 2　只测两对墙，逐带可换方向

回到 [NS61](BOX.md) 的布局。取
\[
 \epsilon=X^{-1/16},\quad b=X^{-1/20},\qquad
 l=\int_0^b\frac{s\,ds}{(\epsilon+s)^2}\asymp\log X,\qquad
 a(p)=\frac1l\int_0^b\frac{(s-1+p)_+}{(\epsilon+s)^2}\,ds .         \tag{NS76}
\]
在 \(z=1-p<b\) 有 \(l a'(p)=(\epsilon+z)^{-1}-(\epsilon+b)^{-1}\)，\(l a''(p)=(\epsilon+z)^{-2}\)，另一段 \(a'=0\)。故有 NS72 的条件，且 \(a(p)\le p,\ 1-a(p)\le(1-p)/(\epsilon l)\)。也可选 EZ2 原式，前者便于与 [NS49](ENDPOINTS.md) 比对。

每个 \(j,h\) 可独立在 \([i_0,i_0+w]\) 中取子段 \([v,v+d]\)，\(d\) 为 \(64\) 的幂且至少 \(w/64\)，并任选 \(\sigma=0,1\)。记 \(P^{\sigma}_{s,hj}\) 为在第 \(s\) 层给定两片后报 \(b_{hj}=\sigma\) 的真条件概率，\(Y_{hj}\) 为其余二十带有六至十四票的指示。定义
\[
 \begin{aligned}
 T_{hj}^\sigma(v,d)
 &=X E Y_{hj}\left[a(P^\sigma_{v,hj})-a(P^\sigma_{v+d,hj})\right],\\
 T_j&=\Delta_j^2+\sum_h\min_{\sigma,v,d}T_{hj}^\sigma(v,d),\\
 \mathfrak T&=\sum_{\mathcal J}T_j,\qquad
 \mathfrak A=\sum_{\mathcal J}A_j,\qquad \mathfrak B=\sum_{\mathcal J}B_j'.
 \end{aligned}                                                    \tag{NS77}
\]
\(0\le T_{hj}^\sigma\le X E Y_{hj}{\bf1}_{b_{hj}=\sigma}\)，故 \(T_j\le C A_j\)，只取正号已经足够给这个比较。可按给定墙对直接测 NS77。另对 \(0<s_0<b\) 有
\[
 T_{hj}^\sigma(v,d)
   \le \frac{\log(b/s_0)}{l}R^\sigma_{hj}(v,v+d;[s_0,b])
       +\frac{X E Y_{hj}}{2l}(s_0/\epsilon)^2 .                   \tag{NS78}
\]
右边用 NS49 的原积分公式，不需其优化时的 \(\varepsilon_j\) 下端。把 NS76 按 \(s_0\) 分段，低段铰链差的期望至多 \(s E Y_{hj}\)，高段把分母改为 \(s^2\)，因为先取带权期望后铰链差已非负。比如 \(s_0=X^{-1/3}\) 时尾项对全表至多 \(C X^{-13/24}/\ell\)。本处比较的是 NS61 的较窄墙带，不能把不同半径的读数直接当成同一个数。

## 3　跨列互斥及可保留的宽度

存在光滑、全平移、点规不变的概率表 \(w_j,\ j\in\mathcal J\cup\{0\}\)，正号闭支撑互斥，硬号误差总和 \(O(1/X)\)，并有
\[
 \boxed{\begin{aligned}
 L^2\ell\sum_j\|\mathcal D\sqrt{w_j}\|^2
       &\le C\mathfrak T/X,\\
 \sum_j\|Q_D\sqrt{w_j}\|^2
       &\le C y^6 \mathfrak L_R/X,\\
 \sum_j d_D(w_j)
       &\le C_n \frac{y^6}{X}
        \min\{\mathfrak L_R+\mathfrak B y^n,\ (1+\ell)\mathfrak L_R\},
 \qquad
 \mathfrak L_R=
 \begin{cases}
 \mathfrak T & R\le c_0 L,\\
 \mathfrak A & c_0 L<R\le L/16 .
 \end{cases}
 \end{aligned}}                                                   \tag{NS79}
\]
\(c_0>0\) 为固定几何常数，取 \(c_0 L\le w/(64\cdot 16384)\) 即可。\(D,y,n\) 沿 NS62。若同时调用 NS63 的附加输入，任一先固定 \(R_\circ\) 的 \(R\le R_\circ\) 上，后两项之和可压到 \(C_{R_\circ} y^6\mathfrak T/(X\ell)\)。这里是整表上端，两端各自选方向后没有主张 NS62 的逐列费用原样保留。

**证明。** 取达到 NS77 的子段及方向。令 \(u_{hj}\) 在正方向为 \(K^\lambda(b_{hj})\)，反方向为 \(1-K^\lambda(1-b_{hj})\)。都逼近 \(b_{hj}\)。由 EZ5 和 NS76 的两边界，
\[
 E|u_{hj}-b_{hj}|^2\le C d_j/\epsilon,\qquad
 E[|u_{hj}-b_{hj}|^2\mid\partial_h]
           \le C\epsilon^{-1}E[b_{hj}\mid\partial_h].
\]
反方向在 \(b_{hj}=0\) 处用 \(1-a(p)\le (1-p)/(\epsilon l)\)，两端仍只付报一的概率。故 NS65 完全不变。对多数的导数平方，用 NS16 拆成 \(2Y_{hj}\) 和五带误差平方的常数倍之和。各项都是同一公共外权。NS72 的右侧对非负外权单调，首项恰收 \(2T_{hj}^\sigma/X\)，余项用 NS65。于是 NS66 的 \(A_j\) 全换成 \(T_j\)，逐列去权只取 \(r\le w/(64\cdot4096)\) 的共同网档。NS67、68 仍用原费用。

反方向的 \(u_{hj}\) 可能在多列都很大。去权得到 \(F_j\) 后，同场定义
\[
       Z_j=\zeta_0\!\left(F_j-\max\big(\{0\}\cup
                  \{F_k:k\in\mathcal J,\ k\ne j\}\big)\right),       \tag{NS80}
\]
其中 \(\zeta_0\) 在 \(1/4\) 以下恒零，\(3/4\) 以上恒一。至多一列非零，且保持全零字和单列满值字。两点差的 \(\ell^2\) 范数至多 \(2\sqrt2\operatorname{Lip}(\zeta_0)\) 乘输入差的最大范数，因输出最多两项受影响。故平方误差、梯度平方和逐盒方差在全表求和后只多固定常数。梯度可用逐边方向差商或型域链式，网档费用先在同档上求列和。由 NS68，若各列 \(H_j(U)<1/8\)，改变任一允许盒后输出均为原生多数的一热向量或全零。这里原生多数至多一列为一。其余场的总概率至多 \(C\mathfrak B/X\)。在一条纤维上即使计全部列，\(\sum_j\operatorname{osc} Z_j\) 未必是二，故传递振幅要多做一步。

具体令 \(D_j^*(U)=H_j(U)\)。若 \(M_j(U)=0\) 且 \(H_j(U)<1/4\)，则该列在纤维处处为零。例外列数至多 \(\sum_j{\bf1}_{H_j(U)\ge1/4}\) 加一。最后一列只在有某个 \(H_k(U)\ge1/8\) 时才可能变化。因而
\[
  E\sum_{j\in\mathcal J}\operatorname{osc}_{D_R(x)}Z_j
      \le C\mathfrak B/X,\qquad
  \max_{j\in\mathcal J}\operatorname{osc}_{D_R(x)}Z_j\le C y .
\]
沿 NS69 作小核平滑和平均、最后台阶及补号，得所需的振幅矩之和。对第二熵上端，在 NS70 后用凹性把各列方差 \(V_j\) 的 \(V_j\log(e/V_j)\) 之和放到总方差 \(V\) 的 \(V\log(e(M+1)/V)\)。\(y\ge X^{-1}\) 时 \(\mathfrak T\ge c/X\)，\(y<X^{-1}\) 时用第一熵上端。这就证明 NS79。

固定小盒的附加步骤在 NS80 平滑及平移后、最后台阶前，按 [NS63、71](BOX.md) 作相同局部正核。把内积与方差按列求和再使用 EZ33–38，各次费用不等式都对平方范数相加，所需的 \(e\) 取 \(\mathfrak T/X\ge c X^{-2}\)。EZ30 的例外即便乘列数也仍可吸收。固定半径放大在 \(c_0 L\) 的选取留有二倍余量。其余宽度沿用 NS67 的整表版。由此得到所述固定小盒加强。

因此，只要 \(\mathfrak T=O(X^{-1/2})\)，梯度和固定小盒都能得到 NS71 的量级。按整表总费用与硬号误差共同删选，仍可取 \(cX\) 个归一列满足 NS71。此路无须先断言原分票稀少。反过来，普通 S1 尚未给出 \(\mathfrak T=o(1)\)，也没有用小盒重抽的上端推出完整物理传递率下端。

同一张表对原硬号也直接给
\[
 p_*\le\mathcal M_X\le C\big[X^{-1/2}+\mathfrak T/\log X\big].      \tag{NS81}
\]
在保留列用 \(\sqrt{w_j}\) 逼近，按 \(Y_X\le1\) 支付 \(O(X^{-1})\) 误差，按 \(Y_X\le XL^2 H_0\) 付 NS79 梯度。删去列的总质量 \(O(X^{-1/2})\)。这个推导不需固定小盒换形。若只需 NS81，可直接用平切而省掉逐面细级，NS72 的增益在于同时保留真实盒的各档费用。
