# 第 189 轮狄拉克　整圆电缝的短窗积与多室作用的长度门槛

2026-12-18，编号 DPU。沿[原式 (29)、(54)–(60)](../physical-stride168/INPUT.md)、[B1–12](../physical-bands140/README.md)、[SS12–20](../physical-sheet186/JUMP.md)、[DFL1–59](../physical-filter188/README.md) 和 [RU8–17](../physical-bundle188/EXCHANGE.md)。普通给号表在一只真实原圆上取，短桥另列同谱端点权。带电缝的圆仍用普通配分作分母。

## 短报告

**即使任意选择周期和读法，整圆作用取余仍很难辨缝。** 以 \(X\) 记普通 S1 无界支的有效热秩，\(G=(\log X)^{4/3}\)，\(x=\beta S/L^2\)，\(Q\) 为只看 \(x\) 时的原两片号后验亏损。另给整段任意原场 \(Y\)，只须时间上留一段固定正余长。存在 \(c>0\)，对任何依 \(Y\) 选择的周期 \(0<M(Y)\le e^{cG}\)，有
\[
 \left\|{\cal L}_P(x\bmod M(Y),Y)
       -(\mu_g)_{x_g\bmod M(Y),Y}\right\|_{\rm var}
             \le C_\alpha(Q+X^{-1+\alpha}),\qquad 0<\alpha<1 .
\]
这里 \(c\) 可依 \(\alpha\) 和余长。按 DPU20 后的向量版本，若未读弧在时间两半中都占固定正长度，十六个相邻半边盒的作用也可**同时**取余，各周期可依 \(Y\) 选择并按 \(\prod_j(1+M_j)\) 收费。准许依 \(Y\) 选择任意分箱，且没有作用方差、实轴范围或名单前提。\(x_g\) 用带缝的真实面作用。DPU15–20 给出**在普通圆先剔除少量坏号后，按记录取上确界**的 Fourier 估计，不能仅由逐频求变差得到该结论。

若不取余，只要给号及 \(Y\) 后能用任意碎片、每份总长至多 \(e^{cG}\) 报中普通圆 \(x\)，右边再加两倍漏率就够。上轮 [DFL50](../physical-filter188/README.md) 要求长度 \(o(X)\)，现在容许每个固定次幂。反向，若 \(Q\to0\) 却能辨缝，给号及任意这种 \(Y\) 后，普通圆有固定正质量落在自身条件密度 \(\le e^{-cG}\) 处。整个区间族的检验另见 DPU23。第 6 节的一轴齐次正核保有真实独立热浴、短时实谱和奇部耗散，精确总数仍能同时读号和缝。还需进一步利用四向相容的 Wilson 面律。

**无缝对折可用更长的名单。** DPU25–30 保留 [DFL20](../physical-filter188/README.md) 中真实短桥的相位模平方，以同端点两份桥内作用之差的指数矩 \(\chi_i\) 计费。在上轮十六重小盒卷积表中，只要一份平均总长 \(o(G^2)\) 的逐号名单上仍有固定正错质量，就有 \(Q\) 固定正下端。若真桥的两份读数很少靠近，名单还可以更长，各行只收 \(R_i(\chi_i+X^{-\alpha/16})\)。这里的两份桥由同一实端点核给出，不能由无条件边缘直接代替。

**四向均厚的多个分离室可以用任意高秩作用检验。** 在时间宽 \(<1/4\) 内取固定 \(k\) 个沿空间一轴隔开的室。给 \(F_t=i\) 后，比较各室作用的真联合律与本号真边缘的积。在任一预定满行秩线性投影下，两表之差的密度平方积分按原先验平均至多 \(C/X\)，另有指数小的总变差余量。故任意逐号选择、平均体积 \(o(X)\) 的碎片检验都失效。标量和只按一维长度计。共同周期 \(o(X)\) 时，**整个取余表**的平均 TV 也趋零。若精确表的逐号平均 TV 仍有固定下端，则 \(Q\) 有固定下端，且乘积表上必须有正质量处在密度 \(O(1/X)\) 以下。第 5 节用二次相位表检验这个尺度，固定强度平滑和全频率控制仍允许长度 \(O(X)\) 上的大差。

**允许间隙缩到对数尺度。** 第 4.3 节在空间隙 \(s_X\ge K_\alpha(\log X)^{-1/3}\) 时只把 \(1/X\) 换成 \(X^{-1+\alpha}\)。把室贴回去时单列原场切下部分的条件耦合费用。对固定隙的整表，本轮 [NC4](../physical-corridor189/README.md) 另有不收体积的控制。本文的额外用途是显式的收缩间隙、周期与体积费用。

以上均未证明原史 \(Q\) 的正下端或整轴名单。即使获得前者，原式 (29) 的同一时刻还有七批剩余相关。没有得到单尺度 32 或指定相正隙。

## 1　共同口径

基本表示 \(SU(2)\)，每条正边单位四元数概率 Haar，反边读逆，正面只计一次，\(\Re\) 为基本半迹。真空首根归零的 \(K_j\) 在空间 \(u_j(4,8,32)\) 上取，\(u_j=2^j u_0\)，工作方圆四边 \(16u_j\)，周长计一。保持指定相、同一裸历史与提取、完整 Gauss、原动量通量与整数重数、原短时热尾及共同四体积减法。先定有限物理前缀、布局、精度、所需分点和分母，在充分晚的参考外盒内取足够细的相容格，扩外盒后才令物理层增长。沿 DFL1，
\[
 \begin{gathered}
 X=K_j(1)^2/K_j(2)\longrightarrow\infty,\qquad
 X(K_j(1)K_j(3)/K_j(2)^2-1)=O(1),\\
 L a_{\rm lat}=16u_j,\quad 8\mid L,\quad V=L^4,\quad L\ge X^4,
 \quad\beta\to\infty,\quad\beta=O(\log L),\quad
 \ell=\log X,\quad G=\ell^{4/3}.
 \end{gathered}\tag{DPU1}
\]
用 \(S=\sum_p(1-\Re U_p)\)，\(dP=Z^{-1} e^{-\beta S}dU\)，\(x=\beta S/\sqrt V\)。电缝 \(g\in\mathbf F_2^3\) 的闭合算子为 \(C_g\)，片上同时翻相应中心截口。以 \(S_g=\sum_p(1-\epsilon_p\Re U_p)\) 记相应缝代表的真作用，\(\mu_g=e^{-\beta S_g}dU/Z\)，\(x_g=\beta S_g/\sqrt V\)，\(\tau_g=\mu_g(1)\le1\)。报告在未跨缝的同一提升标架中反读。记 \(\|\cdot\|_{\rm var}\) 为全变差质量，概率间 \({\rm TV}\) 为其一半。

\(A=a(Z_{-L/8},Z_{L/8})\) 是 B11 原票，\(F=F_t\) 是 [SS6](../physical-sheet186/ORBITS.md) 对齐的等变票。在本页 \(p_i=P(F=i)\)。调平实核 \(W_v=e^{c_0v}W^{vL}\)，原步 \(W\) 首根为一，\(0\le c_0=O(1)\)，\(\mathcal X=\operatorname{Tr}W_1=X+O(1)\)。按 [NT4](../physical-transfer188/README.md)、DFL3 及 [DCR15](../physical-current187/README.md)，
\[
 \begin{gathered}
 P(F\ne A)\le C/X,\qquad \max_i p_i\le C/X,\qquad \# F=X+O(1),\\
 Q=1-E\|E[e_A\mid x]\|^2,\qquad
 P(gF\ne F)\le 2Q+C/X,\quad P(F_t\ne F_d)\le 2Q+C/X .
 \end{gathered}\tag{DPU2}
\]
\(F_d\) 用同一函数按坐标置换。后两项各在整体中心变换或换轴前后用一次给 \(x\) 的众数。沿 DFL4 保留原同参独立双根、预定中央整色内各对同名边分别保两根六钉内积之和以及原序减换序。对 \(K=Q_0Q_1Q_2Q_3Q_2Q_1Q_0,\ h=e_A\)，
\[
 C_h(n)=\langle h,K^nh\rangle-\|E[h\mid x]\|^2,\qquad
             0\le Q-C_h(n)\le C(1-\Gamma_n),\quad n\ge1 .
 \tag{DPU3}
\]
首末失配首次到 \(1/4\) 的整数 \(m_A\) 按同一辅助扩散 \(\exp[-v\beta^{-1}d_P^*d]\) 取。以下真边积分只做分析，没有对这两根路径增添更新。

## 2　给每个固定号放入一列真短窗

### 2.1　先在普通圆上删除，小心保留带缝侧的方向

令 \(Y\) 是时间上避开一条固定正长弧的任意原边记录。可先给整个余段，包括余段两端片和独立私币。将未读弧缩小为固定长 \(b_*>0\) 的弧，首尾各留固定长正缓冲段，中间取至少一条固定正长的核心弧。所有位置用实际整步，缝闭合留在未读弧内，以下用段迹在提升标架中接合。

固定 \(0<\alpha<1\)。取 \(\gamma=\alpha/8\)，先取 \(K_0\) 足够大，设
\[
 m=\lceil K_0L\ell^{-1/3}\rceil,\qquad d=m/L,\qquad
                 c_1/d\le n\le c_2/d .
 \tag{DPU4}
\]
在核心弧里连续排 \(n\) 份长 \(2m\) 步的块，取能容下的最大整数，余步并入缓冲。每块先空 \(m\) 步，后 \(m\) 步两端读对称等变 \(F\)，记 \(F_r\)。这里的空段仍计入作用。只需 \(m\) 为整步，若需偶数向上取偶，界不变。没有在变号分支上使用增长窗数的 SS16。

记 \(H_{d,i}=W_d\circ{\bf1}_{F=i}\)，逐点限制。由 B1、SS12–13 和 [DMM6–8](../physical-moment185/README.md)，除常数个例外，取 \(H_{1/4,i}\) 的非负单位主向量 \(f_i\)，令 \(P_i=f_i f_i^*\)。有
\[
 \begin{split}
 s_i&=\|H_{d,i}-P_i\|_2+\sup_{0\le v\le1}\|(W_v-I)f_i\|,\\
 \sum_i s_i^2&\le C_\alpha X^\gamma,\qquad
      P(F_r\ne F)\le C_\alpha X^{-1+\gamma}.
 \end{split}\tag{DPU5}
\]
此处算子二范指 Hilbert–Schmidt 范数。第一界用 \(\|W_d-W_{1/4}\|_2^2\le C e^{C/d^3}\) 和受限核的互斥。第二界先按 B12 给原票换距，筛选例外集在 \(W_d\) 下的受限二范至多 \(C(1+\|W_d-W_{1/4}\|_2)\)，在补核下为常数，二者的积除以 \(\mathcal X\) 付清。\(K_0\) 在两处同时选大。半群的非整步只在实谱估计中使用。

再删 \(s_i>X^{-\gamma}\) 的号，至多 \(C_\alpha X^{3\gamma}\) 个。保留的 \(g\) 固定号集合记 \(\mathcal I_g\)。令 \(B_i\) 表示上述全部 \(F_r=i\)，在缝圆上也照当地提升标架读。等变性使每个固定号的插入与 \(C_g\) 对易。在普通圆有
\[
 \sum_{i\in\mathcal I_g}P(B_i\triangle\{F=i\})
           +P(gF=F,\ F\notin\mathcal I_g)
               \le C_\alpha X^{-1+\alpha}.
 \tag{DPU6}
\]
每处不一致至多计两个字母，\(n=O(\ell^{1/3})\) 可吸收。对带缝圆只用 \(\sum_{i\in\mathcal I_g}{\bf1}_{B_i}\le1\)，无须同样的小漏率或同一张真票。

### 2.2　逐步压低奇电角色

在 \(W\) 上乘一步的真实作用相位，起点磁面全记在起片，实磁权仍两端各半，得复步 \(C_j(t)\)。由 DFL5–8，只要 \(|t|^2\le L\)，每步均有
\[
 |C_j(t)|\le W\text{ 逐点},\qquad \|C_j(t)\|\le1,\qquad
 \tfrac12(I-W)\preceq I-C_j(t)^*C_j(t)+C_* t^2 I/L .
 \tag{DPU7}
\]
这里和下文无下标范数指算子范数。所用相位含 \(\beta/\sqrt V\)。DFL6 在电面上用 [DCR9–12](../physical-current187/README.md) 的复 Bessel 根比较，损失 \(1-\theta=O(t^2/L^4)\) 乘 \(-\log q_0=O(L^3)\)。起片磁相位在左端是酉因子。故 DPU7 也允许各步各面不同的预定实系数，绝对值至多一。普通相位与 \(C_g\) 对易，带缝作用在提升标架中仍为同一普通相位。单靠核模支配得不到第三式。

一块中带票的后段相位核记 \(J_i(t)\)，已含调平，\(|J_i(t)|\le H_{d,i}\)。设 \(E^-=(I-C_g)/2\)，按从右到左次序将前段的 \(m\) 步乘上，\(Y_0=E^-J_i(t),\ Y_{j+1}=C_j(t)Y_j,\ u_j=\|Y_j\|_2^2\)。由于 \(C_g f_i=f_i\)，
\[
 P_iY_j=0,\qquad |Y_j|\le P_i+R_j\text{ 逐点},\qquad
        R_j\ge0,\quad\|R_j\|_2\le C s_i,\quad u_0\le C .
 \tag{DPU8}
\]
确实先略去 \(E^-\)，上端 \(W^j H_{d,i}\) 距 \(e^{-c_0j/L}P_i\) 的二范至多 \(C s_i\)。再取其与 \(C_g\) 左翻后的逐点平均即可。写 \(\mathcal D=W_d-H_{d,i}\)，有非负核、算子范数上端 \(C\) 和 \(\|\mathcal D f_i\|\le C s_i\)。由 DPU8，
\[
 \begin{split}
 0\le\operatorname{Tr}(Y_j^*W_dY_j)
 &\le s_i u_j+\langle P_i+R_j,\mathcal D(P_i+R_j)\rangle_{\rm HS}
 \le C s_i,\\
 \|(I-E_H)Y_j\|_2^2&\le C e^{dH}s_i ,
           \qquad E_H={\bf1}_{[0,e^{-H/L}]}(W).
 \end{split}\tag{DPU9}
\]
末行用真实实谱，未将 \(\mathcal D\) 当半正定算子。

取 \(H=\kappa G\)，\(\kappa=\gamma/(4K_0)\)。晚格有 \(\gamma\ell/4\le dH\le\gamma\ell/2\)，\(1\le H\le L\)。由 \(I-W\succeq H E_H/(2L)\) 与 DPU7、9，在 \(t^2\le H/(8(1+C_*))\) 上
\[
 u_{j+1}\le (1-H/(8L))u_j+C (H/L)e^{dH}s_i,\qquad
 u_m\le C(e^{-dH/8}+e^{dH}X^{-\gamma})
          \le C X^{-\gamma/32}.
 \tag{DPU10}
\]
每步余项中 \(H/L\) 与几何和的分母抵消。乘回 \(e^{c_0d}\) 后每块的奇部算子范数仍至多 \(C X^{-\gamma/64}\)。设 \(\mathcal K_i(t)\) 为整个核心弧中这 \(n\) 块的乘积。因每块与 \(E^-\) 对易，
\[
 \boxed{\quad \|E^-\mathcal K_i(t)\|
        \le (C X^{-\gamma/64})^n \le e^{-c_3G},
        \qquad |t|\le T=\sqrt{H/(8(1+C_*))} .\quad}
 \tag{DPU11}
\]
这里只需一个真短时 \(d\asymp\ell^{-1/3}\) 的实尾，\(G\) 来自每块的幂次乘以块数。没有在 \(1/G\) 上取热迹。

## 3　先给记录再选频率

### 3.1　在两端保留实核

给 \(i\in\mathcal I_g\)，记
\[
 P_i^B=P(B_i,\ x\in dz,\ Y\in dy),\qquad
 Q_i^B=\mu_g(B_i,\ x_g\in dz,\ Y\in dy),\qquad
 \delta_i=P_i^B-Q_i^B .
 \tag{DPU12}
\]
上标 \(B\) 的是次概率测度。取 \(\lambda=P_Y+(\mu_g)_Y\)，以 \(\lambda(dy)\) 分解 \(\delta_i\)，写 \(\widehat\delta_i(t,y)=\int e^{itz}\delta_i(dz\mid y)\)，保留原质量。此记号下 \(\delta_i(dz\mid y)\) 是对公共底的有符号核。

取 \(Y\) 先为余段全部路径，用 \(z_0,z_1\) 表示其两端片。缝放在两核心块之间，因固定号及普通作用均保整体中心，核心弧两种闭合之差为 \(2E^-\mathcal K_i(t)\)。两侧缓冲长 \(a,b\) 都有固定正下端，其相位核逐点模分别由 \(W_a,W_b\) 支配。故未读弧两种相位核在给定两端的差，对所有 \(|t|\le T\) 有**同一个**上端
\[
 2e^{-c_3G}\,
       \|W_a(z_0,\cdot)\|_2 \|W_b(\cdot,z_1)\|_2 .
 \tag{DPU13}
\]
这是把两列真缓冲核放在一个算子范数两侧的 Cauchy 不等式。外段的相位模一。对外段未归一真权积分，用余长 \(r=1-a-b-2nd\)，开段核 \(W_r\)，得
\[
 \frac{\|W_r\|}{\mathcal X}
     \sqrt{\operatorname{Tr}W_{2a}\operatorname{Tr}W_{2b}}\le C .
 \tag{DPU14}
\]
余段可先略扩大到正长。即使原记录不保点规，也可在全片 Haar 上接合，缓冲核已含 Gauss 投影。由 DPU13–14，逐行先取频率上确界再积分成立。缩小记录只对外段作条件平均。也可先在有理频率取可数上确界，再用有限测度的特征函数连续性。

### 3.2　未读弧内的真实时间边

对任意固定 \(N>0\)，可用正次测度 \(\bar P_i\le P_i^B,\bar Q_i\le Q_i^B\)，两侧删去总质量至多 \(C e^{-cV}\)，使 \(\bar\delta_i=\bar P_i-\bar Q_i\) 满足
\[
 \boxed{\quad
 \sum_{i\in\mathcal I_g}\int
   \sup_{t\in\mathbb R}(1+|t|)^N
        |\widehat{\bar\delta}_i(t,y)|\,d\lambda(y)
                         \le C_N e^{-c_4G}.
 \quad}\tag{DPU15}
\]
可先固定 \(N=2\) 用于后面的全部比较。低频上 DPU13–14 只需另付 \(C X(1+T)^N\)，由 \(G/\ell\to\infty\) 吸收。低频删去的质量也只乘 \((1+T)^N\)。

证明高频。任选一条缓冲的严格内部，选横坐标均偶的时间边 \(\gtrsim V\) 根，避开缝截口。它们互不共面，给全部网外边后独立，所有 \(B_i,Y\) 已知。每根的作用贡献为常数加 \(w/\sqrt V\)，
\[
 q_s(w)\propto e^{-w}\sqrt{w(2s-w)}\,{\bf1}_{0<w<2s},
                    \qquad s=\beta|\text{六钉}|.
 \tag{DPU16}
\]
按 DFL21–23 删去不足半数 \(s\ge3\beta\) 的网外场。坏星每只耗至少三份面缺损，普通分母由单位元边箱从下控制，故在两个圆上各自总费用至多 \(C e^{-c\beta V}\)。给好外部，每只好根在固定区间有共同正均匀分量，且其未缩放密度单峰、峰高一致有界。前者给单根模 \(\le\exp[-c\min(t^2/V,1)]\)，后者由分部积分给 \(C\sqrt V/|t|\)。在 \(|t|\ge\sqrt V\) 留 \(\lceil N\rceil+2\) 根用后者，余根用前者，故对任一好网外场有
\[
 \sup_{|t|>T}(1+|t|)^N
 \prod_{e\ {\rm 网内}}|\widehat q_{s_e}(t/\sqrt V)|
                    \le C_N(e^{-cT^2}+e^{-cV}) .
 \tag{DPU17}
\]
在 \(T<|t|\le\sqrt V\) 直接用全部好根。因 \(T^2\asymp G\)，在真外部积分并按互斥号相加即证 DPU15。删去的是已知网外事件，故条件独立并未被截断所破坏。

还有一项适用范围。允许记录 \(Y\) 确定整圆的实标记系数 \(b_p(Y)\)，\(|b_p|\le1\)，两边读取
\(\beta\sum b_p(Y)(1-\epsilon_p\Re U_p)/\sqrt V\)，普通时 \(\epsilon_p=1\)。只要缓冲中有一张预定的上述正比例网，每根的六张面都带同一系数且绝对值有统一正下端，DPU15 仍成立。给外段后该系数已定，DPU7–13 对所有这样的表一致，DPU17 只把每根的频率乘以相应系数。下文述及普通 \(Q\) 时，DPU2 中猜号用的依然是**未标记**总作用。

### 3.3　任意周期、碎片和实轴区间

写 \(D_{g}(Z,Y)=\|P_{Z,Y}-(\mu_g)_{Z_g,Y}\|_{\rm var}\)，此处 \(Z\) 是所选的作用读法，\(Z_g\) 按相同规则。另用 \(D_g^{\rm jump}\) 表示 [SS21](../physical-sheet186/RATES.md) 的一次变号强度。对 \(Z=x\) 本身，DPU15 给连续密度版本
\[
 \sum_i\int \sup_z
     |d\bar\delta_i(z\mid y)/dz|\,d\lambda(y)\le C e^{-c_4G} .
 \tag{DPU18}
\]
对 \(M_i(y)>0\)，把两侧同一行映到周长 \(M_i(y)\) 的圆上，移原点可任取。第 \(k\) 个系数为 \(\widehat{\bar\delta}_i(2\pi k/M_i(y),y)\)。按归一 Haar 作 Fourier 级数，绝对和控制密度一范。故
\[
 \sum_i\|(\bar\delta_i)_{z\bmod M_i(y),y}\|_{\rm var}
        \le C(1+\sup_{i,y}M_i(y))e^{-c_4G} .
 \tag{DPU19}
\]
因为 \(\sum_{k\in\mathbb Z}(1+2\pi |k|/M)^{-2}\le1+C M\)。每个可测周期直接代入 DPU15。这里先给记录选择周期，整张取余表可以用任意测试，包括周期极小的情形。

取共同读法 \(M(Y)\le R\)。对任一事件先在普通侧只留 DPU6 的固定好号和好网，再在缝侧只留 \(\bar Q_i\)。按 DPU19 求和。两侧总量一与 \(\tau_g\le1\)，差的变差至多正部两倍。由 DPU2，
\[
 \boxed{\quad D_{g}(x\bmod M(Y),Y)
        \le C_\alpha\{Q+X^{-1+\alpha}+(1+R)e^{-c_4G}\} .\quad}
 \tag{DPU20}
\]
此处行依赖的周期只用于 DPU19 的分号比较，未给共同事件一个额外未知的真号。

**一次读完整的多室作用向量。** 取固定 \(r\)，把 DPU17 后的标记改为 \(\mathbf b_p(Y)\in\mathbb R^r,\ \|\mathbf b_p(Y)\|\le1\)，作用向量记 \(\mathbf x\)。在未读弧中预定 \(r\) 张各含 \(\gtrsim V\) 根的时间边网，合起来互不共面，每张网所有六钉星上的六面系数同为 \(\mathbf b_j(Y)\)。要求以这 \(r\) 个向量为列的矩阵最小奇异值有统一正下端。网也可在核心弧中，因 \(B_i\) 只读切向边，仍须避开缝截口。于是
\[
 \left\|P_{(\mathbf x_j\bmod M_j(Y))_{j=1}^r,Y}
      -(\mu_g)_{(\mathbf x_{g,j}\bmod M_j(Y))_{j=1}^r,Y}\right\|_{\rm var}
 \le C_{\alpha,r}\left\{Q+X^{-1+\alpha}+
        e^{-c_r G}\sup_y\prod_{j=1}^r(1+M_j(y))\right\}.
\]
确实 \(t\in\mathbb R^r\) 的每面实频率 \(|t\cdot\mathbf b_p(Y)|\le\|t\|\)，DPU7–14 对全部方向一致。高频至少有一张网满足 \(|t\cdot\mathbf b_j(Y)|\ge c\|t\|\)，在这张网用 DPU17，其余只用模一上端。可预删任一网不合格的外部，低频仍按原核加总删量。取 \(N>2r\)，按 \((1+\|t\|)^{-N}\le\prod_j(1+|t_j|)^{-N/r}\) 给 DPU19 的级数求和。相同证明给向量版 DPU18、21，以体积代长度。例如取十六个边长半周的相邻盒，各面按起点归一盒，系数为相应单位坐标。令未读时间弧在时间两半内均占固定正长度，即可在各盒深处各放一张网。各室共用的边仍全部保留，未对室与室断言条件独立。要使末项消失，须控制 \(\prod_j(1+M_j)\) 的增长。若在**同一个**实数上同时取两个无理比周期，取余对已是单射，星网的满秩条件也恰好失败。

若给 \(F,Y\) 后报可测碎片集 \(E_{F,Y}\subset\mathbb R\)，每份总长 \(\le R\)，令 \(e=P(x\notin E_{F,Y})\)。在普通侧另删未命中，只对命中部分用 DPU18，缝侧同期少算该行的同一个集合，得
\[
 \begin{split}
 D_g(x,Y)&\le 2P(gF\ne F)+2e+C_\alpha(X^{-1+\alpha}+R e^{-c_4G}),\\
 \|(P{\bf1}_{gF=F})_{x,Y}-(\mu_g)_{x_g,Y}\|_{\rm var}
   &\le 2e+C_\alpha\{X^{-1+\alpha}+R e^{-c_4G}
                         +(1+D_g^{\rm jump})/X\}.
 \end{split}\tag{DPU21}
\]
末行以固定号侧的正部为准，另加两测度质量差的绝对值，由 SS16–21。只有这行使用一次变号总量。可用 \(A\) 报名单，失配并入余项。对 \(R\le e^{c_4G/2}\)，长度项可并入 \(O_\alpha(X^{-1+\alpha})\)。

普通圆给 \(F,Y\) 后 \(x\) 有条件密度 \(f_{F,Y}\)，由未读段一根时间边及六钉几乎处处非零即可。取 \(E_{i,y}=\{f_{i,y}>e^{-c_4G/2}\}\)。因此
\[
 \boxed{\quad
 D_g(x,Y)\le 4Q+2P\{f_{F,Y}(x)\le e^{-c_4G/2}\}
                                  +C_\alpha X^{-1+\alpha}.
 \quad}\tag{DPU22}
\]
若左端有正下端且 \(Q\to0\)，则给任意上述资料后都无法用总长 \(e^{c_4G/2}\) 的名单以趋一概率报中。对任何可测中心 \(m(F,Y)\)，\(|x-m(F,Y)|>e^{c_4G/2}/2\) 都有固定正概率。反之若总长名单成立，按 [DCR37–40](../physical-current187/README.md) 取贯通时间和一根 \(g_j=1\) 空间轴的伴随管，横宽 \(w=\lceil C'(1+\sqrt{\log L/\beta})\rceil\)，两圆的管内选择位误率趋零。由 DFL53，若 \(Q\to0\)，使用 \((x,Y)\) 的任意猜法在 \((P+\mu_g)/(1+\tau_g)\) 下对该位错率至少 \(1/2-o(1)\)。使用 DPU20 的取余数时不要求名单。管绕满时间，不能把它本身并入 \(Y\)。

另可直接检验区间。在每个 \(i,y\) 取有限或可数个互不交的有限区间，长为 \(r_j(i,y)\)。按区间的 Fourier 变换模 \(\le\min(r,2/|t|)\)，
\[
 \sum_i\int \left|\bar\delta_i\!\left(\bigcup_j I_j(i,y)\mid y\right)\right|
          d\lambda(y)
       \le C e^{-c_4G}\sup_{i,y}\sum_j\log(1+r_j(i,y)).
 \tag{DPU23}
\]
确实针对单区间与 \((1+|t|)^{-2}\) 相乘后在 \(1/r\) 处分开积分即可。这里控制的是区间事件的有符号差，不能将一整条长区间内的任意子事件也按相同对数收费。

对共同取余读法，DPU21 末行的论证用 DPU19 并取 \(e=0\) 即可。令 \(Z\) 为该读法，或者为有上述名单的实数，按适用情形取 \(e\)。用 \(\|P_{Z,Y}-(P{\bf1}_{gF=F})_{Z,Y}\|_{\rm var}=P(gF\ne F)\)，得到
\[
 \left|D_g(Z,Y)-P(gF\ne F)\right|
  \le 2e+C_\alpha\{X^{-1+\alpha}+(1+R)e^{-c_4G}
                                      +(1+D_g^{\rm jump})/X\}.
 \tag{DPU24}
\]
这是普通分母下的质量比较。DPU20 在移动号已很少时可免去一次项费用。没有把 \(\mu_g\) 改成除以 \(\tau_g\) 的概率。

### 3.4　从无缝小盒的十六重卷积查整轴名单和正下端

本节换回 DFL2–3 的 \(A,p_i^A=P(A=i)\)，记
\[
 \rho_i={\cal L}(x\mid A=i),\qquad
 \sigma_i={\cal L}(x_{[0,L/2)^4}\mid A=i),\qquad
 d_{i,\nu}=\frac{d(\sigma_i^{*16}*\eta_\nu)}{dz} .
 \tag{DPU25}
\]
这里 \(x_D\) 只计起点在 \(D\) 内的整张正面，系数 \(\beta/L^2\)。选 \(0<\nu\le1\)，\(\eta_\nu\) 为 DFL31 的概率密度 \(g_\nu\) 所给的律，其 Fourier 支撑在 \([-\nu,\nu]\)。也可取 \(\nu=1,\eta_1=\delta_0\) 完全不加噪声。只在本节取 \(0<\alpha<1/2\) 并沿用 DFL14 的共同保留号，删去 \(O_\alpha(X^\alpha)\) 行。

沿 DFL24–26 的四层对折，每个内部节点 \(D\) 都在沿用全周的一个轴上切一半。写 \(K_{D,i}(t)\) 为 DFL13、20、22 中该法向、该横向标记、长度 \(L/8\) 的受限调平相位核，仍以 B11 原函数在两端给号。记 \(H_{D,i}=K_{D,i}(0)\)。给两端后用同一真实短桥独立填两次，读标记部分的作用 \(U_D,U_D'\)。定义
\[
 \begin{split}
 \chi_{i,\nu}
 &=\sum_D\iint H_{D,i}(a,b)^2
          E[e^{-\nu |U_D-U_D'|}\mid a,b]\,da\,db\\
 &=\sum_D\int_{\mathbb R}\frac{\nu}{\pi(\nu^2+t^2)}
                   \|K_{D,i}(t)\|_2^2\,dt\le C .
 \end{split}\tag{DPU26}
\]
端点底为片 Haar。平方是逐点平方，两份桥共用端点，权未另归一。第二行由 \(e^{-\nu|z|}\) 的 Fourier 反演，末界用 DFL14。这里最多十五种短段。整圆实史和短桥共用同一格步、同一裸耦合和同一实调平。

保留 DFL25–26 的换轴项 \(\mathcal R_i\)，有
\[
 \boxed{\begin{gathered}
 \rho_i*\eta_\nu-d_{i,\nu}(z)\,dz
          =\mathcal R_i*\eta_\nu+E_{i,\nu}(z)\,dz,\qquad
 \sum_{\rm 保留}p_i^A\|\mathcal R_i\|_{\rm var}\le C Q,\\
 \|E_{i,\nu}\|_2^2\le
     C_\alpha\frac{\nu}{G^2}\big(\chi_{i,\nu}+X^{-\alpha/16}\big).
 \end{gathered}}\tag{DPU27}
\]
核对第二行。单切分的相位误差在 \(|t|\le T_0=B_0\sqrt\ell\) 上由 DFL20 给
\(C_\alpha[(1+t^2)\|K_{D,i}(t)\|_2^2/G+X^{-\alpha/16}]\)。无噪声时，DFL22 给 \((1+t^2)^3\|K_{D,i}(t)\|_2^2\le C\)，故首项平方可积至 \(C_\alpha\chi_{i,1}/G^2\)。余项平方乘 \(2T_0\) 仍为 \(O_\alpha(X^{-\alpha/16}/G^2)\)。更远处用 DFL23 的一范和相位模上端二，先选 \(B_0\) 大。加噪声时，在 \(|t|\le\nu\) 上有 \(1\le 2\pi\nu\cdot\nu/(\pi(\nu^2+t^2))\)，故首项平方积分至多 \(C_\alpha\nu\chi_{i,\nu}/G^2\)，余项只乘 \(2\nu\)。最后按 Plancherel 和每次卷积的概率收缩相加。所有换号和换轴误差都在第一行的一范中，未拿 \(\chi\) 支付换轴。

取任意逐号碎片 \(E_i\)，令
\[
 \begin{split}
 W_\nu&=\sum_{\rm 保留}p_i^A |E_i|(\chi_{i,\nu}+X^{-\alpha/16}),\\
 \mathfrak B(v)&=\int\Big(\sum_i p_i^A v_i(z)-\max_i p_i^A v_i(z)\Big)\,dz,\\
 \mathfrak B((d_{i,\nu}{\bf1}_{E_i})_i)
 &\le P\{l(x+N_\nu)\ne A\}
       +C_\alpha\big(Q+X^{-1+\alpha}+\sqrt{\nu W_\nu}/G\big),
 \qquad N_\nu\sim\eta_\nu .
 \end{split}\tag{DPU28}
\]
\(l\) 是 DPU2 的原众数，噪声独立。取该猜法在每行的错误集与 \(E_i\) 交，再用 DPU27 和两次 Cauchy。删行按先验付。无噪声时首项至多 \(Q\)，只要 \(W_1=o(G^2)\) 且左端有正下端，便有 \(Q\) 正下端。可把 \(W_\nu\) 上估为 \(C\sum_i p_i^A|E_i|\)，于是只用一只小盒的给号表就够。若加噪声且 \(\nu W_\nu=o(G^2)\)，左端至少 \(b>0\)，则按 DFL32 前的原号稳定性有 \(Q\ge c_b e^{-C_b/\nu^2}\)。

同样用 DPU27 比较名单的命中事件。令 \(R=\sup_i |E_i|\)，\(e_d=\sum_i p_i^A\int_{\mathbb R\setminus E_i}d_{i,\nu}\)，得
\[
 D_g(x,Y)\le C_\alpha\big(Q+e_d+X^{-1+\alpha}
                           +\sqrt{\nu W_\nu}/G+R e^{-c_4G}\big).
 \tag{DPU29}
\]
确实 \(P(x+N_\nu\notin E_A)\le e_d+C_\alpha(Q+X^{-1+\alpha}+\sqrt{\nu W_\nu}/G)\)。固定每一噪声值，将所有名单平移回去，用 DPU21 首行再平均，左边一直是无噪声真表。比如取 \(E_i=\{d_{i,\nu}>\lambda\}\)，\(\lambda=a_X\nu/G^2\)，\(a_X\to\infty\)，若 \(1/\lambda\le e^{c_4G/2}\)，则仅需 \(Q+e_d\to0\) 即得整轴不可辨。无噪声时同样可取 \(\lambda=a_X/G^2\)。

检验新旧长度的差别。若各号的一盒示表都为 \([0,G^{3/2}]\) 上均匀律，则无噪声十六卷积满足
\[
 \|d_{i,1}\|_\infty\le G^{-3/2},\qquad
 {\rm supp}\,d_{i,1}\subset [0,16G^{3/2}],\qquad
 \mathfrak B((d_{i,1})_i)=1-\max_i p_i^A .
 \tag{DPU30}
\]
对每个固定 \(C>0\)，DFL29 中 \((d_{i,1}-C/G)_+\) 最终全为零。DPU28 却能保留全表。这个示例只检验两种判据的读数，未断言原小盒服从该律。若在真表中检出固定正错质量，DPU3 仍要扣除 \(C_h(m_A)\)。

上式还能接回 DFL34–37 的带号压力。取无噪声，令 \(b_{ig}\) 为 DFL34 的同一列系数，固定号处为 \(\mathcal X P(F=i)-1\)，移动号处为一次变号强度。在 [CG4](../physical-crossing187/PROBE.md) 的四向局部插入前提下，
\[
 \sum_i |b_{ig}|\le
 C_\alpha\left[1+\sqrt{X\left(Q+X^{-1+\alpha}
                              +e_d+\sqrt{W_1}/G\right)}\right].
\]
用 DPU28 先给截表选最优解码，再把 \(e_d\) 添回全表。对每个报出的号取其 \(b_{ig}\) 的符号。DFL34 给带号和上端，错误损失由 \(\sum_i b_{ig}^2\le C\)、原号先验下端及 Cauchy 支付。额外号另付常数。这里同时用到小盒插入与原轴号的真实误率。

## 4　厚室作用可检出多大的差

在普通圆上选固定 \(k\ge2\) 个室，沿一根空间轴 \(x_1\) 各占一条弧，互隔固定正隙，时间都在同一宽严格小于 \(1/4\) 的弧中。在 \(y,z\) 方向可绕满。用 \(D_j\) 记各室标出的正面起点，标记面及所有所需原边均在对应带内。令
\[
 U_j=\frac{\beta}{\sqrt V}\sum_{{\rm base}(p)\in D_j}(1-\Re U_p),\qquad
 U=(U_1,\ldots,U_k).
 \tag{DPU31}
\]
每室内须有预定 \(\gtrsim V\) 根互不共面的时间边，所触六面全部受标，星在本室内。任意固定正边长盒稍退两格即可。边界面只按起点一次计。给普通 \(F=i\)，取 \(U\) 的真联合律 \(\nu_i\)，各边缘 \(\sigma_{ij}\) 和 \(\mu_i=\bigotimes_j\sigma_{ij}\)。零先验行任填。本节 \(\mu_i\) 的下标是号，和上节的缝测度分开。

### 4.1　只用四个时间位置

令 \(R_j\) 为第 \(j\) 室除网内时间边以外的全部必要原边，包含每根的六钉。给全部网外场后，\(F\) 已知，室内时间边按 DPU16 相互独立，各室只需自己的 \(R_j\)。这是由同一原律条件化得到。取 \(G_j\) 表示该室至少一半根合格的网外事件。置
\[
 h_j(t,R_j)={\bf1}_{G_j} E[e^{itU_j}\mid\text{全部网外场}],\qquad
 |h_j(t,R_j)|\le C_N(1+|t|)^{-N}.
 \tag{DPU32}
\]
这是 DPU17 连同低频界。置 \(\nu_i^+\) 为 \(\nu_i\) 在所有 \(G_j\) 下保留的次表，\(\mu_i^+\) 为各自保留 \(G_j\) 的边缘次表之积。对 \(\Delta_i^+=\nu_i^+-\mu_i^+\)，
\[
 \sum_i p_i\big(\|\nu_i-\nu_i^+\|_{\rm var}
               +\|\mu_i-\mu_i^+\|_{\rm var}\big)\le C e^{-cV}.
 \tag{DPU33}
\]
没有将边缘另归一。错误只按原先验平均支付。

在 \(R_1,\ldots,R_r\) 上写 \(\Gamma_{ir}\) 为给 \(i\) 的联合律减去前 \(r-1\) 份的**联合**边缘与第 \(r\) 份边缘的积，\(2\le r\le k\)。前面各室可包进避开第 \(r\) 室的补弧，退一点仍有两处固定正隙。对这两个报告按 RU8–10 作两列四位置移动，便有
\[
 \left\|\sum_i p_i\Gamma_{ir}^{\otimes2}\right\|_{\rm var}\le C_k/X,\qquad
 \sum_i p_i|\Gamma_{ir}f|^2\le C_k\|f\|_\infty^2/X .
 \tag{DPU34}
\]
对复函数用 \(f\otimes\bar f\)。这里只用前缀和末室两列，时间宽的限制与室数无关。RU8 中的四次移动以忘号的原律比较，保号的时间分拆再换回本号边缘。这里没有把移动前后的号逐场等同。

由条件热浴，对任意 \(t\in\mathbb R^k\)，
\[
 \begin{split}
 \widehat{\Delta_i^+}(t)
  &=\sum_{r=2}^k
     \Gamma_{ir}\Big(\prod_{j\le r}h_j(t_j,R_j)\Big)
       \prod_{j>r}E[h_j(t_j,R_j)\mid F=i],\\
 \boxed{\quad \sum_i p_i|\widehat{\Delta_i^+}(t)|^2
      \le \frac{C_{k,N}}{X}\prod_{j=1}^k(1+|t_j|)^{-2N} .\quad}
 \end{split}\tag{DPU35}
\]
首行是前缀逐次展开。右侧末乘积可以依号变，只在 DPU34 之外按模支配。不能把一个依号变化的联合函数直接交给 DPU34。

### 4.2　任意逐号测试的体积费用

取共同预定满行秩 \(B:\mathbb R^k\to\mathbb R^r\)，最小奇异值有固定正下端，允许沿格改变。\(B=I\) 给完整多室向量，\(B=(1,\ldots,1)\) 给和。按 \(t=B^\top u\)，至少一项 \(|t_j|\ge c|u|\)，取 \(N>r\) 后用 Plancherel，
\[
 \boxed{\quad B_*(\nu_i-\mu_i)=d_i(z)dz+\mathcal R_i,\qquad
  \sum_i p_i\int |d_i|^2\le C/X,\qquad
  \sum_i p_i\|\mathcal R_i\|_{\rm var}\le Ce^{-cV} .\quad}
 \tag{DPU36}
\]
这里 \(d_i\) 是 \(B_*\Delta_i^+\) 的有符号密度，未保留部分由 DPU33 支付。任意按号选测试 \(|f_i|\le1\)，支持在相应 \(E_i\) 上，\(R=\sum_i p_i |E_i|\)，由两次 Cauchy，
\[
 \sum_i p_i\left|\int f_i\,d B_*(\nu_i-\mu_i)\right|
                    \le C\sqrt{R/X}+Ce^{-cV}.
 \tag{DPU37}
\]
碎片数不计。即使所有 \(f_i\) 合起来的响应矩阵满秩仍成立。也可用 \(\sum p_i\|f_i\|_2^2\) 代 \(R\)。若每份体积至多 \(R\)，单行绝对差平方的先验平均至多 \(CR/X+Ce^{-cV}\)。

令 \(b_i\) 为 \(B_*\mu_i\) 的密度。原边缘每份有密度，给网外场后留一根六钉非零的时间边即可。满行秩推前保绝对连续。取 \(D_B=\sum_i p_i{\rm TV}(B_*\nu_i,B_*\mu_i)\)，则
\[
 \begin{split}
 D_B &\le \sum_i p_i\int_{\{b_i\le\lambda\}} b_i
               +C(\lambda X)^{-1/2}+Ce^{-cV},\qquad\lambda>0,\\
 D_B &\le C_k(Q+X^{-1}).
 \end{split}\tag{DPU38}
\]
首行取 \(\mu_i-\nu_i\) 的正部，密度大的区域体积至多 \(1/\lambda\)，故只需估**乘积侧**的小密度质量。末行把真票换成 \(F_{x_1}\)，在空间轴上用 [XD67](../physical-diagonal176/MULTI.md) 按真实分离带拆开，再逐个边缘换回。两种票的先验相同，由 DPU2 每次只付 \(O(Q+1/X)\) 的联合误率，沿同一张表取条件边缘的加权变差也受此控制。若 \(D_B\ge b>0\)，取 \(\lambda=C_b/X\)，则乘积侧密度 \(\le C_b/X\) 处有固定正质量，且
\[
         c_k D_B-C_k/X\le C_h(m_A)+C(1-\Gamma_{m_A}).
 \tag{DPU39}
\]
在 DPU38 中把首行反过来，由乘积表很散直接推断 \(Q\) 大，是无效的。若进一步使用本轮 NC4 的正半桥，固定正隙下 \(D_B\) 已趋零，DPU39 在这里仅说明两组输入各自的必要条件。

若在 \(r\) 维各取**共同预定**周期 \(M_a>0\)，记取余映射为 \(T_M\)。DPU35 在 \(u_a=2\pi l_a/M_a\) 取值，用归一 Haar 的 Parseval 及概率间的 TV 上端，得
\[
 \boxed{\qquad
 \sum_i p_i\,{\rm TV}\big((T_MB)_*\nu_i,(T_MB)_*\mu_i\big)^2
      \le \frac{C}{X}\prod_{a=1}^r(1+M_a)+Ce^{-cV}.
 \qquad}\tag{DPU40}
\]
确实 \((1+|u|)^{-2N}\le\prod_a(1+|u_a|)^{-2N/r}\)，各自求和。此处频率可数求和后，检验可随号变化；周期与投影仍须共同选定。若只在预定有限张周期表中按号择优，首项可按表相加。DPU20 用了两段额外缓冲，不能把该处的自适应周期直接移来。

### 4.3　收缩的真隙和贴回去的原场代价

仍有共同时间宽严格小于 \(1/4\)，室数固定，预定室内星网始终占固定正比例。允许空间弧随格扩大，两处空隙均至少为 \(s\)，其中 \(K_*\ell^{-1/3}\le s\le1/4\)。在 [XD8](../physical-diagonal176/CUTS.md) 中，真空弧长 \(a\ge s/4\)，整格切向偶平移为 \(V_h\)。有
\[
    \|W_a(V_h-I)\|_1\le C e^{C/s^3}.
 \tag{DPU41}
\]
确实在 \(\lambda\ge-1\) 中非平移不变根数至多常数，用一固定正时的非零动量热权即可。窗外 \(\sum_{\lambda<-1}e^{a\lambda}\) 用 B1 的 \(\operatorname{Tr}W_a-X\) 及窗内的 \(\sum\lambda,\sum\lambda^2\) 支付。具体在 \(s/8\) 与 \(s/4\) 间取一个实际步 \(a_0\)，右端可先写 \(C(1+\sum_{\lambda<-1}e^{a_0\lambda})\)，只在 \(a_0\) 用 B1。若只用 \(K_\alpha\ell^{-1/3}\) 附近一个下端步的短时迹，则对所有更宽的隙统一沿用该下端的费用，不要求任意中间时长的短时迹。\(K_*\) 先取大，格步舍入耗用至多 \(s/4\)。

RU8 的两列从同位移到错位及只移回一份，沿 \(x_1\) 的两道空弧处均可用 DPU41。把较窄报告反移到较宽弧中时沿 \(t\) 的各个间隙仍固定为正，必要时把接收弧加宽几格。时间上分拆两份、三份、四份和换回原票也都用固定隙。因而 DPU34 两式的 \(1/X\) 可换成
\[
                  A_s=C e^{C/s^3}/X .
 \tag{DPU42}
\]
于是 DPU35–37、40 按相同替换成立。DPU38 仅在这里沿用第一行，并将 \((\lambda X)^{-1/2}\) 换成 \(\sqrt{A_s/\lambda}\)。第二行在第 4.2 节只用固定空间隙，未把 XD67 的保号时间分拆直接改成变隙。选 \(s=K_\alpha\ell^{-1/3}\) 并先取 \(K_\alpha\) 足够大，有 \(A_s\le C_\alpha X^{-1+\alpha}\)。

现在把第 \(j\) 室再接上切去的面，原始室作用为 \(U_j+Z_j\)，允许各原始室首尾相接，正面按起点归属。星网深在剩余室内，故 \(Z=(Z_j)_j\) 全由网外场决定。给 \(R=(R_j)_j,F=i\)，在同一普通真实条件律上保留 \(Z\)，再任取一个耦合到 \(\widetilde Z\)，要求
\[
 \mathcal L(\widetilde Z\mid R,F=i)=
                  \bigotimes_j\kappa_j(R_j,\cdot),\qquad
       b_s=E\sum_j\min\{1,|Z_j-\widetilde Z_j|\}.
 \tag{DPU43}
\]
\(\kappa_j\) 必须是共同的单室规则，不以 \(i\) 为额外输入。可直接取各自原律 \({\cal L}(Z_j\mid R_j)\)，也可取任意单室预测值。按 \(R,F,Z\) 接私币实现耦合，不能再读网内边。这里的 \(R\) 是报告向量，以下改用 \(R_*\) 表示平均体积。记 \(\nu_i^0,\mu_i^0\) 为原始室的联合律和原始各边缘的积，\(\widetilde\nu_i,\widetilde\mu_i\) 为改用 \(\widetilde Z\) 后的对应表。则
\[
 \sum_i p_i\{{\rm TV}(\nu_i^0,\widetilde\nu_i)
           +{\rm TV}(\mu_i^0,\widetilde\mu_i)\}\le C b_s+C e^{-cV}.
 \tag{DPU44}
\]
给全部网外边和私币后，每只好根含固定正质量的单位区间均匀分量。在每室独立挑出这些分量，除去概率 \(Ce^{-cV}\) 的例外，每室有 \(\gtrsim V\) 只。选中根的和除以 \(\sqrt V\)，密度单峰、上端有界，见 [DTX32–33](../physical-twist183/README.md) 的真网证明，故平移 \(h\) 的 TV 至多 \(C\min(1,|h|)\)。给各室剩余噪声后按坐标相加即得联合项，单坐标和乘积伸缩给第二项。常数只需原先固定的星网比例。耦合不必让 \(Z_j\) 真正独立。

\(\widetilde\nu_i,\widetilde\mu_i\) 在 DPU32 中仅把 \(h_j(t,R_j)\) 乘上 \(\widehat\kappa_j(R_j,t)\)，因而 DPU42 适用。令 \(D_B^0\) 按 DPU38 定义于原始室。择任意名单 \(E_i\subset\mathbb R^r,\ R_*=\sum p_i|E_i|\)，取 \(\mu_i^0-\nu_i^0\) 投影后的正部，得
\[
 \boxed{\begin{aligned}
 D_B^0
 &\le\sum_i p_i (B_*\mu_i^0)(E_i^c)
              +C\{b_s+\sqrt{R_* A_s}+e^{-cV}\},\\
 \sum_i p_i {\rm TV}\big((T_MB)_*\nu_i^0,(T_MB)_*\mu_i^0\big)^2
 &\le C\left\{b_s+A_s\prod_a(1+M_a)+e^{-cV}\right\}.
 \end{aligned}}\tag{DPU45}
\]
第二行用 DPU40 及 TV 至多一。DPU45 的首个右端只需要原始乘积表的名单。若原始室有固定差且乘积表有漏率趋零、\(R_* A_s\to0\) 的名单，或在 \(A_s\prod_a(1+M_a)\to0\) 的周期上仍有固定差，则每一种 DPU43 的原场条件耦合都须有正费用。即使切下部分所占体积分数趋零也不能自行略去它。

若另沿同轮 [NC4、NC29–30](../physical-corridor189/README.md) 的正半桥输入和对齐，则在每个**固定** \(s>0\) 上，\(\widetilde\nu_i\) 到 \(\widetilde\mu_i\) 的原权平均 TV 已趋零。可直接在各室全部原边上用 NC4，后接从 \(R_j\) 出发的独立 \(\kappa_j\)。因此对任意原始相邻室，有 \(\limsup D_I^0\le C\liminf_{s\downarrow0}\limsup b_s\)，\(I\) 为恒等投影。这条迭代限序不收体积。DPU41–45 给的是能与 \(X\) 同时改变的空间隙尺度。下面的有限字符反查只针对交换和平滑，不具备 NC 的斜向正半桥。

## 5　反查多室的长度尺度

取奇素数 \(p\)，\(X=p\)，号 \(i=1,\ldots,p-1\) 均匀。\(a,b\) 取 \(0,\ldots,p-1\)。令 \(s=a+b\bmod p\)，
\[
 f_i(s)=\cos(2\pi i s^2/p),\qquad r_i=p^{-1}\sum_s f_i(s),\qquad
 \nu_i(a,b)=p^{-2}\{1+\xi(f_i(s)-r_i)\},\quad 0<\xi<1/2 .
 \tag{DPU46}
\]
两边缘均匀。每一行严格正。对 \(i\ne0\)，任意线性频率 \(l\bmod p\) 的归一二次指数和模为 \(p^{-1/2}\)，只需将模平方按两个数之差分组，非零差上一次字符和消失。故
\[
 |r_i|\le p^{-1/2},\qquad
 {\rm Var}_s f_i(s)\ge(1-p^{-1/2})/2-1/p,\qquad
        {\rm TV}(\nu_i,\mu_i)\ge \xi\,{\rm Var}_s f_i(s)/4 .
 \tag{DPU47}
\]
最后用 \(|f_i-r_i|\le2\)。给任意两列模至多一的离散函数 \(A(a),B(b)\)，在 \(s\) 上按字符展开 \(f_i-r_i\)，零频为零，非零系数模至多 \(p^{-1/2}\)，两列归一 Fourier 系数各自平方和至多一。于是
\[
      |(\nu_i-\mu_i)(A\otimes B)|\le \xi p^{-1/2}.
 \tag{DPU48}
\]
这覆盖所有连续实相位，包括并非整频的读数。

另一方面，令 \(\Delta_i=\nu_i-\mu_i\)。双份均匀底下，\(E_i f_i(s)f_i(t)\) 为两个 \(\big[p{\bf1}_{s^2\pm t^2=0}-1\big]/(p-1)\) 的平均。每个等式按独立均匀 \(s,t\) 的概率至多 \(2/p\)。在两坐标各减均值，一范各至多放大二倍，所以
\[
 \left\|E_i\Delta_i^{\otimes2}\right\|_{\rm var}
                         \le 12\xi^2/(p-1) .
 \tag{DPU49}
\]
固定 \(m\) 次非空乘积同理，展开余弦后每项只有一次条件 \(\sum\pm s_j^2=0\)，固定其它坐标后至多两个根，逐坐标中心化只付 \(2^m\)。故固定次复制仍可有这种盲区。

在每室分别读 \(ha+N_1,hb+N_2\)，\(N_j\) 独立，可各取 \(\lfloor V/16\rfloor\) 只 DPU16 的 \(s_e=6\beta\) 真单根变量扣均值后除以 \(\sqrt V\) 的和。其方差有统一上端，因 \(s_e\ge3\) 时从固定区间估分母、从 \(e^{-w}\sqrt w\) 估二阶矩即可。DPU48–49 经逐室加噪保留。取固定充分大 \(h\)，精确和除以 \(h\) 取最近整数再模 \(p\)，两边错率均至多 \(C/h^2\)。由 DPU47，单是作用和在周期 \(hp\) 上仍有固定正的平均 TV。实轴上把取整限制在 \([-h,(2p-1)h]\) 也够，长度 \(O(X)\)。因此 DPU37、40 在这类条件表上的尺度不能仅靠平滑或全实频率小误差改成任意长度。这里没有构造四向同根的 Wilson 场。

## 6　反查奇部耗散能否直接给整轴

本节给一个**齐次一步正核**。它保留 \(X\) 个近静止号、奇部真实实谱、DPU7 和每步独立真单根噪声。它的全部实频率缝差都很小，精确总和却能辨缝。以下 \(X\) 取整数，\(G=(\log X)^{4/3}\)。

### 6.1　整数标记和符号

令 \(m=\lceil4G\rceil\)，\(N\) 为不小于 \(A m\) 的最小偶数，\(A\) 为一次选定的大常数。存在 \(N\) 个正整数 \(d_a\le D\)，以及平衡号 \(\epsilon_a=\pm1\)，使
\[
 \begin{gathered}
 \log D=O_A(G),\quad
 \text{所有不超过 }m\text{ 项的无序可重复和各不相同，含空和},\\
 \sum_a\epsilon_a=0,\qquad
      \sup_{t\in\mathbb R}|N^{-1}\textstyle\sum_a\epsilon_a e^{it d_a}|
                           \le 1/4 .
 \end{gathered}\tag{DPU50}
\]
证明取 \(B=\binom{N+m}{m},\ D=2 B^2\)。独立均匀取 \(d_a\) 于 \([1,D]\) 的整数。每对不同计数向量相等的概率至多 \(1/D\)，因为固定其它项后有一项至多一个解。并集小于一。\(\log D\le\log2+2m\log(e(N+m)/m)\)。将相邻位置两两配对，独立给一正一负的随机次序。实部或虚部是独立公平号乘以模至多二的系数之和，除以 \(N\)。由 \(\cosh v\le e^{v^2/2}\) 的指数估计，每个固定 \(t\) 超过 \(1/8\) 模的概率至多 \(4e^{-cN}\)。导数模至多 \(D\)，周期 \(2\pi\) 上取间距 \(\le1/(8D)\) 的网。因 \(\log D/N=O(\log(2+A)/A)\)，先选 \(A\) 足够大，即存在全网合格的符号。两步均为有限存在证明。

### 6.2　一步正核及真实闭合分母

取 \(L\) 为任意足够大的八倍数，使 \(L\ge X^4+(XDm)^2\)。状态为 \(i=0,\ldots,X-1\) 和一只二元实标架 \(b\)。\(C_g\) 翻 \(b\) 而保 \(i\)。令 \(J_s\) 为全一矩阵，
\[
 R=(1-\rho)I+\rho J_X/X,\quad \rho=X^{-3}/L,\qquad
 W=R\otimes[(1-p)I+pJ_2/2],\quad p=G/L .
 \tag{DPU51}
\]
这是严格正、对称、首根归一、正定的一步核。第二分量按如下真实路径增广。每步以 \(p\) 标记一次，均匀选 \(a\)，乘标架 \(\epsilon_a\)，无标记时不变。平衡性给 DPU51。每个固定 \(v>0\) 的实迹为
\[
 \operatorname{Tr}W^{vL}=
   [1+(X-1)(1-\rho)^{vL}]\,[1+(1-p)^{vL}]=X+O(1).
 \tag{DPU52}
\]
在 \(v=K_0\ell^{-1/3}\) 取实际整步时，后一根的总贡献至多 \(C X^{1-K_0}\)。三时 S1 的有效热秩为 \(X+O(1)\)，用作例子时 \(X\) 与该量相差有界。普通封口要求标架乘积 \(+1\)，带缝封口要求 \(-1\)，分母均为普通迹，故缝质量为 \([1-(1-p)^L]/[1+(1-p)^L]\to1\)。标签闭合与标架独立。普通或缝圆中有一次标签重选的质量至多 \(C L\rho\)，例如从均匀起点条件化，标签闭合概率至少 \((1-\rho)^L\)。

令 \(h=\log X\)，\(B_0=2mD+2\)。每步加入标量
\[
       h B_0 i/L+h\,{\bf1}_{\rm 标记} d_a+
                V^{-1/2}\sum_{e=1}^{\lfloor L^3/16\rfloor} w_e ,
 \tag{DPU53}
\]
\(i\) 取起点号，每个 \(w_e\) 独立同律，取 DPU16 的 \(s_e=6\beta,\ \beta=\log L\)。有标记才取 \(d_a\)。设 \(M(t)=N^{-1}\sum_a\epsilon_a e^{it d_a}\)。相位步的二元奇根乘子在去掉标签及热浴因子后为 \(1-p+pM(ht)\)，偶根相应去掉符号。由 DPU50，
\[
 |1-p+pM(ht)|\le1-3p/4,\qquad (1-3p/4)^2\le1-p,\qquad
           C(t)^*C(t)\preceq W .
 \tag{DPU54}
\]
末式因左端标签相位酉、\(R^2\preceq R\)、噪声因子模至多一，二元块在同一偶奇基中对角。故 DPU7 的能量损失项可取零。普通与缝整圆的 Fourier 差至多 \(C(1-3p/4)^L\le C e^{-3G/4}\)，再乘全部噪声特征函数的模。固定比例长弧亦有相应奇部指数衰减。

由 \(E\,2^{\#\mathrm{标记}}=(1+p)^L\le e^G\)，标记多于 \(m\) 的普通或缝质量至多 \(C e^{-(4\log2-1)G}\)，封口的分母有固定下端。全圆噪声扣已知均值后方差有界。无重选且标记至多 \(m\) 时，扣均值再除 \(h\) 取整，错率 \(O(h^{-2})\)。商和余数给起点号及整数和，DPU50 唯一确定全部标记计数，于是连标架乘积也恢复。故该模型
\[
 Q_{\rm model}\to0,\qquad
 \|P_{\rm 总和}-(\mu_g)_{\rm 总和}\|_{\rm var}\to2,\qquad
   \text{给号后长度 }O(h B_0)=e^{O(G)}\text{ 的名单可报中}.
 \tag{DPU55}
\]
若要对称两片号，取两端标签相同时给该标签，不同时按任一固定对称规则补，误率只增 \(O(L\rho)\)。这检验了 DPU11、15 的指数尺度。模型的稀有大标记和标签漂移并非四维 Wilson 面，缺四向交换和同史来源。它不能证明原史上会出现这种失配。

## 7　适用边界与复算

**自由场与紧圆。** 沿 [DFL59](../physical-filter188/README.md)、[NT §7.3](../physical-transfer188/README.md)。四维紧 \(U(1)\) 在一向全部边同时平移 \(\delta\)，面作用全不动，绕线角却加 \(L\delta\)。不能由总作用恢复这只平坦位。去规与谐和的自由 Maxwell 有 \(3n_c(V-1)\) 个欧氏实平方，\(n_c=1,3\)，\({\rm Var}(x)=3n_c(V-1)/(2V)\)。保留整数电磁通量时，固定横向 \(Z\) 而 \(x_b=Y_b\) 增长，三色通量因子按热比例 \(\varrho^{-3}\) 给三时比 \(64/27\)，固定 \(Y_b,Z\) 单长 \(x_b\) 则热秩有界。两序都逐形状先连续化。对去谐和首动量，
\[
 a_{\rm lat}E=2\operatorname{arsinh}\sin(\pi a_{\rm lat}/x_b),\qquad
 \lim_{a_{\rm lat}\to0}Y_bE=2\pi Y_b/x_b,\qquad
        \lambda_{\rm aux}^{(2)}=8\sin^2(\pi a_{\rm lat}/x_b).
 \tag{DPU56}
\]
故 \(x_b=Y_b\) 同比给 \(2\pi\)，固定 \(Y_b\) 后拉长 \(x_b\) 才给零。只长传递时间而固定空间时能量不变，三色只改重数。反动量对同比为 \(4\pi<32\)。

**其它模型与裸格。** 两味伴随 Dirac 的形式两圈式 \(2-40z\) 在 \(1/20\) 为零，不能单凭它判 Banks–Zaks 相。固定形状共形示表 \(K(s)=1+3q^s,\ 0<q<1\) 的三迹差为 \(3q(1-q)^2\)。热边界 \(\mathcal N=4\) 换轴须搬运反周期自旋结构，周期超迹不能取代正迹，积去物质后 DPU7 需重证。固定解禁闭临界热宽 \(Z_c=1/T_c\) 的三维 Ising 布局有 \(Z_c/u_j\to0\)，固定裸 \(N_\tau\) 先细化又有 \(N_\tau a_{\rm lat}\to0\)，都离开正紧形状。原格正弦余弦对在最低模与 \(k=\pi/2\) 处逐点平方和同为 \(2/V\)，后者辅助二次根却为四。裸格 \(1/\beta\gg L^{-2}\) 不能乘 \(a_{\rm lat}^{-2}\) 就充当物理质量。未删除原式 (58) 的乘子导数、有序色括号或混合项，未给 (59) 增添局部可测性结论。

**复算。** 在项目根运行以下命令，或在本目录执行 \(\texttt{python3 -IB check.py --lean}\)。

~~~sh
python3 -IB math_tools/handoffs/2026-12-15/physical-pulse189/check.py --lean
~~~

[确定性程序](check.py) 使用 Python 3、NumPy、SciPy 和现有 elan，只读取 [DPL 程序](../physical-pulse186/check.py) 的原格四元数与自由场对照。有限输入在内存中生成。复核普通与带缝正面、各室时间边和六钉、奇部迭代与带缓冲的迹、按记录选周期、同端点短桥积分、十六卷积、前缀分解和周期 Parseval、间隙耦合、二次字符、正核标记及物理边界。程序另查 64 份同端点短桥、448 个短桥频率、625 组多室相位、1,875 项前缀、780 组平移及 144 组条件耦合。DPU50 的渐近存在性由正文证明。程序对一个 256 标记实例精确核对 33,153 个空、单、双项和，并用浮点网格及 \(|M|^2\) 二阶导数上端 \(2\operatorname{Var}(d_a)\) 作频率反查，后者未作区间舍入证明。[Lean 稿](Audit.lean) 使用已有 Lean 4.32.0 和 Mathlib 缓存，警告作错，逐条读取 83 条声明的公理依赖并限标准三项。形式部分只核有限和与标量步骤。真实热尾、核估计、Fourier 反演、条件化及限序由正文和所引同史输入承担。无新生产链、下载或持久数据输出。
