# 第 105 轮独立审计　小空间真空斜率与最低簇

在 [SLOPE (38)–(43)](../physical-segments105/SLOPE.md) 和 [ROOTS (44)–(46)](../physical-segments105/ROOTS.md) 列出的纸面输入下，首项的符号、常数和真导数回传均成立。这里给一条独立证明，用四个实节点替代快高斯求导和势能凸性极限，用整函数和辐角原理替代外部实根定理。以下加强用到 (F8)–(F10)、(G1) 写明的幂次。

固定正有理三元组 \(\mathbf a\)，令 \(u=e^{-H},\ \ell=\log H\)。沿用 [PRESSURE](../physical-segments105/PRESSURE.md) 的全无限体积减法，
\[
 B_{\mathbf a}(H)=u^4(\textstyle\prod_i a_i)P(\infty,u\mathbf a),\qquad
 C_{\mathbf a}(H)=B_{\mathbf a}(H)-\frac1\nu\sum_{j=1}^\nu u E_j(u\mathbf a).
\]
\(E_j\) 是以首根归零的物理谱，含重数，\(\nu\) 为 [矩阵算子 (20)](../physical-segments105/TRANSFER.md) 的基态重数，\(\lambda_0=\lambda_0(\mathbf a)>0\) 为其基态能。记 \(O_\infty\) 为对每个固定 \(A>0\) 都是 \(O_A(H^{-A})\) 的误差。

**审计结论。** 对所有充分大 \(H\)，两函数局部实解析，且
\[
 \boxed{\displaystyle
   B_{\mathbf a}'(H)=C_{\mathbf a}'(H)+O_\infty
      =\frac{\lambda_0}{3c_G^{1/3}}H^{-4/3}
            \big[1+O(H^{-11/160})\big].}                         \tag{D1}
\]
另有 \(B_{\mathbf a}-C_{\mathbf a}=O_\infty\)，且对 \(d=1,2,3\)，
\[
 \boxed{\displaystyle
 C_{\mathbf a}^{(d)}(H)=
 (-1)^{d+1}(1/3)_d\,\lambda_0 c_G^{-1/3}H^{-d-1/3}
       \big[1+O(H^{-\eta_d})\big],\qquad
 \eta_d=\frac1{10}-\frac d{32}.}                                 \tag{D2}
\]
\((1/3)_d\) 是升阶乘，前三项为 \(1/3,4/9,28/27\)。若精确零根数 \(m=\nu\)，则 \(B=C\)。若 \(m<\nu\)，本证只把一阶式传给 \(B\)。每个 \(j\le\nu\) 的 \(u E_j\) 在 \(H\) 的单位邻域上还有 \(O_\infty\) 的 Lipschitz 常数，允许簇内能级交叉。

[真实最低簇 (A1)](../physical-segaudit105/COMPONENTS.md) 和 [物理热迹 (24)](../physical-segments105/TRANSFER.md) 给定整簇及其外部间隔。[冷端 (78)](../physical-irfork105/COLD.md) 只用于保证 \(m\) 局部恒定，从而使首根实解析。证明 (D2) 以及直接计算固定加倍差都用不到 (78)。以下各节均沿所列输入的限序，不另证这些上游结论。

## 1　先固定时长和标量

设 \(k_0=\lceil H^{1/3}\rceil,\ p=\lceil\ell^2\rceil,\ k=k_0p,\ T=nk\)。对 \(|s|\le1\) 固定这组整数、[BANDS (7)](../physical-segments105/BANDS.md) 的 \(n=\ell^{A+o(1)}\)、原历史、局部支集、路径、阈值和中间层。其中 \(p\) 仅为时间倍数，BANDS 中原历史的序号 \(p_{\rm hist}\) 另行固定。真实运行只改裸值，记实际中间强度 \(\beta(s)=\beta'_m(H+s)\)。本文的 \(m\) 作层下标时按 BANDS，作重数时按 (78)。[原群响应 (F8)–(F10)](../physical-firstaudit104/README.md)、[同层 (51)](../physical-curvature104/README.md) 和 [FIVE §3](../physical-returnaudit104/FIVE.md) 给
\[
 \beta(s)=c_GH+O(H^{1-\eta_1}),\quad
 \beta'(s)=c_G+O(H^{-\eta_1}),\quad
 \beta^{(j)}(s)=O(H^{1-j-\eta_j})\quad (j=2,3).
                                                                    \tag{D3}
\]
此处取原盘宽 \(H^{1-1/32}\) 的固定小倍数。对每个固定 \(H\) 只在有限个实节点取物理极限，节点随 \(H\) 变化。有限格的参数导数上端在同一实邻域和充分大的 \(N\) 尾部使用。

令 \(v=e^{-H-s}\)。到时长 \(kv\)，前 \(\nu\) 项各为 \(1+O_\infty\)，因为 (A1) 可乘 \(O(\ell^2)\)。尾项和至多 \(K_v(k_0)\rho^{p-1}\)，其中 \(K_v\) 是真空归一物理迹，(24) 给 \(K_v(k_0)=O(1)\) 及固定 \(\rho<1\)。故 \(K_v(k)=\nu+O_\infty\)。[TRANSFER (18)](../physical-segments105/TRANSFER.md) 的普通缝左端 \(\ge1\)，允许把加性误差带到对数。

写 \(\sigma_{\mathbf a}=1,\ \sigma_{2\mathbf a}=-1/8,\ \Delta=\log 2\)。对形状 \(\mathbf b=\mathbf a,2\mathbf a\)，令 \(I_{\mathbf b,N}\) 为 (40) 的扣除后积分。由 [PRESSURE (26)](../physical-segments105/PRESSURE.md) 及 \(B-C=O_\infty\)，
\[
 C_{\mathbf a}(H+s)-\tfrac1{16}C_{\mathbf a}(H+s-\Delta)
 = L_{n,N}+\frac1k\sum_{\mathbf b}\sigma_{\mathbf b}
             [\log I_{\mathbf b,N}(s)-\log\nu]+O_\infty.           \tag{D4}
\]
左边的 \(1/16\) 来自 \(C_{2\mathbf a}(H)=C_{\mathbf a}(H-\Delta)/2\)，第二个体积的时间单位仍为 \(u\)。\(L_{n,N}=n\sum\sigma_{\mathbf b}B_{n,\beta}(\mathbf b)\) 与 \(s\) 无关。用 [精确 (M3)](../physical-matrixwell105/README.md) 时，\(3S\log j_0\) 和 \((3DS/2)\log(2\pi/\beta)\) 按 \(S=n^3\prod b_i\) 抵消，频率求和项由共同全行固定。这里不需要 (27) 的数值校准。\(L_{n,N}\) 不能在不同节点换历史。

## 2　同一固定域上的强度伸缩

暂固定一种形状，删去无旗正则项，保留三、四次及 loop，所得积分记为 \(I^0\)。把其中的实际强度改作自由实参数
\[
 B=\beta(0)e^r,\qquad |r|\le1,\qquad c=e^{-r/2}.
\]
第 2、3 节的无下标 \(B\) 仅指中间强度。这里改的是显式积分中的系数，没把这一整段 \(r\) 当成一族可准入的原格时钟。设 \(M=3DST/2\)。[LONG_PLUS (G1)](../physical-matrixaudit105/LONG_PLUS.md) 与 [HEALTH (H1)–(H4)](../physical-matrixwell105/HEALTH.md) 在这段上给
\[
 \log I^0(B)=\log\nu-\lambda_0(\mathbf b)kB^{-1/3}
                       +O(H^{-1/6+o(1)}).                       \tag{D5}
\]
确实 \(\tau=kB^{-1/3}\asymp\ell^2\)，矩阵下一能差严格为正，故扣基态后矩阵尾为 \(O_\infty\)。在健康域三、四次和 loop 的绝对总和为 \(H^{-1/6+o(1)}\)。换成 (H1) 的字长截断以及用全行 (M3) 的对数代价均为 \(O_\infty\)。这些界沿 \(B/H\) 在正紧区间上一致，亦可取任一子列再令 \(B/H\) 收敛来验证。

### 2.1　只换域一次

在 [SLICE (S1)–(S3)](../physical-matrixwell105/SLICE.md) 保留各图 \(f\)、规变和全部群变量。以下以 \(V=(z,A)\) 表示快坐标，时间增量 \(\nabla\) 包含 (S2) 的扭转。在参考坐标取
\[
 {\cal D}=\left\{\|x\|_\infty\le H^{-1/3}\ell^b,\quad
   \|\nabla x\|_\infty+\|V\|_\infty\le H^{-1/2}\ell^b\right\}
\]
并在实际积分中用 \((cx,cV)\)。可选固定充分大 \(b\)，使整个 \(|r|\le1\) 上 \(c{\cal D}\) 包含 (G5)–(G7) 的全好路径和相应快高斯好域。这里直接取原 \(K=(\log B)^2\) 和 \(P'=3/4\)。由 [SLOW (Q2)](../physical-matrixwell105/SLOW.md)，参考 \(x,\nabla x\) 分别受 \(C\delta y^C K,\ C\delta^{3/2}y^C(\log B)^{P'}\) 控制，\(\delta=(nB^{1/3})^{-1}\)。快坐标用 (S4) 的方差上端 \(CB^{-1}n^2 y^C\) 和 (S5) 的加权尾。所有固定多项式损失都能放入 \(\ell^b\)。

反向，\(c{\cal D}\) 在稍大图的唯一逆区内。逐面弦距至多
\(C(\|x\|_\infty^2+\|\nabla x\|_\infty+\|V\|_\infty)\)。
先定 \(b\)，再取 \(P_0>b+2\) 及其后的各个阈值，所以 \(\chi=1\)。此包含只要 (S1) 的局部坐标存在，无需把 \(c{\cal D}\) 全部放进 (F2) 的总能量界。由 (G7) 和快高斯加权尾，换域的相对质量损失为 \(O_\infty\)。三、四次和 loop 的小量乘子保持此结论。用这一固定域的积分 \(I^*(r)\) 即有
\[
       \log I^*(r)=\log I^0(B)+O_\infty.                         \tag{D6}
\]
这里仅比较实值。第 2.2 节的求导全在 \({\cal D}\) 内。

### 2.2　只需消除两类三次项

每步 \(x\) 有 \(3D\) 维，\(z\) 有 \(2D(S-1)\) 维，\(A\) 有 \(D(S-1)\) 维。每图 (S3) 的常值 \(K_f\) 纤维与时间边常值体积已相消，只余一次 \(K_f\) 概率平均。故
\[
    c^{3DST}\exp\{-T[B_{n,B}-B_{n,\beta(0)}]\}
       =c^{2M}e^{Mr}=1 .                                         \tag{D7}
\]
零空间频率和 \(j_0\) 都保留且不随 \(r\) 变。只伸缩快坐标会多出 \(e^{3DTr/2}\)。

令 \(F(x,V)\) 为直接与行平方的正作用，已除掉 \(B\)。它在零处无常数项及一次项。在固定图和扭转上，
\[
      F(-x,0)=F(x,0),\qquad \partial_V F(x,0)=0 .
\]
第一式是 [SLOW §1](../physical-matrixwell105/SLOW.md) 的三根空间轴同时翻转，依靠完整带符号通道。第二式是 [SLICE §3](../physical-matrixwell105/SLICE.md) 的空间均值正交，亦可把任一快方向先按空间平移平均。对每个 \(x\) 均成立，因而三次项的 \(x^3\) 和 \(x^2V\) 全部消失。设 \(r_x=\|x\|_\infty,\ r_V=\|V\|_\infty\)。先逐起点作 Taylor 展开，再把空间起点与通道求和，得到
\[
 F(cx,cV)=c^2 F_2(x,V)+c^3(F_{12}+F_{03})+R_4,\qquad
 |F_{12}|+|F_{03}|+\max_{0\le j\le4}|\partial_r^j R_4|
 \le ST\ell^{O(1)}[r_xr_V^2+r_V^3+(r_x+r_V)^4].
\]
下标 \(12,03\) 计 \(x,V\) 各自的次数。对射线变量 \(c\) 逐阶 Taylor 所需至多四阶局部群运算。每次取导只损失固定字长矩，故余式的界也适用于所写导数。乘 \(B\) 后右边为 \(H^{o(1)}\)，而 \(Bc^2 F_2\) 恒定。此处不需要把快二次项的导数逐场估成 \(o(1)\)。

同样，面矩阵减单位及其前四阶伸缩导数均为 \(O(r_x^2+\|\nabla x\|_\infty+r_V)\)。空间面常值的一次项恒消，时间面在两个时刻相等时为零，快坐标作一次差分即可。用 [颜色投影](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Colors.lean#L149-L177) 和 [槽、原子及通道](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/PathActions.lean#L38-L244) 的乘积式，三、四次和 loop 及其导数总共至多 \(H^{-1/6+o(1)}\)。这里用矩阵差或弦距平方，避免在单位处对范数求导。(S3) 的对数 Jacobian 原点一次项为零，二至四阶导数由逐片逆微分的多项式界及对数行列式的迹公式控制，沿射线贡献至多 \(\ell^{O(1)}(Tr_x^2+\|V\|_2^2)\)。

所以扣除 (D7) 后固定域上的对数密度各一至四阶 \(r\) 导数均为 \(H^{o(1)}\)。用正积分归一，\(I^{*(j)}/I^*\) 是这些导数的固定多项式的期望，故 \(\partial_r^j\log I^*=H^{o(1)}\)。对 (D5)–(D6) 用步长 \(h=H^{-1/24}\) 的四点三次插值，\(j=1,2,3\)，在 \(|r|\le1/2\) 得
\[
 \partial_r^j[\log I^*(r)-\log\nu+\lambda_0(\mathbf b) k B^{-1/3}]
     = O(H^{-1/6+o(1)} h^{-j}+H^{o(1)}h^{4-j})
     = O(H^{-(4-j)/24+o(1)}).                                   \tag{D8}
\]
仅求一阶时也可用二阶上端、两节点及 \(h=H^{-1/12}\)。真正的强度响应由第 5 节再复合 \(r=\log(\beta(s)/\beta(0))\)。

## 3　正则活动只在原坐标计价

令 \(R\) 为无旗正则对数权。健康域固定，按 (F9) 的复盘绝对和预算
\(\|R\|_\infty\le H^{-23/30+o(1)}\)。仅求一阶时，[SLOPE §2](../physical-segments105/SLOPE.md) 的直接估计足够。活动导数至多 \(H^{-23/30-1+1/32+o(1)}\)，其余对数权导数除标量后至多 \(H^{-2/3+o(1)}\)，变更期望的代价至多 \(H^{-43/30+o(1)}\)。

为取得 (D2)，可以用更小的复盘把三阶一起控制。定义
\[
 Z^0(B)=e^{TB_{n,B}}I^0(B)
       =\int_\chi e^{-B{\cal A}(U)+J(U)}\,dU ,
 \qquad Y={\cal A}(U)-M/B.
\]
此处 \({\cal A}\) 包括三、四次，\(J\) 包括 loop，均与 \(B\) 无关。用实 \(B=\beta(s)\) 的归一正测度取期望。对实 \(|t|\le R_0=B/\sqrt M=H^{5/6+o(1)}\)，由 (D5) 及 (M3)，
\[
 \log\mathbb E e^{-tY}
 = M[t/B-\log(1+t/B)]
   -\lambda_0(\mathbf b)k[(B+t)^{-1/3}-B^{-1/3}]
   +O(H^{-1/6+o(1)})=O(1).
\]
其中 \(M(t/B)^2\le1,\ \tau/\sqrt M=o(1)\)。取两端得到
\(\mathbb E e^{R_0|Y|}\le C\)。对复 \(|z|\le cR_0\)，(F9) 在更大盘的上端和原点消失给 \(q=\beta(s+z)-B=O(|z|)\)。取固定小 \(c>0\)，
\[
 |\mathbb E e^{-qY}-1|\le C |q|/R_0\le1/2,\qquad
 \frac{I(s+z)}{I^0(\beta(s+z))}
  =1+\frac{\mathbb E\big[e^{-qY}(e^{R(s+z,U)}-1)\big]}
                  {\mathbb E e^{-qY}}.
\]
两项共同标量已精确消掉。比值离一至多 \(H^{-23/30+o(1)}\)。取局部对数后 Cauchy 给
\[
 |\partial_s^d[\log I(s)-\log I^0(\beta(s))]|
 \le H^{-23/30-5d/6+o(1)}\qquad(d\text{ 固定}).                    \tag{D9}
\]
这个论证只对固定场的正则项作裸值解析延拓。它没有假设正则项随场光滑，也没有将 (D5) 的值误差直接微分。

## 4　从真实热表恢复整簇与单根

### 4.1　所有热矩共用一个复盘

本节只用已取极限的物理表。令 \({\cal Z}_j(s)\) 是空间 \(v\mathbf a\)、时间 \(jk_0v\) 的全无限减法配分，\(j\ge1\) 为整数。按 [正谱 (P2)](../../2026-12-12/physical-thermal85/PRESSURE.md) 有
\[
 x_i=\frac{\exp(-k_0vE_i(v\mathbf a))}{\sum_l\exp(-k_0vE_l(v\mathbf a))},
 \qquad T_j=\sum_i x_i^j=\frac{{\cal Z}_j}{{\cal Z}_1^j},\qquad
 \log x_i=k_0[B_{\mathbf a}(H+s)-v E_i(v\mathbf a)]-\log{\cal Z}_1.
\]
在 \(|s|\le2\)，\(\sum x_i=1,\ x_\nu\ge\alpha_1>\alpha_0\ge x_{\nu+1},\ x_1-x_\nu=O_\infty\)，常数 \(\alpha_0,\alpha_1>0\) 与 \(H\) 无关，这是 (44)。

固定实中心 \(s_0\in[-1,1]\)。四边各自再乘 \([1/2,2]\) 的倍率。由 [R91 (T1)](../../2026-12-13/physical-renorm91/THERMODYNAMICS.md) 在正紧形状上的真空上端，首指数为 \(O(jk_0)\)。由 (P2) 的单调性，归一对数迹至多为固定时间倍率 \(1/2\) 的 \(O(1+\ell)\)。故
\(0\le\log{\cal Z}_j\le Cjk_0\)，无需在 (45) 保留额外的 \(1+\ell\)。逐轴凸性在稍小盒上给同阶实斜率。

在倍率一附近取各半宽 \(c/k_0\) 的实盒。沿任一轴复化，(P2) 给配分模至多为按实部取值的配分。以中心配分为除数，实盒以及各单轴的固定比例 Bernstein 椭圆内均有上界 \(e^{Cj}\)。沿 [ROOTS §1](../physical-segments105/ROOTS.md) 的 Chebyshev 展开，对次数最大的轴先积分并移到该椭圆，四元系数至多 \(C e^{Cj}\rho^{-\max d_i}\)，\(\rho>1\)。在参数 \(\rho^{1/8}\) 的四个椭圆之积内，基函数的增长至多 \(\rho^{\sum d_i/8}\)，故级数仍绝对一致收敛。逐轴斜率保证实盒联合连续，系数唯一性给原函数。沿四倍率同为 \(\exp[-(s-s_0)]\) 的射线，得到共同半径 \(c_1/k_0\) 的复盘。缩小一次，用 Cauchy 使 \({\cal Z}_1(s)/{\cal Z}_1(s_0)\) 离一至多 \(1/2\)。因为实中心 \(T_j(s_0)\le1\)，在共同盘内有
\[
                    |T_j(s)|\le C_1^j .                          \tag{D10}
\]
这个盘只复化配分和矩，未先假设任何单根的共同解析半径。

### 4.2　用阶乘小量分离整簇

以下初等估计可重复使用。设 \(f\) 全纯于闭单位盘的邻域，盘上 \(|f|\le M_0\)，实直径上 \(|f|\le m_0\le M_0\)。在上下半盘分别取 \(h=\Re(z^2\mp2iz)\)。实直径上 \(h\ge0\)，弧上 \(h=1-2|\Im z|^2+2|\Im z|\ge1\)，在 \(|z|\le1/4\) 有 \(h\le9/16\)。对 \(\log|f|\) 用调和上界 \(\log m_0+h\log(M_0/m_0)\)，得
\[
        \sup_{|z|\le1/4}|f(z)|\le m_0^{7/16} M_0^{9/16}.          \tag{D11}
\]
零上端用极限理解。

先在小 \(w\) 定义
\[
  D(w,s)=\exp\left(-\sum_{j\ge1}T_j(s)w^j/j\right)
      =\sum_{n\ge0}d_n(s)w^n .
\]
由 (D10) 逐系数以 \((1-C_1 w)^{-1}\) 控制，\(|d_n(s)|\le C_1^n\)。实直径上
\(D=\prod_i(1-w x_i)\)，故 \(|d_n|\le1/n!\)，因为 \((\sum x_i)^n=1\) 中各个互异乘积出现 \(n!\) 次。将共同盘略缩再归一，(D11) 得小盘内
\(|d_n|\le C_1^n(n!)^{-7/16}\)。于是 \(D\) 在该 \(s\) 盘内对 \(w\) 为整函数，全体 \(H\) 在每个固定 \(w\) 紧集上一致有界。

取 \(R_*=2/(\alpha_0+\alpha_1)\)。在实中心的 \(|w|=R_*\) 上，
\[
 |D|\ge(R_*\alpha_1-1)^\nu
       \exp[-R_*/(1-R_*\alpha_0)]>0 .
\]
尾乘积使用 \(\log(1-R_* x)\ge-R_*x/(1-R_*\alpha_0)\)。由 Cauchy，在半径仍为 \(c_2/k_0\) 的复盘上可保留一半下端。留数公式给整簇幂和的延拓
\[
 P_r=T_r+\frac1{2\pi i}\oint_{|w|=R_*}
         w^{-r}\frac{D_w(w,s)}{D(w,s)}\,dw,\quad 1\le r\le\nu .  \tag{D12}
\]
在实点，原点留数是 \(-T_r\)，圈内其余零点为 \(1/x_i,\ i\le\nu\)，所以 \(P_r=\sum_{i\le\nu}x_i^r\)。Newton 公式给首一多项式 \(\Pi(X,s)\) 及其全纯系数，实点根为该簇，复盘上系数一致有界。其根积 \(e_\nu=(-1)^\nu\Pi(0,s)\) 在实中心至少 \(\alpha_1^\nu\)，再缩小固定比例可取有界局部对数。得到不依赖取整 \(k_0\) 的实函数
\[
 C_{\mathbf a}(H+s)
      =\frac1{k_0}\left(\log{\cal Z}_1(s)+\nu^{-1}\log e_\nu(s)\right),
 \qquad
 |C_{\mathbf a}^{(d)}(H+s_0)|\le C_d k_0^{d-1},\quad d\ge1.       \tag{D13}
\]
第一项取对数前除去中心值，导数不变。这里以 (P2) 的有序根连续性识别局部的根数。以同法在各实点仅圈住首 \(m\) 根，半径可依赖该点。(78) 保证它们在实邻域恒等，首根是该小簇一次幂和除以 \(m\)，故 \(x_1\) 及 \(B_{\mathbf a}\) 实解析。没有把簇内间隔放入 (D13) 的常数。

### 4.3　半圆盘上的辐角原理

令 \(\bar x=P_1/\nu\)。中心化多项式 \(\Pi(X+\bar x,s)\) 除首项外的系数在实直径上全为 \(O_\infty\)，在复盘上有固定上界。由 (D11) 再缩小固定比例后这些系数仍为 \(O_\infty\)。故该闭盘上所有根的模均 \(\le\epsilon=O_\infty\)，例如取二倍各系数绝对值的相应次根的最大值并加 \(e^{-H}\)。

将最后的盘按 \(s=s_0+\gamma z\) 归一，\(\gamma\asymp1/k_0\)，写多项式为 \(p_z(X)\)。**不要求复盘里能给根连续编号。** 设
\[
       W(z)=\frac{2z}{1-z^2},\qquad
 \Im W(z)=\frac{2\Im z(1+|z|^2)}{|1-z^2|^2}.
\]
在上半盘内部 \(\Im W>0\)，实直径上为零，半圆弧上 \(\Im W=1/\Im z\ge1\)。对任意 \(\Im a>0\)，把所有根同乘 \(t\in[0,1]\)，即令 \(p_{z,t}\) 的第 \(i\) 个系数乘 \(t^i\)。关于 \(z\) 的全纯函数
\[
      (1-z^2)^\nu p_{z,t}(a+\epsilon W(z))
\]
在上半盘边界无零点。直径用实根性，圆弧用模界，端点延拓值是 \((\pm2\epsilon)^\nu\)。在 \(t=0\) 内部也无零点，故辐角原理给 \(t=1\) 内部仍无零点。所以任一根 \(\lambda\) 均满足 \(\Im(\lambda-\epsilon W)\le0\)，否则在违例点取 \(a=\lambda-\epsilon W\) 即得零点。对根反号的首一式 \((-1)^\nu p_z(-X)\) 再做一次，得
\[
 |\Im\lambda(z)|\le\epsilon\Im W(z).
\]
对实中心任一局部解析根沿 \(z=iy\) 令 \(y\downarrow0\)，其 \(s\) 导数的模至多 \(2\epsilon/\gamma=O_\infty\)。特别 \(x_1'-\bar x'=O_\infty\)。由于 \(\bar x'=O(k_0)\)，
\((\log x_1)'-(\log\bar x)'=O_\infty\)。又 \(\log e_\nu-\nu\log\bar x\) 在中心的小复盘上为 \(O_\infty\)，由系数上端和相容对数分支即可。Cauchy 与 (D13) 给 \(B_{\mathbf a}'-C_{\mathbf a}'=O_\infty\)。

其余有序根也可局部处理。实解析全实根多项式在一点若有数个不同根，以小圈积分分成次数更低的解析因子。若全部相等，先减去均值。根平方和若恒零则已结束，否则其零点阶为 \(2q\)，各实根受 \(O(|s-s_0|^q)\) 控制。第 \(i\) 个系数因此含因子 \((s-s_0)^{qi}\)，代 \(X=(s-s_0)^qY\) 并除首因子后，所得解析多项式在中心仍全实根，根平方和非零且均值为零，可以分裂。按次数归纳给局部实解析分支。上述导数界适用于每条中心化分支，排序在最大范数下不增距离，沿紧区间拼接即得有序根的界。利用 \(k_0vE_i=\log x_1-\log x_i\) 和 \(x_i\ge\alpha_1\) 得所述能差 Lipschitz 结论。

## 5　从中间强度伸回真实盒

设 \(r(s)=\log(\beta(s)/\beta(0))\)。由 (D3)，\(|r^{(j)}(s)|\le C H^{-j}\) 对 \(1\le j\le3\) 成立。对 (D4) 的每个积分定义
\[
  A_{\mathbf b,N}(s)=
   \log I^*(r(s))+\log I_{\mathbf b,N}(s)-\log I^0(\beta(s)).
\]
按 (D6) 仅在实节点替换对数值。对 \(d=1,2,3\)，由 (D8) 的链式法则及 (D9) 得
\[
 \frac1k\partial_s^d A_{\mathbf b,N}(s)=
 -\lambda_0(\mathbf b)\partial_s^d[\beta(s)^{-1/3}]
 + O(H^{-d-1/3-(4-d)/24+o(1)})
 + O(H^{-11/10-5d/6+o(1)}).
\]
两个余量的相对幂次分别为 \((4-d)/24,\ 23/30-d/6\)，均严格大于 \(\eta_d\)。在首项中，全部一阶链因子的项由 (D3) 有相对误差 \(O(H^{-\eta_1})\)，含 \(\beta^{(j)},\ j\ge2\) 的项至少多付 \(H^{-\eta_j}\)。故右侧是 (D2) 的主式，形状为 \(\mathbf b\)。\(k\) 由 \(\tau/k=\beta^{-1/3}\) 精确消去。因 [PRESSURE §3](../physical-segments105/PRESSURE.md) 的酉伸缩给 \(\lambda_0(2\mathbf a)=\lambda_0(\mathbf a)/2\)，加权后总系数是 \(1-1/16=15/16\)。

对 (D4) 在 \(s=0,h_*,2h_*,3h_*\) 取前差分，\(h_*=H^{-5}\)，各真实节点误差只需 \(\le H^{-20}\)。右侧用 \(A_{\mathbf b,N}\) 的 \(d\) 阶导数在 \(d\) 个 \([0,h_*]\) 上的平均，左侧由 (D13) 回到导数，误差 \(O(h_* k_0^d)\)。总额
\[
          O(H^{-20+5d}+H^{-5+d/3})
              =o(H^{-d-1/3-\eta_d}).
\]
因此 \(C_{\mathbf a}^{(d)}(H)-C_{\mathbf a}^{(d)}(H-\Delta)/16\) 的主式是 (D2) 右边乘 \(15/16\)。按 \(16^{-j}\) 迭代至 \(H/2\)，(D13) 使终项指数小。在此范围用 \((H-j\Delta)^{-d-1/3}=H^{-d-1/3}[1+O(j/H)]\)，其增量可和。即证 (D2)，再用第 4 节得 (D1)。

由 (D1) 在 \([H-\log2,H]\) 积分得到
\[
 b_{\mathbf a}(u)-b_{\mathbf a}(2u)
   =\frac{\lambda_0\log2}{3c_G^{1/3}}H^{-4/3}
         [1+O(H^{-11/160})]>0 .
\]
也可只用 (D4) 在两端作差并沿几何权迭代。向无穷积分配 [R91 (T1)](../../2026-12-13/physical-renorm91/THERMODYNAMICS.md) 得 (25) 的值误差 \(O(H^{-1/3-11/160})\)。这些式子均限于固定有理形状的小空间。

## 6　原证明核查与反向对照

* 原 (42) 的伸缩号正确。共同伸缩后 \(w_r=e^{-r/6}w_0,\ \delta_r=e^{-r/3}\delta_0\)，故动能恒定、\({\cal V}_{\delta_r}(w_r)=e^{-r}{\cal V}_{\delta_0}(w_0)\)。势能前取负号，求对数导数得正号。把势能乘 \(a>0\) 时 \(w'=a^{1/6}w,\ \delta'=a^{1/3}\delta\)，自由核的每份归一与 \(dw\) 抵消。原 (S6) 必须沿射线看证明中的二阶上端，单靠其函数值不够。第 2 节给出绕开这次求导的办法。
* 原 (45) 到 (46) 的二项筛选可行。若 \(h=e^{-cn/(2(b+1))}/(2d)\)，导数插值第二项只需 \(d-b>2(b+1)\log3/c\)，第一项已经可和。全实根定理的零截断使最大重数达到次数。第 4 节完全不调用该定理，亦不要求簇内有多项式下界。
* **只给很小的值不够。** \(\epsilon\sin(s/\epsilon)\) 的振幅可任意小，原点斜率恒为一。若忽略 (D7) 中慢变量维数，伪增量为 \(3DT/2\) 每单位 \(r\)。若在三次展开中保留一般的 \(x^2V\) 绝对上端，乘 \(BST\) 后是 \(H^{1/6+o(1)}\)，四点论证也会失效。
* **二阶反例只针对从整簇恢复单根这一步。** 取 \(H=2^{3q},\ \alpha=2^{-q^2},\ \delta=2^{-2^q}\)，
\[
           x_\pm(s)=\tfrac12\pm\alpha\sqrt{s^2+\delta^2},\qquad |s|\le2 .
\]
两根正且归一，固定首根重数一，簇外补零。根差及其斜率上端均为 \(O_\infty\)。特征多项式为 \((X-1/2)^2-\alpha^2(s^2+\delta^2)\)，在稍大复盘两根模均小于 \(3/4\)，故各幂和有统一解析上端。最小差 \(2\alpha\delta\) 仍大于 \(e^{-\sqrt H}\)。但
\[
 \left.\partial_s^2\left(\log x_+-
        \tfrac12\log(x_+x_-)\right)\right|_{s=0}
       =\frac{2\alpha}{\delta(1-4\alpha^2\delta^2)}
\]
超过任何固定 \(H\) 幂，即使再除 \(k_0\) 也一样。此例检验根恢复所用信息，没有构造四轴 Wilson 表。

## 7　补核 [RESPONSE (47)–(49)](../physical-segments105/RESPONSE.md)

令 \(b_H=(c_GH)^{1/3},\ L(z)=\log M(z)+\lambda_0 z,\ {\cal E}(z)=-L'(z)\)，本节 \(M(z)\) 指矩阵热迹。用同一 \(v=e^{-H-s}\)，\(\mathcal Z(k;s)\) 指时间 \(kv\) 的全无限减法配分。先考虑
\[
       K^\circ(k;s)=e^{-k C_{\mathbf a}(H+s)}\mathcal Z(k;s).
\]
在 \(k\asymp b_H\) 且 \(s\) 为实数时，其对数与真空归一 \(\log K_v(k)\) 及其一阶 \(s\) 导数分别相差 \(k(B-C)\) 和 \(k(B'-C')\)，均为 \(O_\infty\)。置 \(\eta_0^*=\eta_1,\ \eta_d^*=\eta_d\) 对 \(1\le d\le3\)。对 \(d=0,1,2,3\)，任一固定 \(j\ge0\) 及正紧 \(z\) 段上，
\[
 \partial_z^j\left\{
 H^d[\partial_s^d\log K^\circ(b_H z;s)]_{s=0}
 -\left[\prod_{l=0}^{d-1}(-z\partial_z/3-l)\right]L(z)\right\}
       =O_j\!\left(H^{-\eta_d^*}(1+\ell)^j\right).                \tag{D14}
\]
空积为恒等。\(d=0,1\) 可直接换成真实 \(K\)。尤其 (47) 中的 \(3H\) 乘出 \(+z{\cal E}(z)\)。若固定 \(z\) 同时把 \(b_H\) 也随 \(s\) 改成 \(b_{H+s}\)，新增 \(zL'(z)\) 相消。

**整数时间。** 取 \(k/b_H\) 落在稍大的正紧段。按 (48) 在同一空间用 \(k,pk\) 两臂，真实 \(\log K\) 可在这几个实节点换成 \(\log K^\circ\)。长臂沿 (D5)–(D9)，短臂用 [HEALTH (H3)–(H5)](../physical-matrixwell105/HEALTH.md) 的固定正时间尾界和误差，将 (D5) 的主项换成 \(\log M(kB^{-1/3})\)。其前四阶 \(r\) 导数一致有界，由更早正时间迹支配。(D6)–(D8) 逐项适用，(D9) 的实指数矩中短臂的矩阵项差为 \(O(1)\)，故也适用。扣去 \(1/p\) 倍长臂并加 \(\log\nu/p\)，两个主项合为 \(L(k\beta(s)^{-1/3})\)。在一阶、乘 \(3H\) 后是
\[
      \frac{H\beta'}{\beta}\,\tau{\cal E}(\tau),
                     \qquad \tau=k\beta^{-1/3}.
\]
直接保留长臂矩阵热迹时还要减去同一前因子乘 \({\cal E}(p\tau)=O_\infty\)。这说明符号和系数都由保持 \(k\) 不动的强度响应确定。

零阶直接用 (D5) 及其短臂版本。正阶与第 5 节一样先作实差分。由 (D13) 和第 4.1 节的局部复盘，\(\log K^\circ(k;s)\) 的 \(d+1\) 阶导为 \(O(k_0^{d+1})\)，故步长 \(H^{-5}\) 的四节点在乘 \(H^d\) 后误差至多 \(O(H^{d-5+(d+1)/3})\)。真实节点误差乘 \(H^{6d}\) 后仍为 \(O_\infty\)。右侧 (D8)–(D9) 的误差经链式求导并乘 \(H^d\) 后也小于目标。由 (D3) 可在归一的 \(d\) 阶导中把 \(\beta(s)\) 换为 \(c_G(H+s)\)，误差 \(O(H^{-\eta_d^*})\)。在 \(s=0\) 对 \(L(z(1+s/H)^{-1/3})\) 求导即得 (D14) 的算子，先在网格 \(z=k/b_H\) 和 \(j=0\) 成立。

**实时间与任意固定热导数。** 写
\(A(z,s)=e^{-b_H z C_{\mathbf a}(H)}\mathcal Z(b_Hz;s)\)。
实 \(z\) 在稍大紧段时 \(1\le A(z,0)\le C\)，用 (24) 及 (A1)。在 \(|s|\le c/b_H\) 的复盘按第 4.1 节取 \(jk_0\) 换成 \(b_H z\)，得到 \(A=O(1)\)，这里 \(z\) 实。另对实 \(s\) 在此范围内，按正谱把 \(z\) 延到固定宽复邻域，模不超过 \(A(\Re z,s)\)。再对 \((z,b_Hs)\) 作双 Chebyshev 展开，沿最大次数轴估系数，在更小的乘积邻域联合全纯且有界。由实中心下端和 Cauchy，统一缩小一次便可取有界局部对数。利用
\[
        \log K^\circ(b_Hz;s)=\log A(z,s)
                  -b_H z[C_{\mathbf a}(H+s)-C_{\mathbf a}(H)]
\]
及 (D13)，(D14) 花括号中的余项在固定宽 \(z\) 复邻域内至多 \(O(H^{4d/3})\)。\(L(z)\) 在正紧段附近同样全纯，因 \(M>0\) 且正时间迹有限。故实 \(z\) 上任意固定阶导数均为 \(O_j(H^{4d/3})\)。对 (47) 第二式是 \(O_j(H^{4/3})\)，原稿的 \(H^{3/2}\) 足够。

从 \(\lfloor b_H z\rfloor\) 起取 \(4d+1\) 个相邻整数时间节点。令 \(x=b_H z-\lfloor b_H z\rfloor\in[0,1)\)，Lagrange 插值基为 \(\prod_{0\le i\le4d,\ i\ne r}\frac{x-i}{r-i}\)，各权绝对值之和有只依赖 \(d\) 的上界。插值误差为 \(O(H^{4d/3}b_H^{-4d-1})=O(H^{-1/3})\)。由网格精度得整个稍小实段上的 \(O(H^{-\eta_d^*})\)。在其任一内点，以固定半径复盘再用 (D11) 的证明，在归一半径 \(1/(1+\ell)\) 内 \(h=O(1/(1+\ell))\)。因此盘上仍有实段的同阶上端。Cauchy 只付 \((1+\ell)^j\)，即证 (D14)。

**两个符号。** [CURVATURE (77)](../physical-masslower105/CURVATURE.md) 的两个线性组合代入 \(3H C_t\to z({\cal E}(z)-{\cal E}(tz))\) 即为 (49)。[HOT (T1)、(T9)](../physical-matrixwell105/HOT.md) 的小时间幂为 \(h=3D/2\)，三维的对数在固定倍比中消掉，所以 \(q_*=(8/9)^h<3/4\)。第二个响应的小时间极限符号为 \(4q_*-3<0\)。大时间 \(1-q\sim w e^{-z\Delta_*}\)，两响应乘 \(3H\) 后均渐近于 \(z\Delta_*\)。这两个极限先固定 \(z\) 取 \(H\to\infty\)，没有对 \(z\) 趋零或无穷的联合速率作主张。

## 8　复算

在项目根运行

    python3 -B math_tools/handoffs/2026-12-14/physical-slopeaudit105/check.py

脚本只用 Python 标准库，输入全在脚本内，不联网、不写文件。用精确有理数核对 (D7)、慢桥两种换元、三次项取消、(D8) 插值权、(D9) 时间尺度、(D12) 的原点符号、半圆盘障碍函数、(D2) 误差与几何回传、二阶反例和 (D14) 的时间响应符号。\(SU(2)\) 的有限格保留跨缝颜色扭转，在 384 个通道中有 382 个单独的 \(x^3\) 系数非零，按空间三轴翻转配对后精确抵消。热矩使用无穷几何尾的显式有理式，半盘障碍函数做 1056 项代数核对。有限计算只检查恒等式及反向样例。增长时间积分、真实物理极限、最低簇及裸值响应仍依赖正文链接的纸面假设。本文未作 Lean 形式化。
