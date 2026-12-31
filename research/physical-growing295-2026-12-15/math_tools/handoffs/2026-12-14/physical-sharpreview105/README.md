# 第 105 轮复审　所有非零整动量的锐下限

2026 年 12 月 14 日。复审对象为 [动量稿](../physical-momaudit105/README.md)
的 [ATLAS](../physical-momaudit105/ATLAS.md)、
[WINDING](../physical-momaudit105/WINDING.md)、
[SHARP](../physical-momaudit105/SHARP.md)。

**引用判断。** 在动量稿列明的纸面输入下，可以引用 (A5)、(W3)–(W4)、(W10) 的逐弧周期性、(W1) 及 (S1)–(S3)。
以下补出两个细节，即覆盖线上的伴随如何下到时间圆，以及颜色缝改变后 (W10) 的平方根如何固定。
另给全空间频率的加权绝对和证明 (R1)，可直接代替 (W7)–(W11)。
它同时处理所有空弧，并允许可测插入。

在任一形状正紧矩形 \(\mathcal A\) 上，记 \(a(m)=2\pi|m/\mathbf a|\)，
\(w_j=uE_j(u\mathbf a)\)，\(m_j\in\mathbb Z^3\)。对任意固定 \(R\ge0\)，有
\[
 \sup_{\mathbf a\in\mathcal A}\sup_{w_j\le R}(a(m_j)-w_j)_+\longrightarrow0,
 \qquad
 \inf_{m_j\ne0} w_j=\frac{2\pi}{\max_i a_i}+o(1)
\]
其中第二式也在 \(\mathcal A\) 上一致。每个固定标号内的第 \(h\) 个能级计重后，
固定 \(h\) 时有 \(uE_{m,h}=a(m)+o(1)\)。第一式控制指定能窗内任意随 \(u\) 变化的标号。
没有给出能窗随 \(u\) 无界增长时的同一误差，也未推出固定 \(u\) 的逐态精确不等式。

**输入边界。** 先在各固定物理盒上取原格极限，再取 \(u\downarrow0\)。
使用 [BANDS (7)–(17)](../physical-segments105/BANDS.md)、
[TRANSFER (18)](../physical-segments105/TRANSFER.md) 的无插入式、
[AUDIT (A1)–(A3)](../physical-momaudit105/AUDIT.md) 的局部项与历史比较、
[小盒稿 §§1.1、3–4、18.1](../physical-curvature104/README.md) 的同表识别与定形积分、
[R91 (T1)–(T2)](../../2026-12-13/physical-renorm91/THERMODYNAMICS.md)
及其上游输入。这里复核这些输入怎样用于动量结论。没有从头检验十月原格推前或重编 Lean。
保留原群的有限分支、Gauss 投影及全部实际重数。

## 1　(A5) 何以保留系数一

沿用 [TREE (T0)](../physical-momaudit105/TREE.md) 的记号，
\(H=\log(1/u),\ \ell=\log H,\ L_i=n a_i,\ k=\lceil L\ell\rceil,\ T=nk\)。
\(0<\delta<1/10,\ L\ge1,\ K>0\) 先固定，\(\mathcal P=\ell^{O(1)}\)，
\(\epsilon=\beta^{-1/2}\asymp H^{-1/2}\)，每个固定 \(b\) 有 \(y^b=\ell^{o(1)}\)。
下文的 \(K\) 是截断常数，\(K_f\) 为三元组 \(f\) 的共同中心化子。

### 1.1　固定图上的慢变量与快变量

对任一可交换的 \(f\)，用 [CENTER (C1)–(C5)](../physical-momaudit105/CENTER.md)
配 (A4)。此时只去掉常值 \(\mathfrak k=\operatorname{Lie}K_f\) 和扭转梯度，
不可去掉所有空间均值。非调和频率在主代表中满足 \(n|p|\ge\gamma_f>0\)。
因 \(x_i\in\mathfrak k\)，\(\operatorname{Ad}\exp x_i\) 和 \(O=\operatorname{Ad}k_{\rm col}\)
都与扭转平移 \(S_l\) 交换。无需 \(O\) 同每个 \(x_i\) 交换。

有三处涉及图的计数与对称性。

* [R91 SLICE §1](../../2026-12-13/physical-renorm91/SLICE.md)
  的轨道法向管用于三元组。在每个非零联合色角上，交换子微分是差分外积，
  核恰是轨道切向。故在轨道切空间与 \(\mathfrak k^3\) 的共同正交补上它单射。
  因而近交换误差控制余下法向量，法向投影也将两套表示的相对根规变控制到
  \(K_f\) 的同阶邻域。沿树恢复后，片微分在调和补上的逆至多 \(C_f n\)，
  \(O(\eta_f/n)\) 的扰动可吸收。只在找准的背景附近求逆，
  \(\epsilon\mathcal P\) 小于任意固定逆多项式的局部半径。
  对时间边的常值部分沿 \(\mathfrak k\) 求解，平均后的微分为
  \(-I+O(\epsilon\mathcal P)\)。零维时近邻直接唯一。每图只余逐片 \(K_f\) 纤维。
* 空间平移 \(P_b\) 在完整片上等于平移再作 \(h_b(y)\) 的点规变。
  \(h_b(y)\) 是各 \(f_i\) 的幂积，与 \(K_f\) 交换。时间边两端用同一规变，
  空间边按 (A4) 后的关系消去跨界幂。水平微分作正交变换，
  时间边换元的行列式在固定空间规变后单独计算。
  [HEALTH (H1)](../physical-matrixwell105/HEALTH.md) 的直接矩阵项用矩阵共轭，
  颜色行用伴随表示。背景在平移不变子空间，快一阶项与它逐层正交。
  取完整空间和后，(C4) 的每个窗口在同时作用 \(P_b\) 下保持原值。
  零片的 \(w_f\) 必须保留起点平均。
* 先逐 \(f\) 满足下述小半径条件，再取有限子覆盖。此后可用有限个 \(\gamma_f\) 的正最小值。
  用 (A4) 的图权和 (C2) 的全域，固定图去掉 \(w_f\) 后在原场内只计一次。
  选面阈值幂 \(P_{\rm face}>2(A+3)+3\)。
  因 \(V\le C_L\ell^{4(A+3)+1}\)，普通积分取全边的 \(H^{-1}\) 球给
  \(\mathcal Z_0\ge e^{-CV(1+\ell)}\)，任一缝的图外余量除以它后至多
  \(\exp[CV(1+\ell)-cy^{-C}\ell^{2P_{\rm face}}+o(1)]\)。
  它小于 \(H\) 的任意固定负幂，记作 \(\epsilon_\infty\)。
  先取 \(A,P_{\rm face}\)，再取慢、快域幂，最后才取带阈值 \(P_0\)。

### 1.2　实部估计

令 \(N(v)=\|\mathcal J_0d_0v\|_2,\ v=(z,A')\)，这里 \(A'\) 是时间边变量。
在任一空间频率上，由横向条件得到
\(\|d_0v\|^2=\|\nabla z\|^2+\|D_s^f A'\|^2\)。
以 \(m(t)I_3\) 表示面符号 \(M(0,t)\) 的电面块。
空间反射、置换给磁电分块及该标量性。
沿 [DECAY (D2)–(D5)](../physical-momaudit105/DECAY.md) 可得
\[
 \|z\|+\|m(U)^{1/2}A'\|\le C_f nN(v),\qquad
 \|(L_\infty-L_*)v\|\le(C_f\eta_f+o(1))N(v).
\]
这里没有 \(\|D_t A'\|\) 的控制。要点是小空间频率时
\(M(p,t)\succeq M(0,t)/2\) 对所有 \(t\) 成立，电面中的 \(D_s^f A'\)
同 \(D_t z\) 正交。大空间频率则用椭圆下端。
对 \(g_i=\operatorname{Ad}(\exp x_i)-I\)，
\(\|[m(U)^{1/2},g_i]\|\le\epsilon\mathcal P\)，因为时间乘子的逐步差为
\(O(\epsilon\mathcal P)\)，而 \(m^{1/2}\) 的一次绝对 Fourier 矩至多 \(y^C\)。
这使 \(g_i S_i A'\) 的主项只付 \(C_f\eta_f N(v)\)。

写 \(s_p=\min(|p|,K/n)\)。在 \(|(p,t)|\le\ell^{-1/4}\) 上，
由 [HEALTH (H2)](../physical-matrixwell105/HEALTH.md) 与固定阶导数界，
\(M(p,t)\succeq(1-o(1))I\)，且空间差分的长度为 \((1+o(1))|p|\)。
补区用 \(\|\nabla z\|\le y^C N(v)\) 只损失
\((K/n)\ell^{1/4}y^C=o(1)\)。正交合并给
\(s_p\|z\|\le(1+o(1))N(v)\)。

取 (A5) 的有界权，斜率上限 \(\lambda_p=(1-\delta)s_p\)，
斜率逐步变化至多 \(\lambda_p/n\)。逐字共轭得
\[
 L_\infty^{\pm h}v=L_\infty v\pm B_hv+o(1)N(v),\qquad
 B_hv=\mathcal J_0(0,(\Delta_t h)Uz).
\]
这里余项写的是范数上端。搬运字改变在 \(\mathcal J_x\) 上只付 \(Cy^C K/n\)，
再乘 \(\|d_x^{\pm h}v\|\le C_f y^C N(v)\)。
电面中的指数截余付 \(C y^C K^2\|z\|/n^2\)。
[DECAY (D3)](../physical-momaudit105/DECAY.md) 的首常数可取
\(\|\mathcal J_0(0,0)\|=1+o(1)\)，这是零频取值矩阵的范数。于是
\[
 \|B_hv\|\le(1+o(1))\lambda_p\|z\|
        +Cy^C\lambda_p(\|\nabla z\|+n^{-1}\|z\|)
 \le(1-\delta+o(1))N(v).
\]
在复化频率块取实部，两个一次项互为负共轭，故
\[
 \Re\langle v,A_p^h v\rangle
  \ge\{(1-C_f\eta_f)^2-(1-\delta)^2-o(1)\}N(v)^2 .
\]
先取 \(C_f\eta_f<\delta/4\)。由 \(N(v)^2\ge c_f n^{-2}y^{-C}\|v\|^2\)，
对任意 \(s\ge0\) 即得加权预解式范数至多
\(C_\delta/(s+c_fn^{-2}y^{-C})\)。撤权给 (A5) 第一行。
对数积分在 \(s>2\|A_p^h\|+1\) 扣 \(s^{-1}I\) 后有 \(2\|A_p^h\|s^{-2}\) 上端，
在小 \(s\) 用已证估计。非对角核仍有同一指数。以上只用局部权比，
常数与两时刻的间距无关。

## 2　覆盖线、绕行方向与 (W10) 的参考高斯

### 2.1　先核对 (W3) 的右乘

在 \(p\) 块写 \(J=e^{ip\cdot b}O\)，\(J_{\rm out}\) 为输出端相应酉变换。
\(L=L_\infty\) 满足 \(L_{j+T,l+T}=J_{\rm out}L_{jl}J^{-1}\)。
等变延拓后取一周期，得到
\[
 (L_{\rm circ})_{jl}=\sum_\rho L_{j,l+\rho T}J^\rho,\qquad
 (L_{\rm circ}^\dagger)_{lj}
   =\sum_\rho J^{-\rho}L_{j,l+\rho T}^\dagger
   =\sum_\rho L_{j-\rho T,l}^\dagger J_{\rm out}^{-\rho}.
\]
所以有限圆的伴随也由覆盖线伴随等变延拓得到。
在每个时间片压缩到 (A4) 的正交投影与 \(J\) 交换，故 \(A_{\rm circ}\)
确为 \(A_\infty\) 的同一限制。这一步允许直接矩阵项和输入的表示空间不同。

用 (A5) 对 \((A_p+s)^{-1}\) 的列求和，乘回有限带宽的 \(A_p+s\) 后，
在一周期内只剩单位列。把最后一条切口放在基本区间末端，
令 \(B(j)\) 为到达 \(j\) 以前经过的切口位移之和，
\(b=\sum_\alpha b_\alpha\)。逐片变换 \(v'_j=P_{-B(j)}v_j\) 给
\[
 C_{jl}|_p=\sum_{\rho\in\mathbb Z}
   e^{ip\cdot(B(l)-B(j)+\rho b)}
     (A_p^{-1})_{j,l+\rho T}\,O^\rho .
\]
\(O^\rho\) 作用在输入列。若移到左边，通常破坏逆阵等式。
同一计算在对数的预解式积分中逐项有效。非零绕行在大 \(s\) 有上一节的
\(s^{-2}\) 界和可和的绕行指数。取对角块的迹即 (W4)，每个复化频率计一次。

### 2.2　用未越过切口的项作参考协方差

对 Taylor 乘积和 \(w_f\) 的窗口并 \(I\)，取 [WINDING (W2)](../physical-momaudit105/WINDING.md)
的 \(g\) 条空弧与切口。把基本区间切开，得到 \(g\) 个片段 \(J_\alpha\)。
以 \(R_D\) 表示压缩到时间集合 \(D\) 的坐标映射，定义
\[
 C^\circ=\bigoplus_\alpha R_{I\cap J_\alpha} A_\infty^{-1} R_{I\cap J_\alpha}^\dagger .
\]
这是 (W3) 中所有未过切口的项，因末端切口次数为 \(\rho\)，
全零次数要求 \(\rho=0\) 且两端在同一片段。
\(C^\circ\) 在各片的独立实坐标上严格正定，
\(\|C^\circ\|+\|(C^\circ)^{-1}\|\le\mathcal P\)，
由 \(A_\infty\) 的双边界直接压缩得到。凡逐片段作常值 \(P_b\)，
\(C^\circ\) 均不变。特别是它和下文的正交矩阵 \(Q\) 交换。
它可通过慢变量的延拓依赖 \(k_{\rm col}\)，但在 \(k_{\rm col}\mapsto k_{\rm col}f_i^{-1}\) 下不变。

原 (W10) 也可保留 \(C_*\)。在原实坐标还原后，
\[
 (\det C_*)^{1/2}\exp\{\tfrac12\operatorname{Tr}\log(I+E)\}
          =\exp\{\tfrac12\operatorname{Tr}\operatorname{Log} C\}.
\]
右边用矩阵主对数。沿 \(C_*^{1/2}(I+tE)C_*^{1/2}\)，\(0\le t\le1\)，
由 \(\|E\|<1/2\) 知 Hermite 实部正定。两边平方相等、连续，在 \(t=0\) 同取正根。
所以即使 \(C_*\) 改变，实正交共轭仍保此支。
若直接用 \(C^\circ\)，相对扰动自身按正交共轭变化，根号不再需要跨参考阵比较。

### 2.3　直接复核 (W7)–(W11)

为沿原证明，暂按 (W7) 另取
\((1-\delta)K\delta/[2(r+1)]>P+3\)。
删去过切口的高频，在实整数点的协方差与对数行列式误差至多
\(\mathcal P e^{-(1-\delta)K d_{\min}/n}\le\mathcal P H^{-P-3}\)。
低频在 (W8) 内用 (W6) 后剩下的指数为
\(-\delta |p||l+\rho T-j|\)。保持一点余量，例如将 \(\delta\) 换成
\(\delta/2\) 计剩余衰减，即可在稍大管域内正常收敛。
以 \(C^\circ\) 换底时仍得 (W9)。相对扰动为 \(E\) 时，高斯密度相对标准实高斯的模
至多 \(\exp[C\|E\|(d_I+|v|^2)]\)，积分有界。在实整数点沿协方差间的线段微分，
密度的导数再付 \(C(d_I+|v|^2)\) 乘相对协方差差的范数。积分只损失
\(\mathcal P\)，无需对可测插入求导。这同时核对 (W10) 的解析性和实点误差。

原 (W7) 的截法对逐片段的颜色共轭封闭，故下文 §3.3 的换元原样适用。
在每条弧上将 Fourier 积分沿虚向量
\(-i(1-2\delta)d_\alpha(m_\alpha/\mathbf a)/|m_\alpha/\mathbf a|\)
移动，零标号不动。给出 (W11) 的负指数。留出其中的
\(\delta\sum_\alpha d_\alpha a(m_\alpha)/n\) 可绝对求和所有别名，
因 \(a(m)\ge c|m|\) 且 \(d_{\min}/n\to\infty\)。余下的系数满足
\((1-3\delta)(1-\delta)\ge1-4\delta\)。这也核对原 (W1) 的指数账。
下一节的替代推导不使用本小节对 \(K\) 的额外选择。

## 3　全频率的加权绝对和

沿用 (W1) 的归一离散 Fourier 系数，记
\(\mathcal B=\prod_i\mathbb Z/L_i\)，
\(a_{\mathcal B}(\bar m)=\min_{m\bmod(L_i)=\bar m}a(m)\)。
对预先固定的 \(L\ge1,\ K>0,\ 0<\delta<1/10\)，有
\[
 \boxed{\displaystyle
 \sum_{\bar m\in\mathcal B}
 e^{(1-3\delta)k\min(a_{\mathcal B}(\bar m),K)}
       \frac{|\widehat{\mathcal Z}(\bar m)|}{\mathcal Z_0}\le C .}       \tag{R1}
\]
常数可依赖上述选择及固定图，沿 (T0) 一致。
特别给定 (W1) 的 \(P\)，取 \((1-3\delta)LK>P\) 即得 (W1)。

### 3.1　把每条空弧的相位单独保留

取 \(r\) 使 \((r+1)/2>LK+2\)。按 (C4)–(C5) 只对余项的外层指数展至 \(r\) 阶。
沿用 (W5) 的正底 \(d\mu_f\)，包含 \(e^{-H_{\rm loc}/2}\)。
由 (A5) 非零绕行对数的和在实整点至多 \(\mathcal P e^{-c_fk}=o(1)\)，
快球尾是 \(\epsilon_\infty\)。普通积分在任一图上去掉 \(w_f\) 后仍至多
\(\mathcal Z_0\)，所以 \(\int d\mu_f\le2\mathcal Z_0\)。
这也给任一实整数缝统一的误差归一。
每个 Taylor 乘积 \(F_I\) 包含真实零片的 \(w_f\)。
转动时间基本区间时用覆盖线延拓慢、快变量，再逐片段平移。
各窗口都能完整放在切口间，故得到与各 \(b_\alpha\) 无关的同一实函数。

固定图及该乘积。在 (W3) 中令
\[
 n_\alpha=\rho+\sigma_\alpha(l)-\sigma_\alpha(j),\qquad
 \xi=(n_1p,\ldots,n_gp).
\]
\(\sigma_\alpha(j)\) 表示在基本区间到达 \(j\) 前是否已越过该切口，
末端切口取零。(W4) 取 \(n_\alpha=\rho\)。
令 \(\Gamma\subset\mathbb R^{3g}\) 为所有这些 \(\xi\) 生成的可数加法群。
暂不把相位模 \(2\pi\) 合并。对级数 \(D=\sum_{\xi\in\Gamma}D_\xi e^{i\xi\cdot b_\bullet}\)
定义
\[
 \omega(\xi)=(1-2\delta)\sum_\alpha d_\alpha\min(|\xi_\alpha|,K/n),
 \qquad \|D\|_\omega=\sum_\xi e^{\omega(\xi)}\|D_\xi\|.
\]
系数为标量或矩阵，矩阵用算子范数。截断长度次可加，卷积下
\(\|D_1D_2\|_\omega\le\|D_1\|_\omega\|D_2\|_\omega\)。
即使 \(\Gamma\) 在实空间不离散，这里仍按可数系数求绝对和。

每次穿越一条切口都须走过所属整条空弧。由 (W6) 和 \(n_\alpha\) 为整数，
\[
 \omega(\xi)
 \le(1-2\delta)s_p\sum_\alpha |n_\alpha|d_\alpha
 \le(1-2\delta)s_p|l+\rho T-j| .
\]
对数的非局部项用 \(|\rho|T\) 代末项的距离，即使 \(j\) 本身位于空弧内也成立。
乘 (A5) 后尚有 \(e^{-\delta s_p|l+\rho T-j|}\)。
对每个过切口项，距离至少为 \(d_{\min}\)，且绕行绝对次数每增加一圈，
同向的路径长度增加 \(T\)。以 \(s_p\ge\min(\gamma_f,K)/n\) 求和，
合上空间色、时间片和块坐标的多项式损失，得到
\[
 E=(C^\circ)^{-1/2}(C-C^\circ)(C^\circ)^{-1/2},
 \qquad
 \|E\|_\omega+\|h\|_\omega
 \le\mathcal P\exp[-c_{f,\delta,K} d_{\min}/n] .                       \tag{R2}
\]
此处 \(h\) 是 (W4) 的全部非零绕行，\(C\) 用 (W3) 的全部项回到实基底，
逐系数取普通转置的对称部分。实整数点上此操作保留原协方差。
窗口独立坐标维数 \(d_I\le\mathcal P\)，而
\(d_{\min}/n\ge\delta k/(2(r+1))\)，故 \(d_I\|E\|_\omega+\|h\|_\omega=o(1)\)。
高频也留在式中。

### 3.2　对可测插入作绝对估计

取标准实高斯 \(\gamma\)，将 (W10) 的相对密度写作下式的幂级数，
\[
 \mathcal F=\frac1{\mathcal Z_0}\int d\mu_f\int d\gamma(v)\,
 F_I((C^\circ)^{1/2}v)
 \exp\left[-\frac h2-\frac12\operatorname{Tr}\log(I+E)
          -\frac12 v^{\mathsf T}\big((I+E)^{-1}-I\big)v\right] .      \tag{R3}
\]
对固定 \(v,x,k_{\rm col}\)，若 \(\alpha=\|E\|_\omega<1/4\)，
由卷积估计，指数函数的加权范数至多
\(\exp[\|h\|_\omega/2+d_I\alpha+\alpha|v|^2]\)。
最后一项在 \(\gamma\) 下积分给 \((1-2\alpha)^{-d_I/2}\)。
由 (R2) 及 (W5)，逐项积分合法且
\[
                       \|\mathcal F\|_\omega\le C\sup |F_I| .
\]
在任何整位移点，(R3) 恰给完整快高斯上的该项，不必延拓 \(F_I\)。

### 3.3　逐切口消掉分数频率

对第 \(\alpha\) 条切口的第 \(i\) 分量，逐系数乘
\(e^{i L_i(\xi_\alpha)_i}\)，这是保持范数的代数自同构。
同时在 (R3) 作 \(k_{\rm col}\mapsto k_{\rm col}f_i^{-1}\)，
令 \(F_i=\operatorname{Ad}f_i,\ Q_j=F_i^{-\sigma_\alpha(j)}\)。
\(f_i\in Z(K_f)\)，\(F_i|_{\mathfrak k}=I\)。
整条慢延拓、\(A_\infty\)、\(d\mu_f\) 及 \(C^\circ\) 不变。
(W3) 中新乘的 \(F_i^{n_\alpha}\) 与右端 \(O^\rho\) 改变的
\(F_i^{-\rho}\) 相乘，恰剩 \(F_i^{\sigma_\alpha(l)-\sigma_\alpha(j)}\)。
所以 \(C\mapsto Q C Q^{\mathsf T}\)，并且 \(E\mapsto Q E Q^{\mathsf T}\)。
(W4) 的新增因子完全消去。每个窗口内 \(Q\) 恒定，
\(F_I\) 在这种同时作用下不变。于是以 \(v\mapsto Qv\) 回代，
(R3) 在上述自同构下逐系数不变。

故非零系数必须满足
\((\xi_\alpha)_i=2\pi m_{\alpha i}/L_i,\ m_{\alpha i}\in\mathbb Z\)，
对每个 \(\alpha,i\) 同时成立。证明使用颜色 Haar 积分，
对单一固定 \(O\) 不作此断言。此处无需对稠密频率群调用 Fourier 唯一性。

### 3.4　只收一次热迹的代价

在整位移点，逐片段换元使原乘积的积分只依赖总位移 \(\sum_\alpha b_\alpha\)，
整个空间周期由颜色 Haar 吸收。每个总位移有 \(|\mathcal B|^{g-1}\) 个原像。
对各切口同时提取同一角色 \(\bar m\)，就是原乘积的单次离散系数。
它只收 \(m_\alpha\equiv\bar m\bmod (L_i)\) 的项。对于这些项，
\[
 \omega(\xi)\ge(1-2\delta)\frac{\sum_\alpha d_\alpha}{n}
           \min(a_{\mathcal B}(\bar m),K)
 \ge(1-3\delta) k\min(a_{\mathcal B}(\bar m),K).
\]
不同 \(\bar m\) 收到的系数互不相交，所以对全部 \(\bar m\) 的加权绝对和
只需 \(\|\mathcal F\|_\omega\) 一次。(C4) 给所有 Taylor 乘积含系数的
上确界总和至多 \(\exp(\epsilon\mathcal P)\)，图数有限。
整点余项在加权绝对和中至多多付
\[
 |\mathcal B| e^{kK}\big(\mathcal P H^{-(r+1)/2}+\epsilon_\infty\big)=o(1).
\]
这证明 (R1)。若只对最大一段空弧施加角色，所得指数不能替换这里的长度和。

## 4　回到真实整数标号

### 4.1　有理形状的下界

对固定有理形状，取 [AUDIT §2](../physical-momaudit105/AUDIT.md)
的 \(q\le J=\lfloor\ell^2\rfloor\)，选各自的 \(R_p=R_*q\)，使三个 \(L_i\) 都被 \(q\) 整除。
先固定 \(H\)，每个 \(q\) 都在同一辅助历史按照 (A2) 换算到指定物理表。
\(h_p=c_G H+O(1+\log\ell)\)，使用该节的共同中间格预算。
令 \(a_q([m])=\min_{m'\equiv m\bmod q}a(m')\)。
按模 \(q\) 汇总 (R1)，使用 \(a_q\le a_{\mathcal B}\)。
由 (18)，\(e_0^k\mathcal Z_0=K_N(k;0)+O(\epsilon_\infty)\)，
而加性误差总计至多 \(|\mathcal B|e^{kK}\epsilon_\infty=\epsilon_\infty\)。
在原格上先投影到整个三轴有限群的角色，所得皆为非负热质量。
即使 \(n\) 依赖 \(N\)，此时只需给定分母 \(q\) 的固定角组。
按小盒稿 §18.1 取原格极限得
\[
 \sum_j e^{k[(1-3\delta)\min(a_q([m_j]),K)-w_j]}
       \le C K_u(k;0)+\epsilon_\infty\le C' M_H,\qquad
 M_H=H^{D/2}\ell^{\mathbf1_{D=3}},\quad D=\dim G .                    \tag{R4}
\]
右端常数与 \(q\le J\) 无关。最后一步用普通迹的时间单调性和 R91 (T1)。
时间缝惯例若反号，只使 \(m\) 变成 \(-m\)，最小模保持。

逐项取对数，得
\[
 (1-3\delta)\min(a_q([m_j]),K)
       \le w_j+\frac{D}{2L}+o(1).                                   \tag{R5}
\]
固定 \(R\ge0,\ 0<\xi<1\)，取 \(K>R+1,\ 3\delta(R+1)<\xi/4,\ D/(2L)<\xi/4\)。
若 \(w_j\le R\)，由 (R5) 每个最小代表 \(b(q)\) 均满足
\(a(b(q))<w_j+\xi\)。故 \(|b(q)|_\infty\le C_{\mathcal A,R}\)。

取固定整数 \(q_0>2C_{\mathcal A,R}\)，只看 \(q=q_0t,\ 1\le t\le M=\lfloor J/q_0\rfloor\)。
各 \(b(q)\) 在模 \(q_0\) 下相等而差的模小于 \(q_0\)，遂等于同一整数 \(b\)。
于是每个 \(m_{j,i}-b_i\) 被 \(q_0\operatorname{lcm}(1,\ldots,M)\) 整除。
由每个二项式 \(\binom Mh\) 均整除该公倍数，
\(\operatorname{lcm}(1,\ldots,M)\ge2^M/(M+1)\)。
另一方面，[CHIRP](../../2026-12-13/physical-shift87/CHIRP.md)
按 [AUDIT (A3)](../physical-momaudit105/AUDIT.md) 只取一个固定试验时间，
给 \(w_j\le R\) 时 \(|m_j|_\infty\le C_R(1+\ell)^2 M_H^2\)。
前者对数至少 \(c\ell^2\)，后者对数为 \(O(\ell)\)，故 \(m_j=b\)。
这给有理形状的 (S1)。没有在 \(q\to\infty\) 时要求原格极限有共同收敛速度。

### 4.2　为什么该系数是锐的

固定有理形状、固定有理三元角 \(\sigma\)、固定整数 \(t\ge2\)。
按 (18) 用同一格的普通积分和扭积分取比，(A1) 仅需 \(o(1)\)。
把 \(\chi\) 改成 \(\max q_f\le\epsilon n^5\) 时，
两种积分各用全边 \(H^{-1}\) 小球作下界，舍去部分的负对数至少
\(c y^{-C}\min(n^{10},\ell^{2P_0})\)，支配 \(O_t(n^4(1+\ell))\)。
[小盒稿 (8)–(14)](../physical-curvature104/README.md) 的同体积公共因子相消，
\(D=3\) 时对数发散的系数也相消。非零空间频率的时间乘积带相位
\(2\pi v\cdot\sigma\)，零空间模删零后仍给 \((nt)^2\)。
结合 R91 (T1)，即 [SHARP (S5)](../physical-momaudit105/SHARP.md)，可写作
\[
 M_H^{-1}K_u(t,\sigma)\ \longrightarrow\
 C_{\mathbf a,G}t^{-3D/2}\prod_{v\ne0}
          (1-e^{-ta(v)+2\pi i v\cdot\sigma})^{-2D} .
\]
这里 \(C_{\mathbf a,G}>0\) 与 \(t,\sigma\) 无关，正反波数已成对。
固定 \(m\in\mathbb Z^3\) 及 \(\xi>0\)，下端只需考虑 \(0<\xi<1\)。
先取 \(R>a(m)+2\)，再取固定 \(q\) 足以从 \(a(m')\le R+1\)
的有限集中唯一识别 \(m\)。对上式取模 \(q\) 的离散系数，
绝对收敛展开中保留 \(v=m\) 的一次项，\(m=0\) 保留空项。
下限至少 \(C_{\mathbf a,G}t^{-3D/2}e^{-t a(m)}\)。
能量超过 \(a(m)+\xi\) 的归一质量至多 \(C'e^{-(t-1)(a(m)+\xi)}\)。
先取一个充分大的固定 \(t\)，再取小 \(u\)，两者相减仍有正下界。
(S1) 将剩余标号锁到 \(m\)，能量在 \(a(m)\pm\xi\) 内。
每项热权至多一，反向计数由 \(e^{a(m)+\xi}K_u(1;0)\) 给出。
故计重状态数与 \(M_H\) 同阶。

### 4.3　实形状上不能丢掉联合角色

沿变动轴 \(x\) 写
\(g(x)=u^4 xyz[P(\infty,ux,uy,uz)-P(\infty,\infty,uy,uz)]\)，\(\lambda=g-w\)。
由 R91 (T2)，在稍大正紧矩形上 \(0\le g\le C\)。凸性在内部给 \(|g'|\le C\) 几乎处处。
[ANGLE (2)、(6)](../../2026-12-12/physical-cooling85/ANGLE.md)、
[LABELS (3)](../../2026-12-13/physical-shift87/LABELS.md)
给实谱支上 \(|\lambda'|\le C(1+w)\)，故
\[
 |\Delta \log(1+w)|\le C\|\Delta\mathbf a\|_1
\]
可沿三轴分段使用，常数与角色分母无关。

固定有限三轴群的一元。若在 \(x\) 上平移 \(p/d\) 周，余两轴平移 \(b\)，
取 \(l p-k'd=1\)，把周期
\(v=(t,p x/d,b),\ w'=(0,x,0)\) 换为
\(lv-k'w',\ dv-pw'\)。第一次以 \(x/d\) 作时间去酉缝，
第二次以 \(dt\) 作时间去掉 \(db\) 的缝。对 \(p=0\) 取 \(d=1\)。
这给复 \(x\) 上界 \(Z(dt,\Re x/d;y,z)\)。在 \(t=j\eta\) 上对每个固定分母
由普通迹给 \(C_q^{j+1}\) 的上端。
[LABELS (2)](../../2026-12-13/physical-shift87/LABELS.md) 的正规收敛及
[LABEL (14)](../../2026-12-13/physical-shear86/LABEL.md) 的围道论证
适用于每个群元。全部群元同时反演，保证联合角色重数沿支接续，
交叉时取相遇支的直和。此处只需固定 \(u,q\) 时的定性结论。

先在稍大形状矩形上取有理有限网，网距使能量 \(w\le R\) 接续到网点后
变化小于 \(\xi/4\)。网点用 \(R+1\) 的 (S1)，得终点 \(|m'|_\infty\le C\)。
预先缩小网距还可让这些有限标号的 \(a(m')\) 变化小于 \(\xi/4\)。
从实际起点选 \(q>2(C+|m|_\infty)\) 带联合角色接续，因而 \(m=m'\)。
这给一致的 (S1)。反向将网点上误差 \(\xi/4\) 内的计重状态接到目标形状，
已证 (S1) 允许在共同能窗取固定大 \(q\) 锁定精确标号。
交叉处的直和保留全部重数。有限网下界取最小值，上界用 R91 (T1)，即 (S2)。
三个坐标单位向量给最小 \(a(m)\) 的上端，再取高于这些上端的共同固定 \(R\)
应用 (S1)，即得 (S3) 的整体下端。

## 5　复算与否证

从项目根执行

    python3 -B math_tools/handoffs/2026-12-14/physical-sharpreview105/check.py
    python3 -B math_tools/handoffs/2026-12-14/physical-momaudit105/check.py
    sha256sum --check math_tools/handoffs/2026-12-14/physical-sharpreview105/INPUTS.sha256
    sha256sum --check math_tools/handoffs/2026-12-14/physical-momaudit105/INPUTS.sha256

两个脚本只用 Python 3 标准库，输入全部内置，离线且不写文件。
[本次脚本](check.py) 只用整数与分数。复算结果如下。

* 在自由格 \(p=1/8\) 上，用正弦和双曲正弦的级数界夹住
  \(4\sin^2(p/2)-4\sinh^2(\lambda/2)\)。取 \(\lambda=0.99p\) 下界严格正，
  取 \(\lambda=p\) 上界为 \(-3073/150994944\)。这给 (A5) 中保留 \(\delta\) 的反向对照。
* 时间周期五，取非标量对角正阵 \(B_j\) 与四阶旋转 \(O\)，满足
  \(B_{j+5}=OB_jO^{\mathsf T}\)。对
  \(A_\infty=B[(1+r^2)I-r(U+U^\dagger)]B,\ r=1/2\)，
  无穷线核为 \(B_j^{-1}r^{|j-l|}B_l^{-1}/(1-r^2)\)。
  正、负绕行各按四圈几何级数精确求和。八组缝的 \(AC-I\) 逐项为零，
  左乘 \(O^\rho\) 的最大单项残差为 \(6094/3075\)。两个切口分别加空间周期
  并改颜色缝，也严格满足 (R3) 的共轭关系。
* 三条空弧、六条收缩线，共 \(729\) 种绕行。颜色平均去掉 \(364\) 个分数标号，
  余下 \(365\) 个全在三条弧上给相同离散角色，其中 \(148\) 个用到截断长度。
  空弧上的整数代表可以不同。单条开线在零绕行也能残留分数频率，
  说明还必须核对每个窗口的局部不变性。
* \(q_0=11,\ M=30\) 时的共同模数为 \(25619985190800\)。
  加此数不改变任何所读角色。省去整数限高，即可得到与小代表不相等的原整数。

[原稿复算](../physical-momaudit105/check.py) 也已通过，包括有界指示插入和复周期的数值检查。
本目录 [输入指纹](INPUTS.sha256) 覆盖所审的八份正文，原稿的指纹覆盖其余 33 份上游文件。
有限复算只检验相应代数和反向例。若同一物理表上出现正紧形状列、固定能窗及固定正偏差
\(a(m_j)-w_j\ge\xi\)，即否证 (S1)。在固定格距上观察到趋零偏差与本结论相容。
