# 在每段空弧上分别提取同一个动量

本页用 [ATLAS (A4)–(A6)](ATLAS.md) 的有限图和无穷时间线估计。
目标是对 [TRANSFER (18)](../physical-segments105/TRANSFER.md) 的辅助积分
\(\mathcal Z_b\) 给出逐个整格角色的上端。写
\[
 \mathcal B=\prod_{i=1}^3\mathbb Z/L_i,\qquad
 a(m)=2\pi |m/\mathbf a|,\qquad
 a_{\mathcal B}(\bar m)=\min_{m\equiv\bar m\bmod(L_i)} a(m),
\quad
 \widehat{\mathcal Z}(\bar m)=\frac1{|\mathcal B|}
   \sum_{b\in\mathcal B}e^{-2\pi i\sum_i \bar m_i b_i/L_i}\mathcal Z_b .
\]
\(T=n k,\ k=\lceil L\ell\rceil,\ \ell=\log H\)。
对任意固定 \(0<\delta<1/10,\ L\ge1,\ P>0\)，在 (T0) 的区间一致有
\[
 \boxed{\quad
 \frac{|\widehat{\mathcal Z}(\bar m)|}{\mathcal Z_0}
  \le \mathcal P\exp[-(1-4\delta) k\,a_{\mathcal B}(\bar m)]
                                 +O(H^{-P}) .\quad}                 \tag{W1}
\]
\(\mathcal Z_0\) 为无缝积分，\(\mathcal P=\ell^{O(1)}\) 可依赖已固定参数。
符号 \(\widehat{\mathcal Z}\) 不预设非负。
这里只延拓**低空间频率在窗口间的高斯协方差及行列式**。
所有局部可测插入始终在实自变量上积分。

## 1　取窗口，分配空间缝

按 [CENTER (C4)–(C5)](CENTER.md)、[ATLAS §1–2](ATLAS.md)
在每张图上保留有界的第零片分配函数 \(w_f\)。
将 \(\exp(\sum_j G_{b,j})\) 展到固定阶 \(r\)，其中
\((r+1)/2>P+2\)，余项至多 \(H^{-(r+1)/2}\mathcal P\)。
每个乘积连同 \(w_f\) 至多读 \(r+1\) 个时间窗口，
各宽度至多 \(C w=o(n)\)。记其并为 \(I\)，始终包含第零片。
相邻窗口间无读取的时间层数记为该空弧的长度。
保留长度至少 \(\delta T/(2(r+1))\) 的所有空弧，记其数目为 \(g\)，
长度为 \(d_1,\ldots,d_g\)。对充分大的 \(H\)，
\[
      1\le g\le r+1,\qquad D_*=\sum_{\alpha=1}^g d_\alpha
             \ge(1-\delta)T,\qquad
          d_{\min}\ge\delta T/(2(r+1)).                            \tag{W2}
\]
这里 \(D_*\) 只指空弧长度和。每条保留空弧内部取一条整数切口。

总空间位移先给定为一个**整数**向量 \(b\)。
在各切口任意分配 \(b_\alpha\in\mathbb Z^3\)，使 \(\sum b_\alpha=b\)。
可先转动基本时间区间，使最后一条切口在 \(T-1\) 与 0 之间。
此处第零片的分配函数随同其原来位置移动。慢变量按
\(x_{j+T}=O x_j\) 延拓，快变量按 (C3) 延拓，
通过原切口的窗口也在新基本区间内完整。对固定 \(k_{\rm col}\)
这次转动是逐片正交换元，至多多出若干个 \(O\) 或 \(O^{-1}\)；
颜色缝在转动后的基本区间末端。再在每个切口之间整段同作扭转空间平移，
令全部空间缝出现在指定切口。若 \(B(j)\) 是在新基本区间内
到达 \(j\) 层以前的切口位移之和，改变变量为 \(v'_j=P_{-B(j)}v_j\) 即可。
局部乘积变成同一实函数 \(F_I(v'_I)\)，与 \(b_\alpha\) 无关。
这是 [ATLAS §2](ATLAS.md) 的完整空间和不变性，
也适用于 \(w_f\)。此式可用任意总和 \(b\in\mathbb Z^3\)：
原空间周期识别只有 \(b\bmod(L_i)\)，而 \(P_{b+L_i e_i}=P_b\operatorname{Ad} f_i\)。
多出的因子可吸收到 \(k_{\rm col}\) 的概率 Haar 积分中，
因 \(f_i\in Z(K_f)\)。下文还将核对每个切口单独加一空间周期。

## 2　无穷线求和

取 [ATLAS (A5)](ATLAS.md) 中
\[
        K>\frac{2(r+1)(P+3)}{(1-\delta)\delta}
\]
并固定。令 \(C_p=A_p^{-1}\) 为无穷线的协方差，
\(H_p=\log A_p\)，均在相应空间频率块上。
对窗口内 \(j,l\)，有限时间圆的协方差块为
\[
 C_{jl}(b_1,\ldots,b_g)\big|_p
   =\sum_{\rho\in\mathbb Z}
       e^{i p\cdot[B(l)-B(j)+\rho b]}\,(C_p)_{j,l+\rho T} O^\rho . \tag{W3}
\]
\(O\) 在各个 \(p\) 块上保持该块，因为 \(k_{\rm col}\) 与所有 \(f_i\) 交换。
对数行列式为
\[
 \begin{split}
 H_{\rm loc}&=\sum_{j=0}^{T-1}\sum_p\operatorname{Tr}(H_p)_{jj},\\
 \log\det A_b
  &=H_{\rm loc}+
    \sum_{j=0}^{T-1}\sum_p\sum_{\rho\ne0}
        e^{i\rho p\cdot b}\operatorname{Tr}\big[(H_p)_{j,j+\rho T}O^\rho\big].
 \end{split}                                                       \tag{W4}
\]
所有频率和都在原实空间的复化中计算重数，不将共轭色另行加倍。

证明时先令全部位移放在末端。
将 \(l\) 层的输入在覆盖上以 \(O^\rho P_{\rho b}\)
延到 \(l+\rho T\)。用无穷线预解式逐列求和，(A5) 保绝对收敛。
每一列乘回有限带宽的 \(A_\infty+s\) 给对应延拓的单位列，
且输出满足相同端点识别，因为时间平移 \(T\) 后系数由 \(O\) 共轭。
这就是有限圆的逆。加上第 1 节逐段的正交换元得到 (W3)。
对数用预解式的积分表示，\(\rho=0\) 保留标量减项，
其余 \(\rho\ne0\) 由 (A5) 证明中的大 \(s\) 二次衰减可绝对积分求和，
对全部对角块取迹得 (W4)。
\(H_{\rm loc}\) 为实数，对窗口位置和切口选择均相同，
因 \(j\mapsto\operatorname{Tr}(H_p)_{jj}\) 有周期 \(T\)。

令 \(\mu_f\) 表示 (C5) 提走的公共正底，含慢域指示、精确慢作用、
Haar 因子及高斯常数，另乘 \(e^{-H_{\rm loc}/2}\)。
对每个图有
\[
                           \int d\mu_f\le 2\mathcal Z_0 .           \tag{W5}
\]
确实 (W4) 中的非局部部分在实整数位移上至多
\(\mathcal P e^{-c_f k}=o(1)\)，由 \(n|p|\ge\gamma_f>0\) 及 (A5)。
无缝图内先不乘 \(w_f\)，则所余条件快积分在这份底上为 \(1+o(1)\)，
由 (C4)–(C5) 和快球尾。这个无权图的积分至多为普通总积分，
因为它是 \(\chi=1\) 内一块一一计数的域。
(W5) 不要求分配函数有正下界。
图外可直接按 [TREE (T6)](TREE.md) 的思路作相对估计。
无缝积分中令所有边在恒等元的 \(H^{-1}\) 球内，全部面在 \(\chi=1\) 内，
由行的绝对字长矩和 (A1) 给 \(\mathcal Z_0\ge e^{-C V(1+\ell)}\)。
另取 \(P_{\rm face}>2(A+3)+3\)，
任一缝下 \(\max q_f>\epsilon\ell^{P_{\rm face}}\) 的积分至多为
\(\exp[-c y^{-C}\ell^{2P_{\rm face}}+o(1)]\)，
仅用直接项和其余行平方非负。比例仍为 \(\epsilon_\infty\)。
这个 \(P_{\rm face}\) 对应 (T6)、ATLAS §1 的 \(P\)，
可与 (W1) 所指定的精度 \(P\) 分别选取。
由 (W4)–(W5) 及有限图个数，每种整数缝的总积分都至多为
\(C\mathcal Z_0\)。因此上述 Taylor 误差、截球尾和可能的全局
\(e^{\pm\epsilon_\infty}\) 夹取都可在除以普通积分后按原精度计价。
本页不依赖 (T1) 的树行列式或 (F4) 的真空差。

## 3　只延拓跨过长空弧的低模

(W3) 中每项对应从 \(j\) 到 \(l+\rho T\) 的有向直时间段。
把每个切口按周期复制到实线上，令 \(n_\alpha\in\mathbb Z\)
为该段经过第 \(\alpha\) 类切口的有符号次数。
则 \(B(l)-B(j)+\rho b=\sum_\alpha n_\alpha b_\alpha\)。
每次经过切口必走过它所在的整条空弧，因为起点终点都在 \(I\) 内。
故
\[
        \sum_\alpha |n_\alpha| d_\alpha\le |l+\rho T-j|.           \tag{W6}
\]
(W4) 的非局部项有同式，\(n_\alpha=\rho\)。
在 (W3) 中保留所有没过切口的项。
在 (W3)、(W4) 的过切口项中，仅保留 \(|p|\le K/n\) 的项。
在实整位移上，所去部分在协方差算子范数和对数行列式绝对值上均至多
\[
       \mathcal P\,\exp[-(1-\delta)K d_{\min}/n]
                               \le\mathcal P H^{-P-3}.             \tag{W7}
\]
这里 \(k\ge\ell\)，已对所有绕行、空间色和时间层求和。

在保留项上令 \(b_\alpha\) 独立变化为复向量 \(z_\alpha\in\mathbb C^3\)，取管域
\[
          |\Im z_\alpha|\le(1-2\delta)d_\alpha .                   \tag{W8}
\]
通过 (W6)，相位的增长至多为
\(\exp[(1-2\delta)|p||l+\rho T-j|]\)。
(A5) 因此还留下 \(\exp[-\delta |p||l+\rho T-j|]\)，
每个保留的过切口项相加后至多
\(\mathcal P e^{-c_f\delta d_{\min}/n}=o(1)\)。该量乘任意固定的
\(\ell\) 幂仍趋零。级数在稍大的管域内也绝对局部一致收敛。
将 (W4) 的保留非局部项记为 \(h(z)\)。
将 (W3) 的保留项换回实空间基底，取普通转置的对称部分记为 \(C(z)\)。
实整数点的精确协方差原本就对称，取对称部分不增 (W7) 的误差。
压缩只取 (A4) 约束后的整片独立坐标。

设 \(C_*\) 是同域的无空间缝精确窗口协方差。
由 (D5) 的扭转版本，\(C_*^{\pm1}\) 范数均至多 \(\mathcal P\)。
设窗口的实维数为 \(d_I\le\mathcal P\)。则在 (W8) 上
\[
 E(z)=C_*^{-1/2}(C(z)-C_*) C_*^{-1/2},\qquad
            d_I\|E(z)\|+|h(z)|=o(1).                              \tag{W9}
\]
这是由于不过切口的项完全相同，过切口项只需用上面的统一小量。
在实整数点，与精确圆的比较另有较高的 (W7) 精度。
不把 (W9) 中未定指数的 \(o(1)\) 当成 (W7)。

## 4　可测插入及真正的周期

对任意一个 \(F_I\) 的乘积，取
\[
 \mathcal F(z)
  =\frac1{\mathcal Z_0}\int d\mu_f\ e^{-h(z)/2}
     \int_{\mathbb R^{d_I}} F_I(C_*^{1/2}v)\,
      \frac{\exp[-v^{\mathsf T}(I+E(z))^{-1}v/2]}
           {(2\pi)^{d_I/2}\sqrt{\det(I+E(z))}}\,dv .             \tag{W10}
\]
根按 \(\exp(\operatorname{Tr}\log(I+E)/2)\) 取原点支。
由 (W9)，密度绝对值的积分至多
\(\exp(C d_I\|E\|)\)，用实高斯 \(e^{-(1-C\|E\|)|v|^2/2}\) 直接支配。
故 \(\mathcal F\) 在 (W8) 全纯且模至多
\(C\sup |F_I|\)，用了 (W5)。
在整位移上 (W10) 与精确条件积分的差，
除以普通总积分后至多 \(\mathcal P H^{-P-3}\sup |F_I|\)。
这是 (W7) 和有限维高斯相对熵的直接结果。若用复对称部分，
亦可沿两协方差间线段微分密度，积分损失至多 \(C d_I\) 乘相对扰动范数。
不需微分 \(F_I\)。

下面核对 \(\mathcal F(z)\) 关于**每条**空弧、每个分量的周期 \(L_i\)。
在 \(z_\alpha\) 加 \(L_i e_i\)，同时将积分变量
\(k_{\rm col}\) 改为 \(k_{\rm col} f_i^{-1}\)。
\(F_i=\operatorname{Ad}f_i\) 在 \(\mathfrak k\) 上恒等，
慢域、整条 \(x\) 延拓、慢作用、慢体积及 \(H_{\rm loc}\) 不变。
(W4) 的新相位 \(e^{i\rho p_i L_i}\) 在该块上即 \(F_i^\rho\)，
与 \(O^\rho\) 的改变抵消。令 \(\sigma_\alpha(j)\) 是基本区间内
\(j\) 以前是否经过该切口的指示，末端切口取零。
(W3) 的次数为
\(\rho+\sigma_\alpha(l)-\sigma_\alpha(j)\)，
故抵消之后 \(C(z)\) 只受逐片正交矩阵
\(F_i^{-\sigma_\alpha(j)}\) 的共轭。未过切口的项亦满足此变换。
转置对称化与它相容。每个被读窗口都完整位于切口之间，
局部函数在窗口上同时作用 \(F_i=P_{L_i e_i}\) 时不变。
即使 \(C_*\) 在该变换下改变，(W10) 内的密度只由 \(C(z)\) 决定：
在原实变量还原后其行列式根取近正定的支，实正交换元保此支。
也可沿 (W8) 从实参数解析延拓验证。
所以 (W10) 确为所需周期函数。只在 \(p\) 上逐模作绝对值比较而不积分
\(k_{\rm col}\)，一般得不到这个整数周期。

## 5　多个空弧的同一角色

(W10) 对 \(g\) 个变量取连续 Fourier 系数，指标 \(m_\alpha\in\mathbb Z^3\)。
在每个复向量上，沿 \(m_\alpha/\mathbf a\) 或其反向移动到 (W8)
所许的长度，符号取使指数下降。周期性消去竖边，给
\[
        |\widehat{\mathcal F}((m_\alpha))|
          \le C\sup|F_I|\exp\left[-(1-2\delta)
                   \sum_\alpha\frac{d_\alpha}{n}a(m_\alpha)\right]. \tag{W11}
\]
在整数网格对**每个** \(b_\alpha\in\mathcal B\) 以相同角色 \(\bar m\)
作归一离散 Fourier 求和，留下 \(m_\alpha\equiv\bar m\bmod(L_i)\)。
留出指数中的 \(\delta\)，利用 \(a(m)\ge c|m|\) 和
\(d_{\min}/n\ge\delta k/(2(r+1))\)，对所有别名求和仅损失固定因子。
其余指数至多
\[
        -(1-3\delta)(D_*/n)a_{\mathcal B}(\bar m)
                    \le -(1-4\delta) k\, a_{\mathcal B}(\bar m).
\]
精确的整数点条件积分只依赖 \(\sum_\alpha b_\alpha\bmod(L_i)\)：
先按第 1 节把所有空间缝合回一条，整周期用 \(k_{\rm col}\) 换元。
因此这 \(g\) 次离散平均就是原乘积的**一次**总位移 Fourier 系数。
(W7) 的误差在归一平均中不放大。

最后按 Taylor 系数、各时间起点及有限图求和。
乘积上确界之和由 (C4) 及 \(0\le w_f\le1\) 控制。
\(g\) 可随该乘积变化，(W2) 的下界一致。
补回 (W5) 之后列出的误差得 (W1)。这一步利用了每一空弧的同一角色。
只选最大空弧会把指数率损失为 \(1/(r+1)\) 量级。
