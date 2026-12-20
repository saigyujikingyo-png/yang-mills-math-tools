# 原运行、实形状、非零动量与原相的接口

本文对接 [PROOF](PROOF.md) 两端。符号 \(N\) 在第一节为原格的细化指标，在第三、五节局部另作整数。原周期 \(R\) 始终用整边。第 92 轮的条件定理以第 89 轮 [SOURCES](../physical-seed89/SOURCES.md) 的上游结果为前提。这里独立复核其使用，并给一条较短的末端传递。

## 1　物理输入与先后次序

对照[十月固定原件](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)，实际逐个检查的是 [本地指纹清单](sources.sha256) 中的文件。下表路径均以 YM/ 开头。

| 原件 | 此处实际使用 |
|---|---|
| Nonperturbative/HeadlineSpec.lean 143–155，Gauge/MatrixGroup.lean 20–26、111–117，Gauge/Lie.lean 178–182 | 固定紧矩阵群的给定表示和正参数，实李代数为非阿贝尔单代数。没有额外加连通性。 |
| Independent/ConstructionRun.lean 14–31，FullVolume/Cross.lean 30–53，Source/Construction.lean 38–45，R2I/Campaign/Accepted.lean 60–73、130–149，OPE/Therm/Request.lean 12–34 | 先固定一个 fundedRun。该族的 Makes.wilson 给 Selected，Funded.stoves 给 Poetry。用同一族选定提取与加细，不能为不同形状重挑历史。 |
| RG/History.lean 209–240，Wilson/Law.lean 29、55–87，Lattice/Scale.lean 28–99 | 每个 \(R=\mathrm{period}(p)\) 先固定，\(R\) 为 4 的倍数，\(a_N=1/d_N\)，\(d_N\) 为逐级奇因子乘积。用同一 \(\beta(N,p,N)\)，每根正边概率 Haar，全部 Wilson 面的价格 \(1-\Re\operatorname{Tr}(U_f)/\mathrm{repDim}\)。 |
| Extraction/Orders.lean 34–68，Inherited.lean 26–36，Limits.lean 29–40，Nonperturbative/Continuum.lean 28–47 | 先有各 \(p\) 的细格极限，再有沿选定周期列的极限，进一步加细保留有序读数。格阈值可以依赖该 \(p\)。 |
| EveryPhase/Extension.lean 51–80，EveryPhase/Projection.lean 20–25、91–103，Phase/Mixture.lean 78–116 | 每个支撑相有真实平移谱、反射热核和真空唯一性，分离词有连续性及满支撑重心。其有限词的 \(O(s^{-2})\) 热估计不能支付完整 Gauss 迹。 |

有限格沿坐标作时间，电核是各边上 \(e^{-\beta(1-A\cdot B)}\) 的乘积，\(A\cdot B=\Re\operatorname{Tr}(A^*B)/\mathrm{repDim}\)。该核由幂级数或实高斯积分给正半定性。时间边积分给规群平均投影，与电核和实磁权交换。两半磁权夹住电核，得到自伴正转移，核逐点非负，空间平移酉且与转移交换。普通正谱本征值 \(\lambda_i>0\) 取 \(E_i=-d_N\log(\lambda_i/\lambda_{\max})\)。所有正时长的展开都保留全部正本征值、真实整数重数与中心扇区。转移本征值为零的项在正时间消失，\(E_i=0\) 的项则每项贡献一，二者须区分。辅助斜空间是相应平移商格，局部面和积分相同。

对固定 \(R,N\) 只改变辅助周期，统一减去该裸作用的全无限体积压强。以下引用 [第 84 轮 Q1](../../2026-12-12/physical-axis84/RECTANGLE.md) 的上游熵输入及 [第 85 轮 P1](../../2026-12-12/physical-thermal85/PRESSURE.md) 的用法。对每个固定 \(\tau>0\)，在四边均至少 \(\tau\) 时，
\[
    S(t)\le H(t)=S(t)-tS'(t)\le C_\tau V_\perp,\qquad
    S(t)=\log\sum_i e^{-tE_i}.
\]
\(C_\tau\) 对原 \(R,N\) 一致。Q1 的多层局部条件信息估计是已用的上游纸面输入，本次没有重新证明其底层重整化估计，也没有把它归到原件的形式化定理中。这里不需要知道 \(C_\tau\) 随 \(\tau\downarrow0\) 的速率。

按 [PROFILE (A27)–(A33)](../../2026-12-12/physical-audit84/PROFILE.md) 的论证，谱幂插值使单轴压强导数为 \(-H(t)/(t^2 V_\perp)\)，所以在倒长度坐标中等度连续。由各轴格端点比较、逐轴插值与对角提取，在每个 \([\tau,\infty]^4\) 得共同的连续压强表 \(P\)。先每个固定 \(R\) 在原细化中抽取，得第一层表，再沿原盒提取的无界子列得第二层表。沿同一实截面变化序列，排好序的 \(z_i=e^{-E_i}\) 可先逐项取极限。对 \(u>0\)，\(\sum z_i^{u/2}\le A_u\) 在正紧形状盒上一致，故 \(\sum_{i>k}z_i^u\le A_u^2/k\)。正整数时长的迹确定有限测度 \(\sum z_i\delta_{z_i}\) 的全部矩，进而确定有序列及其正原子整数重数。由同一论证，各有序值连续且从前一层局部一致收敛。有限秩时末尾补零。极限真空可多重。四轴共同归一给
\[
 Z(t;\mathbf X)=e^{t B(\mathbf X)}\mathscr Z(t;\mathbf X),
 \quad B(\mathbf X)=V_\perp P(\infty,\mathbf X),\quad
 \mathscr Z(t;\mathbf X)=\sum_i e^{-t E_i(\mathbf X)} .
\]
两层表都可任取一轴作时间。固定任意有限个有理角和几何恒等式时，先取使所有辅助格合法的公倍数，沿原格距逼近所需尺寸。原 \(R d_N\) 未必被分母整除。这不妨碍辅助周期逼近，也不允许把辅助周期的分数位移冒充原格平移。普通实表的原 \(R^3\) 回读只需正时间的普通迹。

## 2　角度、联合标记与斜时间

固定两根旁观边 \(Y,Z\)，减去两轴面积项 \(b=YZP(\infty,\infty,Y,Z)\)。写 \(g(x)=B(x,Y,Z)-bx\)。则
\[
 e^{-btx} Z(t;x,Y,Z)
    =\sum_i e^{t(g(x)-E_i(x))}
    =\sum_i e^{x(g(t)-E_i(t))}.
\]
\(g\) 非负、不增、凸，可先以另一轴长 \(T\) 的真空归一对数迹除 \(T\)，再令 \(T\to\infty\)。对 \(x,x'>\tau>0\)，写
\[
 G_i(x)=E_i(x)+g(\tau)-g(x),\qquad
 r=\max\{(x-\tau)/(x'-\tau),(x'-\tau)/(x-\tau)\}.
\]
[ROOTS (R2)](../../2026-12-12/physical-thermal85/ROOTS.md) 给
\[
              r^{-1}G_i(x)\le G_i(x')\le rG_i(x).                \tag{1}
\]
本题用每条保留实际标记的实支。以下是复核该提升时须分开的三步。

1. 取任意 \(\eta>0\)，用 \(t=n\eta\) 的幂和构造 \(D(w,x)=\prod_i(1-w e^{\eta(g(x)-E_i(x))})\)。普通换轴在 \(\Re x>\tau\) 给幂和的复模至多局部常数乘 \(e^{n\eta g(\tau)}\)，因而近 \(w=0\) 解析无零。实边的第 \(l\) 个系数有 \(C^l/l!\) 上端，其余三边有 \(A^l\) 上端。以实边为底的矩形调和测度在更小紧集有正下界，得 \(C_1^l/(l!)^\epsilon\)，故 \(D\) 在 \(w\) 整平面延拓。倒根 \(\lambda\) 满足 \(|\lambda|\le e^{\eta g(\tau)}\)。任取 \(M>g(\tau)\)，\(\sup_\lambda|\arg(1-e^{-\eta M}\lambda)|\) 次调和，趋零倒根不影响正的局部最大值，有限根簇用解析多项式和孤立分歧点连续性。实边上为零，竖边上至多 \(\pi/2\)，以 \(\arg(x-\tau)\) 在上象限比较，下象限反射。沿实解析支取虚方向导数得到
\[
 \left|\frac{d}{dx}\log(1-e^{-\eta M}\lambda)\right|\le (x-\tau)^{-1}.
\]
积分后先 \(\eta\downarrow0\)，再 \(M\downarrow g(\tau)\)，即为 (1)。有序版本先控制每个根簇，有限实支在正紧段上无法逃到无限能量。实系数有限簇在碰撞点减去均值，若平方和非恒零，则其消失阶 \(2k\) 为偶数。根除以 \((x-x_0)^k\) 后多项式系数仍解析且可分成更小簇，按次数归纳给局部实解析编号。
2. 按 [SEAM §2](../physical-shear86/SEAM.md)、[CUBE §1](../physical-shear86/CUBE.md) 先处理每个固定有限有理平移群。将某一分量分母为 \(q\) 的轴当时间时长度为该边除 \(q\)，其余空间与余缝独立于这根边的长度。去掉新时间缝后，用旧时间的 \(q\) 倍再去其余缝，可由普通正实矩形支配。于是对固定角用单轴复时间的 Cauchy 估计取同列连续形状极限，再按可数角对角化。各孤立实谱簇在合法公倍数格上保留真实重数和有限群角色。按 [LABELS (2)–(3)](../physical-shift87/LABELS.md) 和 [PLANES §1](../physical-seed89/PLANES.md)，将带缝幂和生成式乘 \(D\)，实边第 \(l\) 个系数多付至多 \(l\) 倍，复紧集仍有指数上端，故也在 \(w\) 整。围道取每簇带角色的幂和。在碰撞点附近由 Vandermonde 逆解出各支角色，最多有极点，实轴上有界使极点可去。有限群与固定秩下角色值集合有限，故沿支恒定，交点取直和。对所有分母同时使用，给沿支保留的联合角色。每条支的实指数 \(\lambda_i=g-E_i\) 满足 \(|\lambda_i'|\le[g(\tau)-\lambda_i]/(x-\tau)\)，以半时长普通迹支付求和的导数，带缝变化率与分母无关。
3. 整数性还须排除仅按模数相容的非整数角色。按 [DIAGONAL](../physical-shift87/DIAGONAL.md) 取普通边 \(l\)、\(x_\pm=l\pm h,\ h=l/(n+1)\)，时间缝 \(\pm h\)。在 \(u=t+x,v=x-t\) 的同奇偶格中，两种读法有同一纯空间周期 \(2l\)、互逆的时间缝，斜时长为 \(x_\pm\)。切口穿过的 \(t,x\) 面用真实矩阵的实化，
\[
 e^{-\beta(1-A\cdot B)}
     =\int e^{\sqrt\beta\,\xi\cdot A-\beta}
            e^{\sqrt\beta\,\xi\cdot B-\beta}d\gamma(\xi)
\]
由 \(\|A\|=\|B\|=1\) 可核对。站点斜反射互换两半面，偶步转移为一层核乘伴随。未扭斜时间 \(l/2,2l\) 转回普通坐标，斜空间周期加 \(2l/b'\) 倍时间周期化成纯空间，\(b'=l/2,2l\)。未扭端点迹因此由普通矩形上控。斜时间导数由这两个端点给 \(O(1/l)\) 乘固定上端，互逆缝的实迹相等，故两斜迹相差 \(O(h/l)\)。再以分母无关的普通实支变化率把 \(x_\pm\) 各改回 \(l\)，保持各自的缝比例。归一扭迹 \(F\) 就满足
\[
                     |F(1/n)-F(1/(n+2))|\le C/n .
\]
这里 \(l,h\) 在每次固定 \(n\) 时可对齐到 \(8a_N\) 的整倍数，绝无任意旋转的有限环面等价假设。

按 [INTEGER](../physical-shift87/INTEGER.md) 写 \(F=\sum_j w_j\chi_j,\ w_j>0,\ \sum w_j=1\)。若 \(N\) 最终被每个固定整数整除，取任意共同聚点 \(\chi_j(1/N)\to z_j\)。对 \(N/(b+1)\) 到 \(N/b\) 的偶分母逐次相加给 \(|\sum w_j(z_j^{b+1}-z_j^b)|\le C/(2b)\)。取 \(b\to\infty\) 使各 \(z_j^b\to1\)，可用可数乘积中收敛子列的远距差。于是 \(\sum w_jz_j=1\)，所有 \(z_j=1\)。一般偶 \(n\) 向上取最近的 \(k!\) 倍，\(k\to\infty,\ k!\le\sqrt n\)，分母比较误差 \(O(n^{-1/2})\)，奇 \(n\) 用 \(2n\)。每个角色的居中余数因此是 \(o(n)\)。沿固定 \(p\ge2\) 的幂，前后余数之差为 \(p^{k-1}\) 倍且为 \(o(p^{k-1})\)，终必稳定。以 \(p=2\) 和 \(2n\) 比较即得同一个整数代表。三轴分别取相应正方形试验时间并保留联合表示，得到 \(\mathbf n_i\in\mathbb Z^3\)。整条论证只在实空间上给标记，不主张复能级有单值的联合标号。

## 3　初始非零动量下端及接触前的较大能窗

以原被测立方边长为单位，记 \(K=\mathscr Z(1/m;1,1,1)\le m^2,\ L=\log m,\ Q=\lfloor m/64\rfloor\)。[第 91 轮 SLICE](../physical-alias91/SLICE.md) 的证明在本题只用到如下形式。给任意趋零的正数列 \(\epsilon_m\)，对 \(E\le\epsilon_m m^2\)，充分大的 \(m\) 上每个真实坐标标记均满足
\[
       \log(2+|n|)\le 7(\log K+L+E/Q).                            \tag{2}
\]
该页引理的陈述中能窗较小。这里说明把它放宽所需的全部估计。

**固定斜空间。** 令 \(U=1/Q,\ \phi=1/[2Q(1-w)]-1/Q,\ w\in[0,1/16]\)。对 \(0\le j\le Q/8\) 取
\[
 t_j=1/(Q+j),\quad h_j=t_j+2\phi,\quad
 U_j=2t_j+2\phi,\quad x_j=(Q+j)U_j,\quad \vartheta_j=h_j/x_j .
\]
普通周期 \((t_j,h_j),(0,x_j)\) 在斜轴上为 \((U_j,2\phi),(x_j,x_j)\)。后者减 \((Q+j)\) 倍前者为 \((0,2)\)。故固定 \(w\) 时所有 \(j\) 共享一套斜空间与同一斜时间平移。先对有理 \(w\) 取这些有限数据的共同格。减去同一面积密度，有
\[
 G_j(w)=\sum_i a_{ij}(w)e^{2\pi i n_i\vartheta_j},
 \quad a_{ij}=\exp[t_j(g(x_j)-E_i(x_j))].
\]
此处 \(g\) 的两根旁观边为 1。斜时间端点 \(U/2,2U\) 的未扭迹用普通时间 \(U/4,U\) 和空间边 2 控制。对 \(\tau=1/m\)，普通换轴给 \(g(\tau)\le\log K/(1-\tau)\)，故由 (1) 两端均为 \(O(K)\)。\(7U/9\le U_j\le16U/15\) 保证到端点距离至少 \(U/4\)。用两端对斜实指数的正负分别付费，斜迹的 \(N\) 阶导数至多 \(C K N!(4/U)^N\)，先在同一有限格上算再取极限。

取 \(N\le Q/8\)，从 \(U_1,\ldots,U_N\) 外推至 \(U_0\)。差 \(U_0-U_j=2j/[Q(Q+j)]\)，Lagrange 系数为 \((-1)^{j-1}\binom Nj(1+j/Q)^{N-1}\)，故
\[
 G_0=\sum_{j=1}^N b_jG_j+O(K N e^{-N}),\qquad
 \sum|b_j|\le2^N e^{N/8}.
\]
余项用 \((8/Q)^N N!\le C N e^{-N}\)。有理 \(w\) 的这些不等式由普通表的连续性推广到全部实 \(w\)。同时 \(x_j\in[7/8,16/15]\)，\(|x'_j|\le2,\ t_j\ge 50/m\)，故 (1) 的逐支导数和半时长迹给 \(\sup_{j,w}\sum_i(a_{ij}+|a'_{ij}|)\le C K\)。

**逐个分离。** 设 \(\beta_0=E/Q,\ R_0=\log K+L+\beta_0,\ N=\lceil3R_0/2\rceil,\ b=e^{-\beta_0}/(mK)\)。扩大能窗后 \(R_0=o(m)\)，故 \(N\le Q/8\) 仍成立。对 \(0\le w\le b\) 乘 \((1-w/b)e^{-2\pi i n w/Q}\) 取实积分。因 \(\vartheta_0=w/Q\)，冻结主项的全部振幅后，各频率的余弦帐篷积分均非负，目标贡献至少 \(be^{-\beta_0}/2\)。冻结误差除 \(be^{-\beta_0}\) 至多 \(C/m\)，插值余项除同一量至多 \(C K N e^{-N+\beta_0}=o(1)\)，最后一步直接用 \(N\ge 3R_0/2\)。

当 \(j>0\)，有
\[
 \vartheta'_j=[Q(1-j/Q+2jw/Q)^2]^{-1},\qquad
 \vartheta''_j=-4j/[Q^2(1-j/Q+2jw/Q)^3].
\]
若 \(|n_i|<|n|/2\)，相位除 \(2\pi\) 的一阶导绝对值至少 \((1-32/49)|n|/Q\)，且单调。否则二阶导绝对值至少 \(2|n|/Q^2\) 且定号。切去一阶导绝对值小于 \(\sqrt{|n|}/Q\) 的部分，其余分部积分，任一子段的指数积分至多 \(C Q/\sqrt{|n|}\)。结合振幅总变差，非零目标满足
\[
             b e^{-\beta_0}\le C K 2^N e^{N/8} Q/\sqrt{|n|}.
\]
取对数得 \(\log |n|\le O(1)+4R_0+2(\log2+1/8)N\le O(1)+6.5R_0\)，从而 (2)。对本轮接触前回到原立方的 \(O(m^{1+225\varepsilon}L)\) 能量，(2) 的右端为 \(O(m^{225\varepsilon}L)\)，足以避开整除。候选区间的素数积估计只需对大偶数 \(N\) 用中心二项系数。若 \(\vartheta(N)=\sum_{p\le N}\log p\)，则递半得 \(\vartheta(N)\le3N\log2\)。小素数各幂总费至多 \(\sqrt N\log N\)，故
\[
 \vartheta(N)-\vartheta(N/8)
 \ge(5/8)N\log2-\sqrt N\log N-\log(N+1)>N/4 .
\]
这也给下文素数个数，见 [LINEAR (9)](../physical-seed89/LINEAR.md)。

**一枚素数的两个读法。** 以下核对 [SHEAR (A1)–(A9)](../physical-alias91/SHEAR.md)。取奇素数 \(m/128\le p\le m/8,\ u=1/(2p)\)。改变 \(y\) 边，以 \(E_i=E_i(1)\) 记原能量，置
\[
 A_i=e^{u(g(1)-E_i)},\qquad H_i=e^{2u(g(1/2)-E_i(1/2))}.
\]
用同一标记。对 \(\tau=1/m\)，(1) 给
\[
 \log(H_i/A_i)\le 2u g(\tau)+uE_i/(m-1),\quad
 A_i,H_i\le2e^{-3E_i/m},\quad
 \sum_i(H_i-A_i)_+\le C K L/m .
\]
最后一式用 \(H_i(1-e^{-\log(H_i/A_i)})_+\)。记 \(A(f),H(f)\) 为加权和。对任意有理 \(h\)，记 \(c=2ph\)，取 \(q=2p,p\) 两种
\[
 V_d=(1/q,c/q,d u,0),\qquad Y_q=(0,0,q u,0),\quad
 r d-kq=1 .
\]
换基为 \(qV_d-dY_q=(1,c,0,0)\) 和 \(rV_d-kY_q=(r/q,rc/q,u,0)\)，行列式为一。两张新表的时间同为 \(u\)，空间相同，时间缝为第一根新空间轴的 \(r/q\)。按 \(d\) 的单位类平均，有限阶平移各角色非负权乘
\[
 c_{2p}(l)-c_p(l)=\big((-1)^l-1\big)
      (p\mathbf1_{p\mid l}-1)/(p-1)\le2/(p-1).
\]
奇数 \(p\) 倍处是 \(-2\)，不能取绝对值。未扭新迹按旧轴读为时长 1、空间 \((1,u,1)\)、沿 \(x\) 缝 \(c\)，去缝换轴得 \(A(1)\)。于是
\[
 A(c_{2p}(n_y)\cos(2\pi h n_x))
 -H(c_p(n_y)\cos(4\pi h n_x))\le 2A(1)/(p-1).                  \tag{3}
\]
这里两次面积同为 \(u\)，保留了两边的 \(c/q\)，未将 \(c\) 提前按 1 化简。

指定 \(E_*\le mL,\ n_{*,x}\ne0\)。在 \(E_i\le mL\) 上 (2) 给 \(|n_{i,b}|\le m^{480}\)，每个非零坐标只被常数枚候选素数整除。其余热权由 \(2e^{-3E_i/m}\) 支付，至多 \(2K/m^2\)。在 \(\gg m/L\) 枚素数中平均，上述权共用 \(2e^{-E_i/m}\) 上端。故有同一 \(p\nmid n_{*,x}\) 满足
\[
 (A+H)(n_y\ne0,\ p\mid n_y)\le C K L/m .
\]
选择与 \(h\) 无关。令 \(I=\{n_y=0\}\) 及 \(F_A(h)=A(I;\cos(2\pi h n_x))\)，\(F_H\) 类同。(3) 给 \(F_A(h)\le F_H(2h)+O(KL/m)\)。取 \(h=0\)，加上正部之和的两倍得 \(\sum_I|A_i-H_i|\ll KL/m\)。故 \(D(h)=F_A(0)-F_A(h)\) 有 \(D(2h)\le D(h)+O(KL/m)\)。从 \(h/2^J\) 取 \(J=\lceil490\log_2m\rceil\) 次倍角，对低窗用 \(1-\cos v\le v^2/2\)，高窗用前述尾和，得 \(\sup_{h\in[0,1]\cap\mathbb Q}D(h)\ll K L^2/m\)。对 \(h=l/p\) 平均并加回非零倍数，对 \(1/p\) 的普通归一热权 \(W\) 便有
\[
                 W(p\mid n_y,\ p\nmid n_x)\ll K L^2/m .
\]

**最后两次正交反演。** 在同一立方 \(t=1/p\)，缝 \((b,d,0)/p\) 对 \(d\ne0\) 可换为 \((b/d,1/d,0)/p\)。取 \(b=-\kappa\) 并求和，扣去 \(p\mid n_x\) 的同项，得
\[
 \begin{split}
 W(n_y=\kappa n_x\bmod p,\ p\nmid n_x)
  &=W(p\mid n_y,\ p\nmid n_x;\cos(2\pi\kappa n_x/p))\\
  &\quad+p^{-1}W(p\nmid n_x;1-\cos(2\pi\kappa n_x/p)).
 \end{split}
\]
取 \(\kappa=n_{*,y}/n_{*,x}\bmod p\)。沿 \(z\) 反演前两轴，记 \(w_{a,b,c}\) 为三维余类热权，\(\omega=e^{2\pi i/p}\)。有
\(\sum_l w_{a,b,l}\omega^{dl}=\sum_l w_{da,db,l}\omega^{l/d}\)。
对目标 \((a,b,c)\) 乘 \(\omega^{-dc}\)，补上 \(d=0\) 后再取模，因 \(a\ne0\)，右边扫过上述模线全部非零点，得到
\[
 p e^{-E_*/p}\le p w_{a,b,c}\le 2 W(n_y=\kappa n_x\bmod p,\ p\nmid n_x)
 \ll K L^2/m.
\]
所以 \(e^{-128E_*/m}\ll K L^2/m^2\)。对 \(1\le\rho<2,\ K\le m^\rho\)，任何非零动量最终必有
\[
                    E_*>\frac{2-\rho}{256}mL .                  \tag{4}
\]
本轮初始及每次重启皆属这一范围。取终点的 \(\rho=1\) 也合法。 (4) 的证明没有以当时尚未得到的零动量秩上端为输入。

## 4　终点的八倍盒上端

这是绕开第 89 轮末次频率估计的直接方法。用 [PROOF §6](PROOF.md) 的终点 \(T_e,s_e,m_e\)，记 \(m=m_e,\ L=\log m\)，长度以 \(T_e\) 为单位。终点满足 \(K\le m^{1-\theta}\)，以下只用充分大的单个 \(m\) 及
\[
          K=\mathscr Z(1/m;1,1,1)\le m/2^{23}.
\]
由 (4) 在该立方取 \(\rho=1\)，非零动量 \(E>mL/256\)。对 \(\mathbf X\in[1,8]^3\)，(1) 取 \(\tau=m^{-1/2}\) 并用 [PROOF §1](PROOF.md) 的真空预算，三次倍率之积至多 \(2\cdot 8^3=2^{10}\)，每次 \(g(\tau)\le3L\)。对 \(v=2^{10}/m\) 一致得到
\[
 Z_v:=\mathscr Z(v;\mathbf X)\le 2K\le m/2^{22},
 \qquad
 \mathbf n_i\ne0\ \Longrightarrow\
 E_i(\mathbf X)\ge mL/2^{18}-9L\ge mL/2^{19}.                 \tag{5}
\]
减去的每项至多 \(3L\)，因为各次倍率均至少一。若从 \(m^{1-\theta}\) 推到本节输入，所需 \(m\) 的阈值允许依赖固定 \(\theta>0\)。

为保留实际余量，取
\[
 \Lambda=\log(m/K),\qquad H=\min\{\Lambda,L/128\},\qquad
 h=\left\lceil\max\{m/2^{15},\ mH/2^{20}\}\right\rceil,
 \qquad k=h-1 .
\]
第 \(h\) 个 \(v\) 时热权至多 \(Z_v/h\)。因为 \(23\log2\le\Lambda\le L\)，所以 \(\log(h/Z_v)\ge\Lambda-16\log2\ge\max\{7\log2,(7/23)\Lambda\}\)。故时间 1 的尾和与三份半缝差有
\[
 \mathcal T_k:=\sum_{i>k}e^{-E_i}\le Z_v(Z_v/h)^{1/v-1},
 \qquad A_b:=2\sum_{n_{i,b}\ {\rm odd}}e^{-E_i}
       \le 4m e^{-mL/2^{20}} .
\]
线性项取大时，尾和负对数下端为 \((7\log 2/2^{10})m-O(L)\)，高于 \(112h\)，因为 \(\log2>2/3\)。对数项取大时，负对数至少 \(7m\Lambda/(23\cdot2^{11})-O(L)>112h\)，用 \(1/v-1\ge m/2^{11}\) 和 \(7\cdot2^9>112\cdot23\)。半缝项同样充分，因 \(112H\le(112/128)L\)，而 \(112\cdot2^5=3584=o(L)\)。上端全与 \(\mathbf X\) 无关，于是
\[
  \mathcal D_k(T_e):=
  \sup_{\mathbf X\in[T_e,8T_e]^3}
  \max\left\{\sum_{i>k}e^{-T_eE_i(\mathbf X)},\
          \max_b 2\sum_{n_{i,b}\ {\rm odd}}e^{-T_eE_i(\mathbf X)}
  \right\}<e^{-112h}.                                         \tag{6}
\]
该严格余量只须在固定有限的 \(T_e,m_e,k\) 上取得一次。可以有多个额外零能，尾和照编号切开，无须第 \(k\) 与第 \(k+1\) 项有间隔。

**可选的去截断。** 若另用 [ZERO (1)](ZERO.md) 取 \(\rho_0=1,c=1\)，原立方非零动量即有 \(E>mL\)。于是 (5) 的能量下端改为 \(mL/2^{11}\)，半缝上端改为 \(4m e^{-mL/2^{12}}\)。这允许取 \(H=\Lambda\)，因 \(112/2^{20}<1/2^{12}\)。普通尾和估计完全相同。原稿的共同正隙及下面带有 \(\theta\) 的下界不需这个附加步骤。

## 5　倍距与原盒

复核 [第 88 轮 CUBIC (49)–(52)](../physical-scale88/CUBIC.md)。记 \(D_j=(16\cdot2^j+6j+96)h,\ j\ge0\)，故 \(D_0=112h\)。由第一节的紧集收敛和第二节的半缝收敛，(6) 严格传给同列充分靠后的第一层表。现固定其中一张，证明
\[
       \mathcal D_k(T)\le e^{-D_j}\Longrightarrow
                  \mathcal D_k(2T)\le e^{-D_{j+1}}.              \tag{7}
\]
按倍时平方，改以 \(2T\) 为单位，\([1,4]^3\) 上的目标量至多 \(e^{-2D_j}\)。逐根把空间边从 \([1,4]\) 扩至 \([1,8]\)，每根损失至多 \((29+2j)h\)。以下 \(\epsilon=e^{-G}\) 是单步开始的上端，\(G=2D_j\) 或已减前一、两次损失。

**半缝。** 固定其余两根，写 \(B(x)=bx+g(x)\)。由 \(\mathscr Z(1;4,Y,Z)<h\) 和普通换轴有 \(3g(1)\le\log h\)。若 \(4<x\le8,\ 1\le t\le2\)，置 \(n=\lceil k(x-2)\rceil\le6k,\ \lambda=(x-2)/n,\ u_l=2+l\lambda\)。对 \(0\le l\le2k\)，\(t\le u_l\le4\)。将 \(Z-Z^b\) 的半缝差乘 \(e^{-u_l B(t)}\) 后仍至多 \(\epsilon\)，因为 \(tB(u_l)-u_l B(t)\le0\)。沿 \(u_l\) 读为两份 \([0,1]\) 上的矩差。

- 普通正测度在起点 2 去掉前 \(k\) 个编号后质量至多 \(\epsilon\)。若半缝在旁观轴，换轴后它是斜空间上的普通正测度，首指数受 \(B(t)\) 上控，因原方向 \(0\le Z^b\le Z\) 可令 \(u\to\infty\)。只需任取固定极限，实轴有限时刻共同成立。
- 若沿 \(x\) 缝，必须用 [HALF (30)](../physical-scale88/HALF.md)，新时间 \(u_l/2\)、空间边 \(2t\)，余缝为 \(t\)。此时是有号矩，衰减率为 \(g(t)-g(2t)/2+E_i(2t)/2\ge0\)，起点恰支付时间 1，故去前 \(k\) 个编号后全变差也至多 \(\epsilon\)。

[RECURRENCE (27)](../physical-scale88/RECURRENCE.md) 的常数可直接核对。用普通主原子作双根（第二测度为正时）或双方主原子各作单根，补零至 \(2k\)，得首一多项式 \(P\)。在 \([0,1]\) 上 \(|P|\le1\)，系数绝对和至多 \(2^{2k}\)。正测度情形用 \(P\ge0\) 及前 \(2k+1\) 份矩差，另一情形直接用尾和，均使 \(\int |P|\,d|\mu-\nu|\le(2+2^{2k})\epsilon\)。矩差生成式乘 \(w^{2k}P(1/w)\) 后各系数至多此数，除回来由 \((1-w)^{-2k}\) 控制。第 \(n\) 个矩差至多 \((2+2^{2k})\binom{n+2k}{2k}\epsilon\le2^{10h-1}\epsilon\)。改回原分母至多再付 \(h^{8/3}\)，因为 \(xg(t)-tg(x)\le8g(1)\)。

**普通尾和。** 在沿 \(x\) 缝的等式里另去掉换轴后的余缝，费用至多 \(\epsilon\)，之后才能交换新时间和新空间。置
\[
 r=e^{B(x)-2B(x/2)}\in[h^{-2/3},1],\quad
 a_i=r e^{-E_i(x)},\qquad b_i=e^{-2E_i(x/2)} .
\]
在 \(1\le t\le2\)，两列 \(t\) 次幂和差至多 \(\delta=h^{8/3}2^{10h}\epsilon\)，并有 \(\sum_{i>k} b_i\le\epsilon^2\)。令 \(N=2D_j,\ L_0=G-(28+2j)h,\ v_0=e^{-L_0}\)。有 \(N\ge2h,\ N/h\le224\cdot2^j,\ 0<L_0\le N\)。据 [TAIL (47)](../physical-scale88/TAIL.md) 只须
\[
     e^{L_0}[e^2(N/h+2)]^{2h}(\delta+\epsilon^2)<1 .
\]
核常数有 \(2\log[e^2(N/h+2)]<15+2j\)，\(\log(h^{8/3}2^{10h}+1)<10h\)，故严格成立。

具体地，在 \([v_0^{1/N},1]\) 内至多取 \(h\) 个二重插值节点，对 \(z^{-N}\) 作 Hermite 插值 \(P\)。余项的正偶阶差商给 \(P(z)\le z^{-N}\) 于 \(z>0\)。在最小节点 \(z_*\) 左侧，Newton 展开以它开头，后续各项非负，故 \(P\ge z_*^{-N}\)。第 \(l\) 阶差商模至多 \(e^{L_0+l}\binom{N+l-1}{l}\)，首一因子系数绝对和至多 \(2^l\)，相加给 \(\|P\|_1\le e^{L_0}[e^2(N/h+2)]^{2h}\)。由时刻 \(1+l/N,\ 0\le l\le2h-1\) 的幂和，
\(\sum_i a_iP(a_i^{1/N})\le k+\|P\|_1(\delta+\epsilon^2)<h\)。
若 \(a_h\ge v_0\)，取前 \(h\) 个根作插值节点，左边至少 \(h\)，矛盾。再取所有 \(a_i\ge v_0\) 的根加上阈值根，便得 \(\sum_{i>k}a_i\le h v_0\)。可重复节点按重数处理。改回原分母付 \(h^{2/3}\)，由 \((5/3)\log h<h\) 得本次费用至多 \(e^{-G+(29+2j)h}\)，也覆盖半缝。三次后
\(2D_j-3(29+2j)h=D_{j+1}+3h\)，故 (7) 得证。

**原有限格到全部支撑相。** 每张第一层表各做有限步 (7)，取 \(t_R=2^j T_e\in[R/4,R/2]\)。因 \(R\in[t_R,8t_R]\)，原截面 \(R^3\) 上
\[
     S_R(R/2)\le\log h,\qquad
     \sum_{i>k}e^{-t_R E_i}\le e^{-16h\,t_R/T_e}.
\]
若有相在 \((0,16h/T_e)\) 有非零投影，取 \(0<g<16h/T_e\) 使 \((0,g)\) 仍有非零投影。每个固定 \(R\) 再回到该表的充分细原格，时长 \(t_R\) 可用实谱幂，尾和严格小于 \(e^{-g t_R}\)，且 \(S_R(R/2)\le\log h+1\)。由此原有限格 \(N_R(g)\le k\)。[PHASE](PHASE.md) 取 \(n=k^2+1\) 立即矛盾。也可原样调用上游较强的 [RANK (73)](../../2026-12-12/physical-cooling85/RANK.md) 的 \(R^3\) 计数。这里的选择次序是终点固定、\(k\) 固定、原周期充分大、再按每个周期取任意细的原格。没有对全部原盒同时要求一个固定的细化阈值。

所以每个指定支撑相的真实正能谱满足
\[
     \boxed{\displaystyle
        \Delta_\xi\ge\frac{16h}{T_e}
        \ge\frac1{s_e}\max\{2^{-11},\ H/2^{16}\}.}
\]
特别在 [PROOF §6](PROOF.md) 的终点有 \(\Lambda\ge\theta L\)，且 \(\theta<1/128\)，所以两种 \(H\) 都至少为 \(\theta\log m_e\)。真空唯一性只在各支撑相取自十月原件。该下端可小至无法实用，因为 \(s_e\) 是经过固定但可能极多次重启后的物理时长。它既不提供短热迹输入，也没有给出实际 Wilson 运行的无条件隙。
