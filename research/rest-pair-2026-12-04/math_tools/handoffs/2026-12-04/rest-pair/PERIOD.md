# 周期盒的零动量、热圆与物理体积

沿用主控第三十三轮的规范。\(g=(B_{xz}-B_{yz})/\sqrt2\)，\(h=V^{-1/2}\sum U_xg\)，\(W_n=\langle h,P^nh\rangle\)，\(G=W_0-W_2\)。本卡的观测词 \(M=\sqrt2 h\)。主稿的 \((81\beta^2)^{-1}\le G\le104/\beta^2\) 是额外的 Wilson 输入。以下估计在每个有限盒成立。

独立核验的方法是对归一 \(h\) 的谱律和 \(x^2\) 用 Jensen。令 \(R=W_0/G\)，得到 \(R(1-1/R)^{n/2}\le W_n/G\le R\)。取 \(n/k\to\alpha>0\)，若 \(R/k\) 有子列下端 \(\varepsilon>0\)，该子列上的 \(W_n/(kG)\) 下极限至少为 \(\varepsilon e^{-\alpha/(2\varepsilon)}\)。又 \(kW_k/G\le C_k\le kR\)。因此原稿把 \(C_k=o(k^2)\) 化为 \(\beta^2 aW_{\lfloor\tau/a\rfloor}\to0\) 正确，需 \(ka\to b>0\)。要使旧投影相对指定波的损失也消失，另需原先同源时间窗比的上界。[主控固定的有限盒推导](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/9847eeec883abb91df9c788ab34459161e2be420/research/shear-shift-2026-12-04/math_tools/handoffs/2026-12-04/lag33-physics/README.md)

**可直接用于原周期空间与热圆的上端。** 在相同盒选确定系数 \(b_x\)，满足 \(\sum|b_x|^2=1\) 和 \(S=|\sum b_x|^2>0\)。写 \(g_b=\sum b_xU_xg\)，用实系数和自伴观测。记 \(w^b_{n,L}\) 为它的真空自配。空间零模正交投影与 \(P\) 对易，因此
\[
 W_n\le (V/S)\,w^b_{n,L}.
\]
若 \(b\) 是指标集上正的等权，\(S\) 就是其点数。一点付 \(V\)，一个固定物理宽度的子立方付盒与子立方体积之比。正性同时支付所有非零动量。对于普通同空间 \(N\) 层热圆，\(\widetilde w^b=\mathrm{Tr}(P^{N-n}g_bP^ng_b)/Z_N\)，\(p_N=Z_{2N}/Z_N^2\)。本征基中各项均非负，含真空端的项之和至少为 \(w^b_{n,L}\)。又 \(Z_{2N}\le Z_N\)，所以 \(Z_N\le1/p_N\)。由此
\[
 \boxed{\displaystyle W_n\le\frac{V}{S p_N}\,\widetilde w^b_{n,L,N}.}
\]
若 \(2n=N\) 且该词真空均值为零，两种真空端各付一份，右侧再除二。热迹取同一个扇区和同一空间盒；若原词可把态带出该扇区，须改读全迹。本式用普通全迹。以一个非零物理时间 \(\tau\) 取 \(n=\lfloor\tau/a\rfloor<N\)，直接控制 \(a\beta^2 (V/S)\widetilde w^b/p_N\) 足够。热圆纯度需要该盒自己的下端。

**若借用无限格输入。** 对单点，主控给 \(\beta^2 w_{n,\infty}\le 150C_2/\lfloor n/2\rfloor^4\)。由等时平移及 \(P^{n/2}\) 的 Cauchy 不等式，正等权块满足 \(\beta^2w^b_{n,\infty}\le S\,150C_2/\lfloor n/2\rfloor^4\)。令 \(\varepsilon_b=[w^b_{n,L}-w^b_{n,\infty}]_+\)。于是
\[
 a\beta^2 W_n\le
  \frac{150 C_2 a V}{\lfloor n/2\rfloor^4}
  +a\beta^2(V/S)\varepsilon_b .
\]
固定物理盒边 \(La\to P_0>0\)，第一项为 \(O_{P_0}(a^2)\)。单点的充分条件确为 \(\beta^2\varepsilon_1=o_{P_0}(a^2)\)；物理子立方使 \(V/S=O_{P_0}(1)\)，改付 \(a\beta^2\varepsilon_b\to0\)。块内全部正负空间相关必须共同计入。一点 \(O(a^2)\) 的一般代数反例取 \(a=1/k,L=k\) 偶数、唯一空间模式为零模、转移本征值 \(1-1/k\)，令 \(\|h\|^2=1/[\beta^2(1-(1-1/k)^2)]\)。每格都满足 \(\beta^2G=1\)，局部 \(\beta^2w_{k,L}\sim e^{-1}/(2k^2)\)，但 \(\beta^2 aW_k\to e^{-1}/2\)。这是正转移对照。固定物理盒先细化再扩盒可以逐盒使用上述消失；沿盒、格距同时变化须核两个右端同时消失，包括 \(V/S\) 的增长。当前两盒固定同一裸耦合，只提供有限数据。
