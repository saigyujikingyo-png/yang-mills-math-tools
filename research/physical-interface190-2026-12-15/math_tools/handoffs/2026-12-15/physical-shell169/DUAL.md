# 真号上的反向估计

2026-12-17。式号 SH。沿用 [第 168 轮的原格、同史、两片号和式 (29)](../physical-stride168/INPUT.md)。先给只依赖有限格的定理，再把它用于 [ST1–4](../physical-stride168/WINDOW.md) 的正窗。全篇没有把一份原场的更新换成随时补抽另一份。第二份从头到尾是同一只圆的真实独立副本。

## 1　一个单份四维标量代价

正边四元数单位球，速度 \(v_e U_e\)，每面半迹一次。以下 \(S=\sum_p(1-\operatorname{Re}P_p)\)，\(\rho\propto e^{-\beta S}\)。\(8\mid L,\ V=L^4\)。取 \(\beta\ge1\)，格边数 \(L\) 大于一个绝对常数。\(i=(e,\alpha)\) 标记一根正边的一个右不变正交方向，\(x(i)\) 为边起点。置
\[
 D_i=\beta^{-1/2}\partial_i,\qquad g_i=D_i(\beta S),\qquad
 D_i^*=-D_i+g_i,\qquad \delta W=\sum_i D_i^*W_i,\qquad H_0=\delta D .
\]
一形式 \(W\) 可带任意有限实列，逐列作运算，二范含原律与全部自由指标。记
\[
 N_d(W)=\sum_{\ell=0}^d\sum_{i,j_1,\ldots,j_\ell}
                \|D_{j_1}\cdots D_{j_\ell} W_i\|^2,\quad
 a_x=\sum_{x(i)=x}g_i W_i,\quad t_x=\sum_{x(i)=x}D_i W_i,\quad
 a_x^\circ=a_x-E_\rho a_x .                                      \tag{SH1}
\]
\(t^\circ\) 同样中心化。\(t_x\) 只读每根的**同边对角迹**。当 \(W=\sqrt m\,D f\) 时它是 \(\sqrt m/\beta\) 乘以该点四根出边的无权球 Laplace 之和，采用二阶导数之和的符号。李标架的同方向联络为零。

取正格 Laplace \(\Delta_{\rm lat}=\nabla_{\rm lat}^*\nabla_{\rm lat}\)，\((\nabla_{\rm lat}u)_{x,\nu}=u_x-u_{x+\hat\nu}\)，动量 \(k=2\pi n/L\) 使用主区间，\(\omega_k=4\sum_\nu\sin^2(k_\nu/2)\)。单位 Fourier 变换含 \(V^{-1/2}\)。对 \(m\ge1\) 定义
\[
 \begin{split}
 {\cal C}_m(q)&=E_\rho\sum_k\frac{|\widehat q(k)|^2}{\omega_k+1/m}\\
 &=\min_{q=\nabla_{\rm lat}^*F+r}\{\|F\|^2+m\|r\|^2\}.
 \end{split}                                                       \tag{SH2}
\]
空间求和不除 \(V\)。零动量也在内，先对原律逐点去均值并没有删去每个场的零动量。所有列可以同用一张标量 Green 表。

令 \(T=K_{\diamond,C}\)，其中 \(C\) 是 [SC2](../physical-scales159/README.md) 的任意一整色，角向串和中央逐对保和投影完全按 (29)。写 \(U,U'\) 为两份原场，
\(J h=h(U)-h(U')\)，\(D_m(v)=\langle v,(I-T^m)v\rangle\)。以下 \(h\) 可取任意只读所有空间边的有限 \(L^2\) 列。存在绝对有限整数 \(d\) 和常数 \(c>0\)，任意光滑 \(W\)、任意整数 \(m\ge1\) 满足
\[
 \boxed{\quad
 D_m(Jh)\ \ge\
 \frac{c m|\langle h,\delta W\rangle|^2}
 {m\|\delta W\|^2+ N_d(W)+{\cal C}_m(a^\circ)} .
 \quad}                                                            \tag{SH3}
\]
分母为零时取零。若 \(1\le m\le V\)，可把 \(a^\circ\) 换成 \(t^\circ\)，只改变绝对常数。\(d\) 在证明中只须选定一次。应用于低谱精确梯度时，整个 \(N_d\) 由零阶平方支付。

真号取 \(h=e_A\)，\(p_j=\Pr(A=j)\in[3/(4M),5/(4M)]\)，\(M\ge2\)。由 (29) 的有符号读数，有
\[
 \boxed{\quad
 c D_m(Jh)\ \le\ 1-\Gamma_m\ \le\
 C\,\langle h,(1-e^{-mH_0})h\rangle .
 \quad}                                                            \tag{SH4}
\]
上界用 [OD51–52](../physical-order166/README.md) 的 \(\beta\) 门槛。**下界没有同号起点的 \(O(1/X)\) 扣款。** \(D_m\) 严格扣掉 \(P=\mathbf1_{\{1\}}(T)\) 的全部方向，无需先辨认它们。原始单圆角向 \(K\) 至少守恒 \(S\)，\(K\otimes K\) 分别守恒 \(S,S'\)，插入整色后仍守恒 \(S+S'\)。本稿未以反对称性断言在所有壳上 \(P=0\)。

## 2　把整轮换为亏投影之和

令 \(G\) 为两份所有单边角向亏投影 \(I-Q_e\) 之和，再加全部 \(e\in C\) 的 \(I-P_{\diamond,e}\)，每个一次。记 \(B=K\otimes K,\ R=P_{\diamond,C}B\)。\(R^*R=T,\ 0\le B\le I\)。有绝对双侧比较
\[
 \begin{split}
 D_m(v)&\asymp \langle v,mG(I+mG)^{-1}v\rangle\\
       &=\inf_u \{\|v-u\|^2+m\langle u,G u\rangle\}.
 \end{split}                                                       \tag{SH5}
\]
证法是 [OD53–54](../physical-order166/README.md) 的有限度数论证。把 \(R\) 展为单投影串，一轮中每个至多出现两次。单投影的不对易邻居数有绝对上界，因为两组活动边若不相交且无同副本共面，给外部后独立，两个更新的其余条件都不读对方。给任一单投影，其最后一次刚施加后对应亏范数为零。后续对易步不增该范数，其余步至多增加该步的差范数。平方、用 Cauchy、再求和，得
\[
 \langle Rv,G Rv\rangle\le C(\|v\|^2-\|Rv\|^2),\qquad
 \|v-Rv\|^2\le2(\|v\|^2-\|Rv\|^2).
\]
后式在 \(B\) 处断开，使用 \((I-B)^2\le I-B^2\)。在 \(m=1\) 的下确界用 \(Rv\)，得 \(G/(1+G)\preceq C(I-T)\)。反向 \(I-T\preceq C G\) 由 [SC17](../physical-scales159/README.md)。用逆序得到 \(x\mapsto mx/(1+mx)\) 保序，再用 \(m\ge1\) 时 \(m x/(1+(m+1)x)\ge \tfrac12 m x/(1+mx)\) 及 \(1-(1-y)^m\asymp my/(1+my)\) 即得 SH5。这里所有比较都允许连续谱与固定根。

核对 SH4。对一对报告 \(i,j\)，令 \(b^0(i,j)\) 为无序对坐标中的 \(e_i\wedge e_j\)，即按原序为正、换序为负、同号为零。平稳首末两次的差记为 \(\Delta\)。则
\[
 1-\Gamma_m=\frac{1}{4\binom M2}E\sum_{j<k}
                          \frac{|\Delta b^0_{jk}|^2}{p_jp_k}
             \asymp E|\Delta b^0|^2 .                              \tag{SH6}
\]
\(\Delta b^0=0\) 时首末两对完全相同，或两端都在对角线上，两情形皆有 \(\Delta Jh=0\)。其余情况下 \(|\Delta Jh|^2\le8|\Delta b^0|^2\)。这证下界。反向 \(|\Delta b^0|^2\) 至多为四倍至少一份换号的指示。用 [D2](../physical-dirac168/REPLICA.md) 的 \(I-T\preceq10(G_{\rm hb}\otimes I+I\otimes G_{\rm hb})\)，同上作预解式比较，再用 OD52 的连续钟版即得上界。无需把 \(T^m\) 当两个独立单圆的积。

## 3　跨副本的一阶场如何用允许的投影支付

下文 \(i,j\) 也可包含副本号，\(g_i=D_i[\beta(S+S')]\)。记
\[
 X_{ij}=g_jD_i-g_iD_j,\qquad X_{ji}=-X_{ij}.
\]
若 \(i,j\) 同根同副本，或为 \(C\) 内跨副本同名边的两个方向，称相应 \(X\) 为基本场。它杀死相应投影的像，因为它不改条件标量，也不动其余边。对 \(L^2\) 像可用外部及标量的光滑函数逼近，再在分布意义下取导。故对任意光滑系数 \(u\)，\(X^*u\) 在对应亏投影像内。

**跨副本延长。** 设 \(i\) 在第一份，\(j\) 在第二份，\(k,l\) 在第一份一根与 \(i\) 共面的别根上。直接算得
\[
 [X_{ij},X_{kl}]= (D_i g_l) X_{kj}-(D_i g_k)X_{lj}.                 \tag{SH7}
\]
只有两个不同的第一份边参与，混合导数对称，第二份不读第一份。令 \(i\) 遍历其三个方向，\(k,l\) 遍历新边的方向。设 \(B_{il}=D_i g_l\)，这些括号的系数向量为 \(B_{il}e_k-B_{ik}e_l\)。其 Gram 和为
\[
                 \operatorname{tr}(B^\top B) I-B^\top B\succeq I.
                                                                         \tag{SH8}
\]
的确，唯一共面项为两根四元数之间带正交矩阵的双线性型，混合块是两张三维切超平面在 \(\mathbb R^4\) 的配对，至少两个奇异值为一，余者至多一。SH8 的逆和任意固定阶缩放导数都有绝对上端。即使面半迹为零，仍可取光滑左逆。

从一根 \(C\) 的同名对开始，沿共面图逐根延长，两份可各自推进。因此**任意两份不同副本的方向**，只要相隔固定格距，就可把 \(X_{ij}\) 写成基本场有限乘积的光滑系数线性组合。这里的乘积是微分算子复合，每项至少一个场，系数在最左端。对 \(fX\) 取下一次括号时按 \([fX,Y]=f[X,Y]-(Yf)X\) 处理，新增系数可含局部 \(g\) 的有限次乘积。准确说，除这些力因子外其余系数及固定阶缩放导数一致有界。字长至多 \(C(1+r)\)，支撑在半径 \(C(1+r)\) 内，\(r\) 是两端格距。因起点任一入射面有一根 \(C\)，沿横向走一步可用一张共面，沿本轴走一步可先借另一轴再换回。

**同副本的非邻接方向。** 令 \(i,j\) 是第二份不同、不共面的两根方向。第一份取共面两根的方向 \(u,v\)。则
\[
 [X_{ui},X_{vj}]=(D_u g_v) X_{ij}.                               \tag{SH9}
\]
此式采用 \([A,B]=AB-BA\)。直接读 \(D_i,D_j\) 的系数分别为 \(g_j D_v g_u,\ -g_i D_u g_v\)。将 \(u,v\) 的全部方向乘以对应混合块再求和，分母为 \(\sum_{u,v}|D_u g_v|^2\ge2\)。于是 SH7–8 同样给这种 \(X_{ij}\) 的有限复合表示，无需逐场除以某根力。后续只在同根或互不共面的时间边上使用同份表示。

**符号复查。** SH7 左边在 \(D_k,D_l\) 两项分别为 \(g_jD_i g_l,-g_jD_i g_k\)，在 \(D_j\) 项为 \(g_lD_k g_i-g_kD_l g_i\)。SH9 中若 \(i,j\) 共面，会多出另一项，不能照用。这两处都不交换同一根上的两个方向导数。

## 4　只在时间边上补偿能量

选足够大的**固定**整数 \(b\)，取 \(L>16b+32\)。对点 \(x\)，取起点为
\[
     4\lfloor x/4\rfloor+4z\pmod L,\qquad z\in\{0,\ldots,b-1\}^4
\]
的 \(b^4\) 根正时间边，三方向全取，记指标集 \(I_x\)。不同点所用时间边只会重合或互不共面。令
\[
 u_x^2=\sum_{i\in I_x}g_i^2,\quad
 r^x_i={\bf1}_{i\in I_x}g_i/u_x^2,\quad
 R_x=\sum_i r^x_i D_i,\quad d_x=R_x^*1 .
                                                                  \tag{SH10}
\]
于是 \(\sum_i r^x_i g_i=1\) 几乎处处。\(R_x\) 单独不是允许的运动，它仅在下文两两相减时出现。

**倒数可积性。** 每根所选时间边各取沿第一空间轴正移一格的平行对边作私边。它们互不共面，不是所选边，一根私边仅进入一根所选边的六钉。固定除私边外的全部场。各私边 \(y\) 条件独立，在单位三球上有密度正比于 \(\exp(v\cdot y),\ |v|\le6\beta\)。所选时间边的三分量力为 \(\sqrt\beta(a+P y)\)，\(P\) 有三条正交单位行，因该面只给一个正交双线性项。在行空间中选一根垂直于 \(v\) 的单位向量。沿它投影的密度在乘 \(\sqrt\beta\) 后有绝对上端。为核对，未缩放投影 \(s\) 的密度正比于
\[
  \sqrt{1-s^2}\,
  \frac{\sinh(|v|\sqrt{1-s^2})}{|v|\sqrt{1-s^2}}.
\]
最大在零，归一分母至少 \(c e^{|v|}(1+|v|)^{-3/2}\)，由向 \(v\) 的球帽积分得到。故未缩放密度至多 \(C\sqrt{1+|v|}\)。用一维小区间即得
\[
       \Pr(u_x<\varepsilon)\le \min(1,(C\varepsilon)^{b^4}),
       \qquad E u_x^{-p}\le C_{b,p}\quad(0<p<b^4).               \tag{SH11}
\]
无需假设任一给定六钉长度远离零。

**局部算子费用。** \(D_j g_i\) 及其任意固定阶缩放导数有一致上界，由原面有限度数给出。单步分部得
\[
 \|g_i H\|^2
   =E[(D_i g_i)|H|^2]+2E[g_i\langle H,D_iH\rangle]
   \le C(\|H\|^2+\|D_iH\|^2).                                     \tag{SH12}
\]
最后一步吸收一半左边。逐个去掉力因子，即可控制任意固定次数的局部乘积乘 \(H\) 的二范，只用同一固定邻域内有限阶 \(H\) 导数。取 \(H=1\) 也得力的任意固定阶矩上端。

对 SH7–9 在半径 \(O(b)\) 的应用，取其字长上端 \(d_0\le C_0(1+b)\)。令 \(b^4>32(d_0+2)\)。字中把导数全移到系数上，只会有 \(d_0\) 阶以内的缩放导数。将 \(r^x_i\) 先正则化为 \(g_i/(u_x^2+\eta^2)\)（在 \(I_x\) 内），其 \(\ell\) 阶导数受 \(C_\ell(1+u_x^{-1-\ell})\) 控制，因力的正阶缩放导数有界。最多两份 \(r\) 同乘时，用 SH11、12 及 Hölder 可在二范中去正则化。有关一阶场及其作用在 1 上的伴随也收敛。特别地
\[
 \|d_x\|\le C,\qquad E[d_x\mid\text{全部空间边}]=0,\qquad
 \left\| \sum_x c_x d_x\right\|^2\le C\sum_x |c_x|^2               \tag{SH13}
\]
对任意确定系数成立。第二式用 \(R_x\) 只动时间边。若 \(x,y\) 超过固定格距，\(R_x\) 不微分 \(d_y\) 的任何自变量，故 \(E d_x d_y=0\)。这给末式，不要求原律在远处独立。

以下具体说明由基本场到亏投影的估价。对某一局部场 \(Y\) 写成
\[
                         Y=\sum_\ell c_\ell X_{\ell,1}\cdots X_{\ell,j_\ell}
\]
的微分算子形式。每项的尾字 \(X_{\ell,j_\ell}\) 为基本场。将伴随作用到 1，所得项在相应亏投影像内。项的二范由上述局部力乘子及系数的至多 \(d_0\) 阶导数支付。若在各 \(x\) 上相加，按最后一个基本场所属投影作 Cauchy，每个投影只在固定格距内、固定有限个字中出现。因此
\[
        |\langle v,\sum_x Y_x^*1\rangle|
        \le C\,\langle v,Gv\rangle^{1/2}
                  \left(\sum_{x,\ell}\|(c_\ell X_{\ell,1}
                            \cdots X_{\ell,j_\ell})^*1\|^2\right)^{1/2}.
                                                                  \tag{SH14}
\]
右端未多付 \(V\)。先对正则化系数使用此式，后取极限即可。文中所谓局部，是对**微分及显式乘子的支撑**而言，允许 \(W,F\) 自身读取整场。

## 5　真标签的对偶试验

把副本位置标在场的上标。对 \(i\) 来自第一份、\(j\) 来自第二份，用前式记号写 \(X_{ij}^{12}\)。有
\[
 \begin{aligned}
 Y_x&=\sum_{x(i)=x,j\in I_x} W_i(U)r_j^x(U') X_{ij}^{12}
       =\sum_{x(i)=x}W_i(U)D_i^1-a_x(U) R_x^2,\\
 \sum_x Y_x^*1&=(\delta W)(U)-\sum_x a_x(U)d_x(U').
 \end{aligned}                                                     \tag{SH15}
\]
在 SH14 中用 SH7–8，第二份上 \(r\) 的积分按 SH11–12，第一份上用 SH12 吸收显式力因子，得到
\[
 |\langle v,\sum_x Y_x^*1\rangle|\le C\langle v,Gv\rangle^{1/2}
                                          N_d(W)^{1/2}.           \tag{SH16}
\]
这里 \(d\) 取足以支付 \(d_0\) 阶系数微分和所有有限力次数的固定整数。它在下文还可增大一次。第一份上没有任何小力的倒数，这一点使 SH16 不需 \(W\) 的高阶概率矩。

在 SH15 减去交换副本的式子。确定的 \(\mu_x=E a_x\) 给出的 \(\mu_x(d_x(U')-d_x(U))\)，由
\[
 R_x^2-R_x^1=\sum_{i,j\in I_x}r_i^x(U')r_j^x(U) X_{ij}^{21}
\]
作同一估计，\(\sum_x|\mu_x|^2\le C N_1(W)\)。于是只剩 \(a^\circ\) 的反对称项。写
\[
    a^\circ=\nabla_{\rm lat}^*F+r,\qquad
    F=\nabla_{\rm lat}(\Delta_{\rm lat}+1/m)^{-1}a^\circ,\qquad
    r=m^{-1}(\Delta_{\rm lat}+1/m)^{-1}a^\circ .
\]
这就是 SH2 的极小解。有
\[
 \sum_x a_x^\circ(U)d_x(U')
 =\sum_{x,\nu} F_{x,\nu}(U)(d_x-d_{x+\hat\nu})(U')
                    +\sum_x r_x(U)d_x(U').                        \tag{SH17}
\]
\(R_x-R_y=\sum_{i\in I_x,j\in I_y} r_i^x r_j^y X_{ij}\) 同样精确。重合根用基本场，异根用 SH9。因此 SH17 首项是 \(\sum_{x,\nu}(F_{x,\nu}(U)(R_x^2-R_{x+\hat\nu}^2))^*1\)。将它与 \(v\) 配对时，有上界
\[
 C \langle v,Gv\rangle^{1/2}\big(\|F\|+N_d(W)^{1/2}\big).            \tag{SH18}
\]
这里要核对 SH9 中的第一份微分会碰到 \(F\)，不能只估 \(\|F\|\)。对 SH14 展开后各项，第二份的系数由 SH11–12，第一份的显式力用 SH12 消去。除 \(\|F\|\) 外只须估
\[
 \sum_{x,\nu}\sum_{j_1,\ldots,j_s\ {\rm 近}\ x}
        \|D_{j_1}\cdots D_{j_s} F_{x,\nu}\|^2,\qquad s\ge1
\]
有限多阶，近指固定格距。每行空间卷积核的平方和至多
\[
       \frac1V\sum_{k\ne0}\frac{\omega_k}{(\omega_k+1/m)^2}\le C .
\]
在四维这是按整数环带求和，半径 \(n\) 有 \(O(n^3)\) 点，\(\omega_k\gtrsim n^2/L^2\)。先按卷积变量 Cauchy，再用 \(j_1\) 只能邻接固定个 \(x\)，上式至多 \(C\sum_y\|D^s a_y\|^2\le C N_{s+1}(W)\)，末步用 SH12。这个论证对 \(s=0\) 无效，故保留 SH18 中的 \(\|F\|\)。

SH17 最后一项由 SH13 及两份独立有二范 \(\le C\|r\|\)，且与 \(Jh\) 精确正交，因为 \(h\) 只读空间边。交换后的末项也一样。合并 SH15–18，任意 \(v\) 满足
\[
 2|\langle h,\delta W\rangle|
 \le C(\|\delta W\|+\|r\|)\|Jh-v\|
   + C\big(N_d(W)^{1/2}+\|F\|\big)\langle v,Gv\rangle^{1/2}.         \tag{SH19}
\]
这里 \(E\delta W=0\)。以 SH5 的系数作 Cauchy 后取下确界，即证 SH3。全过程没有将逐点括号张成当成全壳的谱隙。

**只剩对角迹。** \(a_x=t_x+b_x\)，其中 \(b_x=\sum_{x(i)=x} D_i^* W_i\)。对任意确定相位 \(|\phi_x|\le1\)，
\[
                 \left\|\sum_x \phi_x b_x\right\|^2\le C N_1(W).
\]
这就是 [OD7–8](../physical-order166/README.md) 的一次散度估计，作用于 \((\phi_{x(i)}W_i)_i\)。也可把一次 \(D_i\) 移过 \(D_j^*\)，交叉项用一阶平方，异边的加权 Hessian 为有界度数，同边标架交换留有界结构常数和 SH12。右架微分与协变微分的固定阶总范数等价，因为每次联络仅在原张量已有的同边槽上增加固定个分量。故
\[
             {\cal C}_m(b)\le C(1+m/V)N_1(W).                      \tag{SH20}
\]
\(E b_x=0\)，用平方三角两向交换 \(a^\circ,t^\circ\) 即可。这一步同时说明只用上界 \({\cal C}_m(a)\) 而不中心化，会额外计入可由两份直接互相消去的一项。

## 6　原窗、原标签与可复算阈值

现取[原历史](../../2026-12-12/physical-rg83/INPUT.md)及[普通 S1](../physical-spectra116/RECORDS.md) 无界子列。\(X=K_n(1)^2/K_n(2)\) 在空间 \(u_n(4,8,32)\) 上用完整 Gauss 表读取。两副本均为四边 \(La_{\rm lat}=16u_n\) 的普通真圆。保留相、全部电通量和重数、整数步及同一四体积减法。先定有限物理前缀、布局和精度，再在充分晚的参考外盒沿原提取加细，扩参考盒，最后增长物理层。特别 \(Z=XL^2\) 满足 \(Z/V\to0\)。

固定 \(0<\alpha<\gamma<\infty\)。置
\[
   P_0=\mathbf1_{[\alpha,\gamma]}(Z H_0)\Pi_{\mathscr G},\quad
   h=e_A,\quad f=P_0 h,\quad W=\sqrt Z\,D f,\quad B=\|W\|^2.
\]
这是 [输入 (55)–(57)](../physical-stride168/INPUT.md) 的同一未截精确梯度，每列乘 \(\sqrt{p_j}\)。\(\Pi_{\mathscr G}\) 平均原点规与全格平移，和 \(H_0\) 对易。故
\[
 \sqrt Z\langle h,\delta W\rangle=B,\qquad
 Z\|\delta W\|^2\le\gamma B,\qquad N_d(W)\le C_d B.                 \tag{SH21}
\]
末式直接用交织和 [OD9](../physical-order166/README.md) 在 \(H_1\le1\) 的有限阶光滑上端。该引理对每个事先固定的阶数成立。SH3–4、20 给任意整数 \(m\ge1\)
\[
 \boxed{\quad
 1-\Gamma_m\ \ge\
 \frac{c_\gamma B^2}
 {\left(1+Z/m+Z/V\right)B+(Z/m){\cal C}_m(t^\circ)} .
 \quad}                                                            \tag{SH22}
\]
若只在固定倍 \(Z\) 的时间使用，分母等价于 \(B+{\cal C}_Z(t^\circ)\)。\(B\) 与 (60) 的截断质量不同，这里根本不乘 \(\chi\)。若 \(p_*=\langle h,(1-e^{-ZH_0})h\rangle\ge\varepsilon>0\)，由 ST1–3 选择固定的 \(\alpha,\gamma\)，则 \(B\) 有正下端且有常数上端。因此只须查下列**单份对角迹**。
\[
 \boxed{\quad Z\,E|\widehat {t^\circ}(0)|^2+
       \sum_{k\ne0}\omega_k^{-1} E|\widehat {t^\circ}(k)|^2
          =O(1)
 \quad\Longrightarrow\quad
 \liminf(1-\Gamma_{\lfloor s Z\rfloor})>0\quad(0<s<\infty).\quad}   \tag{SH23}
\]
该蕴含以所选窗 \(B\) 有正下端为前提。对 \(k\ne0\)，\(Z\omega_k\gtrsim X\)。除了这张真律上的单份矩阵，无须估双份被删空间的谱、热容或投影后的远程记忆。若 \(p_*\to0\)，则由 SH4 及谱比较 \(1-\Gamma_{\lfloor s Z\rfloor}\to0\)。所以不能不分两支就给定时正混合。

还可换成更长的**辅助**时间。对所有 \(m\ge ZL^2\)，SH22 给
\[
        1-\Gamma_m\ge
        \frac{c_\gamma B^2}{(1+Z/V)B+ Z E|\widehat {t^\circ}(0)|^2}.
                                                                    \tag{SH24}
\]
因为非零频权至多 \(C L^2\)，而 \(\|t\|^2\le C N_1(W)\)。这样只剩一个中心化的全格无权 Laplace 和。同样可以把 SH22 的 \(t^\circ\) 换回 \(a^\circ\)。若不用额外上端，SH22 在 \(m\asymp Z\) 也有 \(c_\gamma B/(1+Z)\) 下界。这个最粗的量级可能很小。

**在原号系数空间上使用。** 令 \({\mathsf A}z=\sum_j z_j{\bf1}_{A=j}/\sqrt{p_j}\)，将 SH21 的 \(h\) 换为 \(\mathsf A z\)，记相应 \(B(z),t_z\)。同证
\[
 D_m(J\mathsf A z)\ \ge\
 \frac{c_{\gamma,s} B(z)^2}{ B(z)+{\cal C}_Z(t_z^\circ)}
                 \qquad(m=\lfloor s Z\rfloor).                     \tag{SH25}
\]
由 SH6 的逐端点估计，\(M^{-1}\sum_j D_m(J\mathsf A e_j)\le C(1-\Gamma_m)\)。若 \(p_*\) 有正下端，ST1–4 给同批 \(\Omega(X)\) 维系数空间 \(U\)，在其上 \(c|z|^2\le B(z)\le\gamma |z|^2\)，且可同时保留 (56) 与截断质量。若反而 \(1-\Gamma_m=o(1)\)，对 \(D_m(J\mathsf A\cdot)\) 以其归一化迹的平方根加 \(1/X\) 为阈值，至多删 \(o(X)\) 维。余下 \(U'\subset U\) 上
\[
                \inf_{z\in U',\,|z|=1}{\cal C}_Z(t_z^\circ)
                                    \longrightarrow\infty.         \tag{SH26}
\]
故检查 SH23 不必对所有列求平均。只要在 \(U\) 上压缩那张正矩阵，某个固定上端以内仍有正比例的根，就足够推出正损失。使用 SH24 时把 SH26 对应换成零动量一项。

若平均有正损失，原反对称号表 \((b_{jk})_{j<k}\) 正交归一，\(I-T^m\) 为正收缩。按迹，不仅有 \(\Omega(X^2)\) 个真号对各有正损失，压缩后也有 \(\Omega(X^2)\) 维共同系数空间有一致正下端。在同一空间上，取足够小的固定 \(\eta>0\)，\(1-T\ge\eta/m\) 的谱投影有一致正的平方重叠。这是用 \(1-\lambda^m\le m(1-\lambda)\) 在补窗估计得到的。未将该项解释为 \(\Gamma_m\to0\)，或解释为 \(o(Z)\) 以内的正损失。后一项与 [D3](../physical-dirac168/REPLICA.md) 冲突，SH23 与 D3 本身相容。

## 7　非零动量费用还可只查双低频

对 SH25 每个 \(z\) 的未截梯度，另有
\[
 \boxed{\quad
 L^2\|H_0^{1/2}\widehat t_z(0)\|^2+
       \sum_{k\ne0}\omega_k^{-1}\|H_0^{1/2}\widehat t_z(k)\|^2
                 \le C_\gamma B(z).
 \quad}                                                            \tag{SH27}
\]
这里 \(H_0\) 以原律作用在每个动量的**标量随机函数**上。空间与场的两个低频不能混同。固定 \(0<\tau<1\)，在非零动量和中仅留
\[
       0<\omega_k\le\tau,\qquad
             \mathbf1_{(0,\tau]}(H_0)\widehat {t_z^\circ}(k).
\]
对 SH23 左边至多损失 \(C_\gamma B(z)/\tau\)，因为 \(\|t_z\|^2\le C B(z)\)，SH27 处理其余的场高谱。故 SH26 要么付零动量，要么必须在任意固定小的**空间低动量及场低谱交集**上支付。零动量前系数为 \(Z\)，只用 SH27 不能无损删掉它的场高谱，粗损失为 \(C_\gamma X B(z)/\tau\)。

**距离矩的升阶。** 以下固定 \(z\)，用 \({\cal D}=\beta^{-1/2}\nabla\) 表示协变微分。记 \(\ell_{ij}=1+\operatorname{dist}_2(x(i),x(j))\)。[WF24](../physical-forms162/README.md) 用于精确梯度 \(W\) 与谱宽 \(\gamma/Z\)，合并 OD9，给
\[
           \sum_{i,j}\ell_{ij}^2\|({\cal D}_jW)_i\|^2\le C_\gamma B(z).
\]
同样有
\[
      \sum_{i,j,l}\ell_{ij}^2
                   \|({\cal D}^2 W)_{i;j,l}\|^2\le C_\gamma B(z).  \tag{SH28}
\]
为核对，写 \(H_1={\cal D}^*{\cal D}+\nabla^2 S+2/\beta\)，令 \(U={\cal D}W\)，在 \({\cal D}H_1W\) 中交换粗 Laplace 与一次微分。主项为 \({\cal D}^*{\cal D}U\)。零阶作用于 \(U\) 的两项分别由 \(\nabla^2 S\) 作用在输出槽或导数槽，曲率收缩按 \(O(1/\beta)\) 同边项计。另有 \(({\cal D}\nabla^2 S)W\) 和漂移交换所余的同边曲率乘 \(\beta^{-1/2}dS\) 与 \(W\)。这是 [OD8、10 后的一次交换](../physical-order166/README.md)，在正规架中由交换两次协变导数得到，积三球曲率平行。所有作用于 \(U\) 的块只移动一个槽至本边或共面边，权 \(\ell_{ij}\) 前后之比有界，故其加权二范为 \(O_\gamma(\sqrt{B(z)})\)。作用于 \(W\) 的余项只在 \(i,j\) 相邻时出现，单行列均有限度，且 \(|d_eS|\le6\)，同样成立。左边 \(\|\ell{\cal D}H_1W\|\le CL\|H_1W\|\le C L\gamma\sqrt{B(z)}/Z\) 用 OD9。与 \(\ell^2 U\) 配对，权不随配置变且每个三球方向整块取同一权，故主项恰为 SH28 左边。交换两个导数次序只添同边曲率项。这样在 \(t_x\) 的同边迹上再取任一 \(D_j\)，得到
\[
 \sum_{x,j}(1+\operatorname{dist}_2(x,x(j)))^2\|D_j t_x\|^2
                         \le C_\gamma B(z).                        \tag{SH29}
\]

**四维空间求和。** 对任意锚点 \(y\) 和 Hilbert 值 \(v_x\)，有
\[
 L^2|\widehat v(0)|^2+\sum_{k\ne0}\omega_k^{-1}|\widehat v(k)|^2
       \le C\sum_x (1+\operatorname{dist}_2(x,y))^2 |v_x|^2 .
\]
证明是把距离加一按 \(2^n\) 分带，将 \(\max(\sqrt{\omega_k},L^{-1})\) 按 \(2^{-j}\) 分带，末端含零。空间带至多 \(C2^{4n}\) 点，频带至多 \(CV 2^{-4j}\) 点。由 Fourier 酉性及逐项绝对值这两种上端，第 \(n\) 空间带到第 \(j\) 频带的二范乘 \(2^j\) 后至多
\(C\min(2^j,2^{2n-j})\|v_n\|=C2^{-|n-j|}2^n\|v_n\|\)。
用可和卷积再平方求和即得。对每个 \(D_j t\) 取锚点 \(x(j)\) 并求和，用 SH29 证 SH27。

以上没有证明 SH23 的同史上端。即使 SH27 已有，也还允许对角迹和真实零动量或很低的场谱重叠。第 168 轮的小能壳反例不影响 SH3，因为分母付了试探场的导数和守恒补偿费用。

## 12　不用先知道正窗的真号时间

SH3 还给极慢支一项可以直接检查的判据。仍用 \(h=e_A\)，以平稳单份的同号事件测
\[
  p(m)=\langle h,(1-e^{-mH_0})h\rangle,\qquad
  m_A=\min\{m\in\mathbb N_{\ge1}:p(m)\ge1/4\}.
\]
固定格上 \(H_0\) 的常数核是一维，故 \(p(\infty)=1-\sum p_j^2>1/4\) 对充分多号成立。由 ST1，\(p(m)\le C/X+Cm/Z\)，所以 \(m_A\ge c Z\)。若 \(p_*\to0\)，对任何固定倍数 \(p(s Z)\to0\)，故 \(m_A/Z\to\infty\)。反过来，只有 \(p_*\) 正下端未必保证 \(m_A=O(Z)\)，因为该下端可能比 \(1/4\) 小。

对任意整数 \(m\ge1\) 取
\[
       f_m=e^{-H_0}(I+mH_0)^{-1}h,\qquad W_m=\sqrt m\,D f_m,\qquad
       Q_m=\sqrt m\,\langle h,\delta W_m\rangle .
\]
此时只需单份 \(H_0\) 的真实条件报告。给起场，先运行一单位，再运行独立指数时长、均值 \(m\) 的扩散，末号的条件均值正是 \(f_m\)。令 \(a_{m,x}\) 为 SH1 代 \(W_m\)。它是 \(f_m\) 沿该起点四边的无缩放负作用梯度方向导数乘 \(-\sqrt m\)，其余边固定。这个微分试探并非扫描的一步。

谱变量 \(y=m\lambda\) 上有 \((1-e^{-y})/2\le y/(1+y)\le 1-e^{-y}\)。故
\[
 \tfrac12[p(m)-p(1)]\le Q_m\le p(m),\qquad
 m\|\delta W_m\|^2+N_d(W_m)\le C_d Q_m.                              \tag{SH37}
\]
第二式对第一项直接平方乘子。对 \(W_m\) 留半个单位热时作 OD9，另半个单位热时下的平方为 \(\int y(1+y)^{-2} e^{-\lambda} d\mu_h\le Q_m\)。于是
\[
 \boxed{\quad
 c\,\frac{Q_m^2}{Q_m+{\cal C}_m(a_m^\circ)}
         \le 1-\Gamma_m\le C p(m),\qquad
 1-\Gamma_{m_A}\ge \frac{c'}{1+{\cal C}_{m_A}(a_{m_A}^\circ)} .
 \quad}                                                            \tag{SH38}
\]
因 \(p(1)=O(1/X)\)，末式在无界支充分晚时有效。它允许 \(m_A\) 比 \(V\) 还大，此时保留原力配对 \(a^\circ\)。没有反过来假设 \(m_A\) 的物理层一致上端。若 \(m\le V\) 则可照 SH20 换为对角迹。若在一个时段 \(X p(m)\to\infty\) 且 \({\cal C}_m(a_m^\circ)\le C_0 p(m)\)，该时段的两种真实损失即在常数倍内一致。反向若 \(1-\Gamma_m=o(p(m))\)，则在上述强度条件 \(X p(m)\to\infty\) 下，\({\cal C}_m(a_m^\circ)/p(m)\) 必趋于无穷。未将单步角向更新等同于这个单份热传播。

## 14　实空间只须两点正协方差

有一个比逐动量查表更短的充分条件。对 \(q=a^\circ\) 或 \(t^\circ\) 定义
\[
 c(r)=\sum_x E_\rho\langle q_x,q_{x+r}\rangle,\qquad
 c_+(r)=\max(c(r),0).
\]
这是所有原号分量先内积，再求所有起点的和。没有额外的 \(1/V\)。固定 \(1\le p<2\)，有
\[
 \boxed{\qquad {\cal C}_m(q)\ \le\
      C_p(1+m/V^{1/p})\,\|c_+\|_{\ell^p(\mathbb T_L^4)} .\qquad}     \tag{SH39}
\]
的确，\((\Delta_{\rm lat}+1/m)^{-1}\) 的卷积核逐点非负，由将邻接矩阵除以 \(8+1/m\) 后的几何级数可见。于是 SH2 按卷积核求和可先舍负协方差。下述直接求和证明不需 Fourier 插值定理。令 \(P_t(r)\) 为 \(e^{-t\Delta_{\rm lat}}\) 的概率核。Fourier 表给
\[
  \|P_t\|_\infty\le V^{-1}\sum_k e^{-t\omega_k}
                \le C[(1+t)^{-2}+1/V].
\]
第二步在四轴各用 \(\omega\) 的二次下端及高斯和的积分比较。因 \(\sum_r P_t(r)=1\)，有 \(\|P_t\|_{p'}\le\|P_t\|_\infty^{1/p}\)，其中 \(1/p+1/p'=1\)。乘 \(e^{-t/m}\) 积分即得 SH39，要求的正是 \(2/p>1\)。

特别是 \(m\asymp Z=XL^2\) 时，沿原限序 \(m/V^{1/p}\to0\)。若同一真实条件报告 \(f_m\) 的四边力方向导数满足
\[
           c_+(r)\le C(1+\operatorname{dist}_2(r,0))^{-2-\eta}
                       \qquad(\eta>0\text{ 固定}),                \tag{SH40}
\]
取 \(1\le p<2,\ p(2+\eta)>4\)，SH38 即在 \(p_*\) 正下端支给 \(1-\Gamma_m\) 固定正下端。无需逐点平移不变，也不用所有号的绝对协方差逐一可和。反过来，若此支上 \(1-\Gamma_m\to0\)，则对**每个**固定 \(1\le p<2\)，这些正协方差的 \(\ell^p\) 范数都须发散。\(c(0)\) 本身由 SH12、37 一致有界，且 \(|c(r)|\le c(0)\)，故发散只能来自增长的格距。SH39 同样适用于 SH26 的任意单位方向，常数与方向无关。这里没有从普通场的局部波动小或原梯度的异边导数尾自行推出 SH40。
