# 预定号序的原场时钟与交替极值

原律、三条路和周期沿用 [Single S1、S4](../physical-order293/Single.md)。固定有限正整数 \(h,h'\)，各步相同。两路在连续 \(d\) 步逐步相反，第一路的号为预定的 \(\sigma_a\in\{\pm1\}\)，第二路取 \(-\sigma_a\)。步间直接在轴上衔接。全篇对普通四维基本 \(SU(2)\) Wilson 原律取平均。未钉外部，未抛币。下文条件积分只作证明工具。

记 \(D_i\) 为最高权 \(i\) 的表示，\(N_i=i+1,\ c_i=i(i+2)\)。热核沿用 [TwoWords TW8](../physical-order293/TwoWords.md) 的 \(\exp(-c_i t)\)。写 \(J_{a,1},J_{a,2}\) 为第 \(a\) 步的 \(A,B\) 沿原边计数的有向流，令
\[
 C_r(j,k)=\langle J_{0,j},G_4 J_{r,k}\rangle,\qquad
 \delta_r=\det C_r,\qquad C_0=C\ \text{为 S4 的矩阵}.
\]
这里每一项都来自无限格。定义
\[
 \begin{aligned}
 E_d(\sigma)&=\sum_{0\le a,b<d}\sigma_a\sigma_b\delta_{|a-b|},\\
 D_{\rm alt}&=\delta_0+2\sum_{r\ge1}(-1)^r\delta_r,\qquad
 D_{\rm const}=\delta_0+2\sum_{r\ge1}\delta_r,\\
 q_i(\sigma)&=\frac1{N_i}E\chi_i(G_\sigma G_{-\sigma}^{-1}).
 \end{aligned}
\]

**结论。** 沿 \(\beta\to\infty,\ N_*\ge16(\lfloor\beta^{1/12}\rfloor+2),\ d/\beta^2\to u\in(0,\infty)\)，\(N_*\) 为四周期最小值，纵周期 \(N\) 偶、\(d\le N\)，每个固定 \(i\ge1\) 上，一致于预定号序有
\[
 |q_i(\sigma)|\le \exp[-4 c_i E_d(\sigma)/\beta^2]+o(1).       \tag{A}
\]
其中 \(1/36\le D_{\rm alt}<\delta_0<D_{\rm const}\)，且
\[
 E_d(\sigma)\ \ge\ dD_{\rm alt}+
 c(h,h')\big(1+\#\{0\le a<d-1:\sigma_a=\sigma_{a+1}\}\big).       \tag{B}
\]
交替号序 \(\sigma_a=(-1)^a\) 恰好达到极限上端
\[
 q_i(\mathrm{alt})\longrightarrow e^{-4c_i uD_{\rm alt}} .       \tag{C}
\]
因而交替的相对 Haar 密度一致趋于 \(k_{4uD_{\rm alt}}\)，联合 Haar 密度一致趋于 \(k_{4uD_{\rm alt}}(xy^{-1})\)，包含满周。对这组固定几何的全部预定号序，两种原场密度的一致偏差分别满足
\[
 \sup_\sigma\|g_\sigma-1\|_\infty
  =\sup_\sigma\|f_\sigma-1\|_\infty+o(1)
  =k_{4uD_{\rm alt}}(1)-1+o(1).
\]
沿达到任一非平凡固定阶或任一一致偏差的最大极限的同一子列，必须有同号相邻对数 \(o(d)\)。全正对全负时，(A) 给上端 \(e^{-4c_i uD_{\rm const}}\)，这里没有给该号序断言取等。

仅需推翻统一时钟 \(4\delta_0\) 时，第 1、2 节已用**明确预定**的交替号序给出严格反例。第 3、4 节用于匹配上端。

## 1　相隔纵步的协方差

在 \(xy\) 平面用两条带符号、支撑不交的单位面带填 \(J_{0,1},J_{0,2}\)，沿 \(y\) 的 Fourier 多项式组成列 \(F(p_y)\)。写 \(q_j=2-2\cos p_j,\ \lambda=q_y+q_z+q_w,\ \xi=(2+\lambda-\sqrt{\lambda(\lambda+4)})/2\)。横向三维频率均用归一化 Haar。由 S7 的面乘子
\[
 \frac{q_x+q_y}{q_x+\lambda}=1-\frac{q_z+q_w}{q_x+\lambda}
\]
在纵轴取第 \(r\ge1\) 个 Fourier 系数，得到
\[
 -C_r=\int F F^*\,\xi^r\,d\mu,\qquad
 d\mu=\frac{q_z+q_w}{\sqrt{\lambda(\lambda+4)}}\,\frac{d^3p}{(2\pi)^3}.
\]
分母的系数 \(\xi^r/\sqrt{\lambda(\lambda+4)}\) 可直接代入一维差分方程核对。两条面带线性无关，故 \(-C_r\) 严格正定，且
\[
 \delta_r=\int_{(0,1)} v^r d\nu(v)>0,\quad r\ge1,
\]
其中 \(\nu\) 是 \(\frac12|\det(F(p),F(p'))|^2d\mu(p)d\mu(p')\) 在 \(v=\xi(p)\xi(p')\) 下的像。这里只对 \(r\ge1\) 使用此表示。[Joint A6](../physical-tube288/Joint.md) 的二阶差分界给 \(C_r=O((1+r)^{-4})\)，故 \(\sum r\delta_r<\infty\)。

因此 \(D_{\rm alt}=\delta_0-2\int v/(1+v)d\nu\)，得到严格次序。还有精确的有限长极值。把 \(\sigma\) 在段外补零，则
\[
 \sum_{a,b}\sigma_a\sigma_b v^{|a-b|}
 =(1-v)^2\sum_{k\ge1}v^{k-1}\sum_{a\in\mathbb Z}
       \Big(\sum_{j=a}^{a+k-1}\sigma_j\Big)^2 .
\]
距离 \(r\) 的有序对在第 \(k\) 层出现 \((k-r)_+\) 次，故等式成立。交替号序同时让每个区间的平方和达到奇偶性给出的最小值，常号同时达到最大值。在第 \(k=2\) 层，每个同号相邻对比交替多四。对 \(\nu\) 积分，因对角项在比较时抵消，得到
\[
 E_d(\sigma)-E_d(\mathrm{alt})\ge
 4\#\{\text{同号相邻对}\}\int v(1-v)^2d\nu .
\]
故 \(d\ge2\) 时只有两张交替号序最小，只有两张常号最大。再由几何级数
\[
 E_d(\mathrm{alt})=dD_{\rm alt}
       +2\int\frac{v(1-(-v)^d)}{(1+v)^2}d\nu
\]
即得 (B)。交替和常号的 \(E_d/d\) 分别趋于 \(D_{\rm alt},D_{\rm const}\)。

## 2　反向伴随和交替下端

先将长度 \(l\) 固定。沿 \(X_2\) 把 \(A_a,B_a\) 搬到同一根，按 [Joint A13](../physical-tube288/Joint.md) 取其缩放对数的高斯极限 \(X_{a,1},X_{a,2}\)，颜色协方差是 \(C_{|a-b|}(j,k)I_3\)。共同树路在有向流中相消。定义
\[
 W=\sum_{a<l}\sigma_a X_{a,1}\times X_{a,2}.
\]
Wick 配对给 \(E|W|^2=6 E_l(\sigma)\)。在共同树框架中，\(AB-BA=2\operatorname{Im}A\times\operatorname{Im}B\)。对两个有限有序积作差，二阶只留下逐步的这一项。于是 \(\beta\log(G_\sigma G_{-\sigma}^{-1})\to 2W\) 并有全部固定阶矩收敛，割点以 A4 的尾界截去即可。由归一角色在角零的二次项 \(-c_i\theta^2/6\)，得到
\[
 q_i(\sigma)=1-\frac{4c_i}{\beta^2}E_l(\sigma)+o_l(\beta^{-2}).
                                                               \tag{D}
\]

用 [Long L11–12](../physical-order293/Long.md) 的原切片核 \(T\)、权 \(w\)、配分函数 \(Z\)。在带颜色的横片空间定义
\[
 K_\pm(X,Y)=\int w(X,Y,H)
 D_i(Y_\pm)\otimes\overline{D_i(Y_\mp)}\,dH.
\]
反纵向交换横片时 \(Y_\pm\mapsto Y_\mp^{-1}\)，故 **\(K_-=K_+^*\)**。取 \(P=K_+K_+^*\succeq0\)，\(\Omega=\operatorname{vec}(I)/\sqrt{N_i}\)，\(Bf=f\otimes\Omega\)。对于 \(2m<N\)，
\[
 q_i(\mathrm{alt}_{2m})
  =Z^{-1}\operatorname{Tr}(B^*P^m B T^{N-2m})
  =\sum_{\lambda_j\ne0,k}\frac{\lambda_j^N}Z
      |\langle v_k,Bu_j\rangle|^2(\mu_k/\lambda_j^2)^m .
\]
此处 \((\lambda_j,u_j),(\mu_k,v_k)\) 分别为 \(T,P\) 的本征系。权和为一，随机变量非负，收敛同 L12。由矩的单调性，固定 \(b\le m\) 有
\[
 q_i(\mathrm{alt}_{2m})\ge q_i(\mathrm{alt}_{2b})^{m/b}.
\]
取 \(b=1\) 及 (D) 得到 \(\liminf q_i\ge e^{-4c_i u(\delta_0-\delta_1)}>e^{-4c_i u\delta_0}\)。取一般固定 \(b\)，先令 \(\beta\to\infty\) 再令 \(b\to\infty\)，得到 (C) 的下端。奇数长度及满周情形可以删末尾至多两步，因每步更改相对词的弦距至多 \(|Y_+-Y_-|\)，其期望 \(O(\beta^{-1})\)，固定阶角色 Lipschitz。与 TW1、TW6 给的 \(e^{-c_i u/9}\) 上界相比较，即得 \(D_{\rm alt}\ge1/36\)。

## 3　固定长度盒子中的奇异值损失

固定 \(l>2(h+h'+2)\)，后取大。盒子 \(B_l=[0,l]\times[-l,l]^3\)。放开两端都在盒内的所有边，**保留 \(x=0,l\) 两端片上的横边**。在盒子向各面多一层后的 \(B_l^+\) 内，把其余边称作外层。给全外部时，盒内律只读外层，每张含放开边的面均落在 \(B_l^+\)。记原两路在这 \(l\) 步的联合矩阵为 \(U^{\rm raw}=D_i(G_\sigma)\otimes\overline{D_i(G_{-\sigma})}\)，并令
\[
 m_\beta=\big\|E[U^{\rm raw}\mid\text{外层}]\big\|_{\rm op}.
\]
要证存在只依 \(i,h,h'\) 的 \(C_*\)，使各固定 \(l\) 及其所有号序满足
\[
 E\Big(4c_i E_l(\sigma)-C_*-\beta^2(1-m_\beta)\Big)_+
 \longrightarrow 0.                                             \tag{E}
\]

### 3.1　原条件矩的有限盒极限

外层边组成的图在其非孤立点上连通，包含两端点。取起点为根，先对外层作生成树，再延拓到 \(B_l^+\) 全盒。令 \(H\) 为树上连接两端的外层路。把两个输出同时右乘 \(H^{-1}\)，写 \(U\) 为修改后的联合矩阵。右乘是已知的酉因子，故 \(m_\beta\) 不变。在该树规中，每一外层树外边对应的根圈只含外层边。外层的原信息等于这些圈和外层各非根点的树运输。后者通过逐顶点的 Haar 对称与全部根圈独立。

将全树外根圈的主对数乘 \(\sqrt\beta\)。它们在原律下联合按总变差趋于非退化高斯，每个固定阶矩一致可积。理由是各圈有私有树外边，使用 Joint 第 6 节满秩情形与 A4。若原坐标树不同，先沿原坐标树把根搬至同一点即可，或在固定大盒中把起点取为坐标原点。给外层即给其中一个固定坐标子向量 \(Y\)。极限中相应的条件律就是高斯线性回归。

具体使用的推论如下。对这组坐标的固定多项式 \(P\)，实际条件矩 \(E_\beta[P\mid Y]\) 减去极限高斯条件矩在同一 \(Y\) 的取值，按原律 \(L^1\) 趋于零。对有界函数先用联合和边缘总变差，再用矩截断。也可直接把差乘任一模至多一的 \(Y\) 函数，利用高斯条件矩本身是固定多项式。对有一致高阶矩且 Taylor 余项在原律 \(L^p\) 趋零的函数同样适用。因此下文只对固定 \(l\) 过极限，不需增长维数下的总变差。

### 3.2　单态列和其余列用不同倍数放大

记 \(Q=I-\Omega\Omega^*\)，\(M=E[U\mid Y]\)，\(R_\beta=\beta\Omega\Omega^*+\sqrt\beta Q\)。正矩阵
\[
 S_\beta=R_\beta(I-M^*M)R_\beta
  =E[((U-M)R_\beta)^*((U-M)R_\beta)\mid Y]
\]
按分布趋于下列两组列的条件中心化 Gram 矩阵 \(S\)
\[
 Z(W)=\frac{2\,\operatorname{vec}(dD_i(W))}{\sqrt{N_i}},
 \qquad A(D)Q=d(D_i\otimes\overline{D_i})(D)Q .
\]
其中 \(W\) 同第 2 节，\(D\) 是 \(G_\sigma H^{-1}\) 与 \(G_{-\sigma}H^{-1}\) 共有的一阶高斯变量。确实 \((U-I)R_\beta\) 的单态列由 (D) 前的二阶展开给出，其余列只需一阶。余项在固定 \(l\) 的每个固定 \(L^p\) 为 \(O_l(\beta^{-1/2})\)，由有限词和矩界即得。用上一节对一、二次列积的条件矩推论即可。

在高斯律下，\(D\) 给 \(Y\) 后的剩余协方差为 \(\tau I_3\)，其中 \(\tau\ge l/16\)。确实共同一阶流减去任意外层流后仍有 \(l\) 根外侧私纵键的系数为一，再用 \(G_4\succeq I/16\)。在 \(Q\) 上，共同表示仅含最高权 \(2,4,\dots,2i\)，故 \(S_{QQ}\succeq 8\tau Q\)。于是
\[
 \beta^2(1-m_\beta)\ \Longrightarrow\
 \tfrac12\big(S_{00}-S_{0Q} S_{QQ}^{-1}S_{Q0}\big).
                                                               \tag{F}
\]
这里 \(00\) 为单态。确实 \(\beta^2(I-M^*M)\) 的四块分别是 \(S_{\beta,00},\sqrt\beta S_{\beta,0Q},\sqrt\beta S_{\beta,Q0},\beta S_{\beta,QQ}\)。最小本征值由测试单态上控，按 Schur 补消去后块就得到所示极限。最后除以 \(1+m_\beta\to2\)。这一步允许最佳向量偏离单态。

### 3.3　外层只能消去有界的二次方差

高斯回归下把 \(X_{a,j}=P_{a,j}+R_{a,j}\) 写成外层预测与独立剩余。记 \(s_a=1+\min(a,l-1-a)\)。有一致界
\[
             \|P_{a,j}\|_2\le C s_a^{-2}.                        \tag{G}
\]
说明如下。每色预测范数为流 \(J=J_{a,j}\) 在内积 \(\langle f,G_4 g\rangle\) 下向外层圈流张成空间的投影范数。若 \(s_a\) 大，取截断 \(\chi\) 在该步半径 \(s_a/4\) 内为一，半径 \(s_a/2\) 外为零，差分 \(O(s_a^{-1})\)。对外层流 \(L\)，
\[
 |\langle G_4J,L\rangle|
 =|\langle (1-\chi)G_4J,L\rangle|
 \le \|\nabla((1-\chi)G_4J)\|_2\,\langle L,G_4L\rangle^{1/2}.
\]
闭流是固定个面的余边界，Joint A6 给距该步 \(r\) 充分大处 \(G_4J=O(r^{-3})\)、\(\nabla G_4J=O(r^{-4})\)。四维壳层求和得第一因子 \(O(s_a^{-2})\)。小 \(s_a\) 直接用全范数。故 (G) 成立。

置 \(W_R=\sum_{a<l}\sigma_a R_{a,1}\times R_{a,2}\)。它独立于外层，给 \(Y\) 后中心化，与剩余高斯的一切线性函数正交。因而在 (F) 的最小二乘中，\(Z(W_R)\) 不会被其余列消去，且与中心化后的 \(Z(W-W_R)\) 正交。再由 (G) 及高斯四阶矩
\[
 \|W-W_R\|_2\le C\sum_{a<l}s_a^{-2}\le C,\qquad
 E|W_R|^2=E|W|^2-E|W-W_R|^2\ge 6 E_l(\sigma)-C .
\]
最后 \(\|Z(w)\|^2=4c_i|w|^2/3\)，由各权平方平均 \(c_i/3\) 得。故 (F) 右端几乎处处至少为 \(4c_i E_l(\sigma)-C_*\)。对固定 \(l\)，(E) 的正部测试在非负半轴有界连续，证毕。

## 4　回到预定的整段

依次用 \(l\) 步盒、两步留白划分，取 \(\lfloor d/(l+2)\rfloor\) 个盒，余尾留白。跨周期亦相隔至少两步。给出所有放开边以外的原键，各盒独立且仍有第 3 节的真实条件核。留白步只读已知键，依赖共用端片横键也无妨。故
\[
 |q_i(\sigma)|\le E\prod_B m_{\beta,B}.
\]
每盒的 \(m_{\beta,B}\) 可用 \(\exp[-(4c_i E_l(\sigma_B)-C_*)_+/\beta^2]\) 作上端，另加期望 \(o_l(\beta^{-2})\) 的非负误差，由 (E) 和 \(1-x\le e^{-x}\) 得到。各因子与比较因子都在 \([0,1]\)，乘积望远镜只付误差之和。固定 \(l\) 时只有有限种号序，故总误差 \(o_l(1)\)。

把各盒内的 \(E_l\) 换为整段 \(E_d\)，每个切口至多损失 \(2\sum r\delta_r\)，每个被删步至多损失 \(C\sum\delta_r\)。于是
\[
 |q_i(\sigma)|\le
 \exp[-4c_i E_d(\sigma)/\beta^2+C(d/l+l)/\beta^2]+o_l(1).
\]
先过原极限，后取 \(l\to\infty\)，得到 (A)。结合第 2 节得到 (C)。相对律由根点规共轭不变，每一 Fourier 块为 \(q_i I\)。TW1、TW5 的绝对可截尾性经原平均仍成立，因此 (C) 升级为一致密度收敛。对任意号序，相对一致偏差至多 \(\sum_{i\ge1}N_i^2|q_i|\)。先截尾再用 (A)、(B)，上端由交替在单位元处达到。若同号相邻对占正比例，连第一阶的上端都严格降低。

## 5　满周的联合密度

首尾不同点时，末端独立点规右乘使第二条开路 Haar 且独立于相对元，故联合密度恰为相对密度在 \(xy^{-1}\) 的值。满周时，对任意上述预定号序仍有
\[
         \sup_{x,y}|g_\sigma(x,y)-f_\sigma(xy^{-1})|=o(1).
\]
先取固定 \(A>0,\ m=\lfloor A\beta\rfloor\)。任意 \(m\) 步前缀的两条原路之差在 \(L^1\) 趋于零。确实，将前缀分为固定 \(l\) 步小段，用 (D) 的基本表示及 \(E_l\le Cl\) 得每小段弦距均值至多 \((C\sqrt l+o_l(1))/\beta\)。小段间用三角不等式，尾段可逐步估。故先令 \(\beta\to\infty\) 的上极限至多 \(CA/\sqrt l\)，再令 \(l\to\infty\) 即得。此论证对 \(m\) 步后接任意酉词都成立。

异阶联合 Fourier 块由 TW1 消失。同阶 \(i\ge1\) 的块记为 \(T_i\)。把第二路前 \(m\) 步换成与第一路同步，固定阶上算子范误差 \(o_A(1)\)。给 TW1 的全部非私键，同步前缀独立于后段，在 \(Q\) 上范数至多 \(r_2(6\beta)^m\)，因每步至少有一根私键的中心平均，且每个共同旋转保持 \(Q\)。所以
\[
 \limsup_{\beta\to\infty}\|Q T_i\|\le e^{-2A/3}.
\]
令 \(A\) 趋于无穷，且由原根点规的同步共轭不变性，\(T_i\) 与共同表示对易，故 \(T_i=q_i\Omega\Omega^*+o(1)\)。TW9 给联合绝对可截尾性，得所示一致结论。这一步没有把粗条件下的第二奇异值当作细条件下的平均。

## 使用边界

1. 交换字符和三份各自对易的 Maxwell 相位在每一场上两词相等。此处高斯回归只替换固定小盒的颜色涨落，叉积来自实际非交换群乘法。
2. 含物质理论须重证小盒联合极限、局部条件独立和反向核。这里没有判定 Banks–Zaks 或热边界 \(\mathcal N=4\) 的红外相。
3. 两路逐键计数相同，相对量对中心缝不变。未给固定 \(Z_c\) 临界模或物理中性反射平方的衰减，不推出物理质量隙。

本文只处理固定横距与相邻连续改序，无原场可读的自适应号序。所有盒子在先取极限时固定，无关于增长横距的统一误差声明。
