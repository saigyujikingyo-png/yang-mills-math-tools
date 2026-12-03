# 电面第二逆矩与任意阶裸面修正

普通四维各向同性 SU(2) Wilson。全部周期为不小于四的偶数，\(\beta\ge2\)。用 \(p\) 表示 \(yz\) 面半迹，约定
\[
 Y=\beta(1-p),\qquad F_H=(1-\tau_y^2)H/2,\qquad
 G_j=e^{-\beta p}(\Delta/\beta)^j e^{\beta p},\quad G_0=1 .
\]
这里 \(\Delta\) 是该面任一单边的单位三球 Laplacian。\(G_1=\beta(1-p^2)-3p\)。\(F_p\) 是上一轮的原面差，\(B=\beta F_p\)。所有 \(O_j(1)\) 只对固定 j 断言，常数独立于各周期和耦合。

本稿补充 [第二逆步](../casimir-plane/SECOND.md) 和 [原面推论](../casimir-plane/RAW.md)。主要结论有三项。

* 每个固定 \(G_j\) 在 y 电转移中的 Stieltjes 矩阵测度满足 \(\|\int(1+s)dW_j(s)\|\le C_j\)。所有 t,x,z 位置可同时赋权。固定 j 的 \(F_{G_j}\) 还有四维平移一致的普通协方差上端。
* 每个整数 \(m\ge1\) 都有精确分解
\[
 B=\sum_{j=1}^m O_m(\beta^{1-j}) F_{G_j}
                 +\beta^{-m}F_{R_m(Y,\beta^{-1})}.                 \tag{1}
\]
\(R_m\) 是系数固定的二元多项式，Y 次数至多 \(2m\)。余项在 t 和 x 两个磁轴的负一步与正一步之差均有一致上端。
* 记 \(u_i=2-2\cos k_i\)。对所有单位归一的 t,x,z Fourier 模，原半迹的**正移一格加权**电谱质量有
\[
 \int z\,dW_{pp}(s)
 \ \le\ C_m\beta^{-2}
 \left[1+\beta^{-2m}\min\{M_{\beta,m},(u_t+u_x)^{-1}\}\right],
 \qquad s=z+z^{-1}-2,\quad 0<z<1,                                 \tag{2}
\]
其中 \(M_{\beta,m}=(1+\beta)^{2m+19/2}e^{4\beta}\)。分母为零时保留第一项。\(z\) 在积分中是本征值比，与空间坐标 z 分开使用。对 \(u_t+u_x\ge\beta^{-D}\) 的任意固定 D，取 \(2m\ge D\) 就得到 \(O_D(\beta^{-2})\)。共同零频附近仍有未控制的极窄区域。[电逆矩的指数下端](seed17-explore.md) 针对未乘 z 的总量。

## 1　逆二步的次序与稀疏性

在 y 转移轴上记 \(L=L_y\)，\(T=M K\Pi M\)，\(Z=\operatorname{Tr}T^L\)。\(M\) 是片磁半权，K 为片上逐边电核 \(e^{\beta u\cdot v}\) 的张量积，\(\Pi\) 是顶点规范平均。T 限在物理空间，K 与 \(\Pi\) 对易。用实本征基，T 的正本征值记为 \(s_a\)。每个电边标签 \(e=(t,x,z)\) 表示沿正 z 的片内边。固定 j，令
\[
 D_e=(\Delta_e/\beta)^j,\qquad E_e=M^{-1}D_e M,\qquad
 B_e=T E_e=E_e^*T,\qquad J_e=T^{-1}E_e T .
\]
本节 \(B_e\) 是单步插入核。因 \(D_e\) 与 K 及 \(\Pi\) 对易，\(B_e\) 插入的正是 \(G_j\)。沿用 [电谱式 (5)–(7)](seed16-explore.md)，
\[
 C^*_{r,ef}=Z^{-1}\sum_{a,b}s_a^{L-r-1}s_b^{r-1}
                   (B_e)_{ab}(B_f)_{ab}.
\]
在 \(1\le r<L\) 等于真实矩，\(C_0=C_0^*+N_j I\)。不同边的双插入由 \(T E_e E_f\) 精确实现。对非零 y 频率，\(\widehat C=N_j I+\int (s+u_y)^{-1}dW_j(s)\)。合并每一对不同本征值给
\[
 \int dW_j=C_{-1}^*-C_1^*,\qquad
 \int(s+2)dW_j=C_{-2}^*-C_2^*\succeq0 .                            \tag{3}
\]
第二等式只用了 \(z^{-2}-z^2=(z^{-1}-z)(z+z^{-1})\)。

矩阵元为 \((E_e)_{ab}=(B_e)_{ab}/s_a\)，\((J_f)_{ab}=(B_f)_{ab}s_b/s_a^2\)。逐项计算得
\[
 C_{-2,ef}^*=Z^{-1}\operatorname{Tr}(T^L E_e^*J_f),\qquad
 C_{2,ef}^*=Z^{-1}\operatorname{Tr}(T^L J_f E_e^*).
\]
实基上两式关于 e,f 对称，故先按实基取迹，再复化即可。没有将无界逆直接循环移过迹。共同以 M 左共轭给
\[
 M E_e^*M^{-1}=M^2 D_e M^{-2},\qquad
 M J_f M^{-1}=K^{-1}(M^{-2}D_f M^2)K .                              \tag{4}
\]
展开导数后，括号仅含左不变导数与有界次数的多项式乘法。其支撑包含在 f 加上同片内与它共磁面的边的集合 \(S_f\)。K 的共轭保留这一支撑。事实上单边乘子 \(b_l=2I_{l+1}(\beta)/\beta\)，相邻比 \(0<b_{l+1}/b_l<1\)，倒数至多 \(1+2(l+2)/\beta\)。固定多项式仅引入有限表示偏移，故在每个有限盒、固定耦合下，该共轭在光滑核心上良定义并保持光滑。非零本征向量光滑，算子与正整数步平滑核复合后仍平滑。以下对角范数给负矩求和的绝对收敛。

若 \(S_e\cap S_f=\varnothing\)，式 (4) 的交换子消失。片上每边至多有 12 条共面邻边，距离至多二的行数上端为 \(1+12+12\cdot11=145\)。由 (3) 的正性，控制单边对角后用 Cauchy 及行和即可控制全平面。一级交换子 \([E_e^*,E_f]\) 只在同边及共面边出现。两个算子读取同一第三边时都只对其作乘法。对同向 z 边，该矩阵在 t 上仅连 0 和正负一步。

## 2　对所有固定 j 的高斯证明

任一真实面都满足 \(E\exp(aY)\le(1-a)^{-3/2}\) 对 \(0<a<1\)。将该面的电耦合降至 \((1-a)\beta\)，各表示的归一卷积特征值随耦合非减，因其为相邻 Bessel 比的有限乘积，每一比都是正倾斜后区间坐标的均值。以余弧正算子配迹得上端 \(e^{a\beta}b_0((1-a)\beta)/b_0(\beta)\)。Haar 坐标 \(1-p\) 是 Gamma 密度再乘递减截断因子，故 \(b'_0/b_0\ge1-3/(2\beta)\)。积分即得所述界。以下各处不同面乘积只用 Hölder。

先在未作规范平均的核上写
\[
 (E_e T)(X,X')=T(X,X')Q_j(X,X'),\qquad
 Q_j=e^{-\beta S}(\Delta_e/\beta)^j e^{\beta S}.
\]
\(S\) 为包含 \(X_e\) 的四个 X 磁面及与 \(X'_e\) 相接的一张电面的半迹和。规范平均总是对完整乘积做。把 \(\Delta_e\) 展开成三个左不变单位导数的平方和。对指数作 \(2j\) 次有序微分，每项是 \(\beta^{r-j}\) 乘 r 个 S 的导数，若 b 个为一阶，有 \(2r-b\le2j\)。一阶导数在各固定 \(L^q\) 为 \(O_q(\beta^{-1/2})\)，因为每个面上切向梯度至多 \(\sqrt{2(1-p)}\)。更高导数一致有界。

沿四元数乘法和共轭直接把这些导数多项式延拓到平直坐标。额外 k 阶平直导数至多破坏 k 个一阶小因子。因此每项的 \(\beta\) 次数上端为 \(r-j-\max(b-k,0)/2\le k/2\)，得到
\[
       E|\beta^{-k/2}\nabla_1^k Q_j(X,X')|^q\le C_{j,k,q}.          \tag{5}
\]
所读变量及最高次数只依赖 j。相同论证对单面 \(G_j\) 适用。

直接核对 [第二逆步第 2 节](../casimir-plane/SECOND.md) 的双端高斯提升。以标准实高斯 g 为中间变量，记
\[
 A(g,X)=M(X)e^{\sqrt\beta\,g\cdot X-\beta |X|^2/2},\qquad
 R(g,X')=A(g,X')\left(e^{-\Delta_{\rm flat,1}/(2\beta)}Q_j\right)
                             (g/\sqrt\beta-X',X').
\]
输入限制在物理子空间。高斯完成平方给 \(A^*A=T,\ A^*R=E_e T\)。由极分解，\(T^{-1/2}E_eT=U^*R\) 在整个输入空间上有定义。相同计算的一对反热多项式只剩交叉收缩，\(R^*R\) 的未投影核为原核乘
\[
   \sum_{k\ge0}\frac{\langle\nabla_1^k Q_j(X',X),
                       \nabla_1^k Q_j(X,X')\rangle}{k!\beta^k}.
\]
两项都对第一坐标微分，和有限。和 \(T^{L-1}\) 配迹时，其核有正路径表示并吸收两端规范投影。交换两端后 Cauchy 及 (5) 给
\[
 C_{-2,ee}^*=
 Z^{-1}\|T^{-1/2}(E_e T)T^{(L-1)/2}\|_{\rm HS}^2
 \le Z^{-1}\operatorname{Tr}(T^{L-1}R^*R)\le C_j .                 \tag{6}
\]
所用的逐点非负性只属于整数余弧 \(T^{L-1}\)。不需要任意分数幂的核非负。

正一步的插入用 \(G_j\) 的二阶矩及条件 Jensen，或直接对真实两面用 Cauchy。谱式的对数凸性给 \(C^*_{0,ee}\le C_j\)，于是 \(|N_j|\le C_j\)。结合 (3) 与行和，
\[
        |N_j|+\left\|\int(1+s)dW_j\right\|\le C_j .
\]
\(F_{G_j}\) 的协方差在 y 频率上乘 \(\sin^2 k_y\le\min(1,u_y)\)，零频精确消去，故任意四维格点表都得到 \(E|\sum a_i F_{G_j,i}|^2\le C_j\sum |a_i|^2\)。

## 3　第一阶的独立表示检验

本节给 \(j=1\) 的另一种对角估计，独立核对逆半步顺序。令 \(D=\Delta_e/\beta\)，\(\mathcal R=M^{-2}D M^2\)，\(v=K^{1/2}M T^{(L-1)/2}/\sqrt Z\)，其 Hilbert–Schmidt 范数为 1。按 \(T=M K M\) 在物理空间上的逆二次型，
\[
 C_{-2,ee}^*=\|K^{-1/2}\mathcal R K^{1/2}v\|_{\rm HS}^2 .
\]
这是值域上的范数恒等式，也可由 \(K^{1/2}M\) 的极分解得到。以下所有范数均指 Hilbert–Schmidt。只取固定边集 \(S_e\) 上的 \(\mathcal C=\sum_{d\in S_e}(-\Delta_d)\)，记 \(l_S=1+\sum_{d\in S_e}l_d\)。把 \((-\Delta_d)^k\) 插入 v 的平方后成为电核的单边导数。由第 2 节的真实面矩，
\[
 \operatorname{Tr}v^*(-\Delta_d)^k v
   =E[e^{-\beta p}(-\Delta_d)^k e^{\beta p}]=O_k(\beta^k),\qquad
 \|l_S^k v\|\le C_k\beta^{k/2}.
\]

对固定次数的局部乘法 g，写 \(B_\pm(g)=K^{\pm1/2}gK^{\mp1/2}\)。有
\[
 B_\pm(g)=g\mp[\mathcal C,g]/(4\beta)+\mathcal E_\pm,\qquad
 \|\mathcal E_\pm w\|\le C\|(l_S/\beta)^2(1+l_S/\beta)^C w\|.       \tag{7}
\]
确实 \(r_l=b_{l+1}/b_l\) 是密度正比于 \(e^{\beta v_0}(1-v_0^2)^{s_l-1}\) 的 \(v_0\) 均值，\(s_l=l+3/2\)。由 Gamma 比较，
\(E(1-v_0)^2\le s_l(s_l+1)/\beta^2\)，积分分部给 \(E(1-v_0^2)=2s_l E v_0/\beta\)。所以 \(r_l=1-s_l/\beta+O(s_l^2/\beta^2)\)。配合第 1 节的倒数界，分 \(s_l/\beta\le1/2\) 和其补集即得
\[
 r_l^{\pm1/2}=1\mp s_l/(2\beta)+O(s_l^2/\beta^2).
\]
相邻 Casimir 差为 \(2s_l\)。把各边固定有限个偏移的乘积展开，同一偏移上的直和乘法块范数至多 \(\|g\|_\infty\)，得到 (7)。特别地 \(\|\mathcal E_\pm v\|\le C/\beta\)，若 X 是本边一个左不变单位导数，则 \(\|\mathcal E_\pm X v\|\le C/\sqrt\beta\)。

令 \(h=\beta^{-1}\nabla_e\log M^2\)，以 \(X_a\) 记本边三个左不变导数。展开
\[
 \mathcal R=\Delta_e/\beta+2\sum h_a X_a+
                      \sum X_a(h_a)+\beta |h|^2 .
\]
设 \(U=\beta\||h|^2v\|\)，\(V=\||h|\nabla_{S_e}v\|\)。真实相邻片上
\(\|B_+(|h|^2)v\|^2=E[|h(X)|^2|h(X')|^2]\le C/\beta^2\)。
又 \(|\nabla |h|^2|\le C |h|\)，故 \(\|[\mathcal C,|h|^2]v\|\le C(1+V)\)。用 (7) 得 \(U\le C(1+V)\)。分部积分给 \(V^2\le\||h|^2v\|\|\mathcal C v\|+CV\le C(U+V)\)。两者一致有界。再用 (7) 的负号版本，\(\beta B_-(|h|^2)v\)、\(B_-(h_a)X_a v\)、\(B_-(X_a(h_a))v\) 都有界。其中 \([\mathcal C,h_a]X_a v\) 用二阶导数范数 \(O(\beta)\) 即可。因此 (6) 在第一阶得到独立验证。所有求和只涉及固定邻域。

## 4　逐阶剥离与余项的两个磁轴

取 \(\varepsilon=\beta^{-1}\)。球面径向公式为
\[
 G_{j+1}=\left[(2Y-\varepsilon Y^2)(\partial_Y-1)^2
           +3(1-\varepsilon Y)(\partial_Y-1)\right]G_j .
\]
归纳得 \([\varepsilon^r]G_j\) 的 Y 次数至多 \(j+r\)，\(0\le r\le j\)，零阶最高项为 \(2^jY^j\)。逐次取
\[
 Y=\sum_{r=0}^{m-1}\varepsilon^r
       \sum_{j=0}^{r+1}c_{rj}G_j+\varepsilon^m\widetilde R_m .
\]
第 r 轮已知余式的 r 阶系数次数至多 \(r+1\)，用 \([\varepsilon^0]G_j,\ 0\le j\le r+1\) 作三角消去，唯一决定 \(c_{rj}\)。这是有限多项式恒等式，\(\deg_Y\widetilde R_m\le2m\)，\(\deg_\varepsilon\widetilde R_m\le m-1\)。前三排按 j 从 0 开始是
\[
 (3/2,1/2),\qquad (-3/8,1/2,1/8),\qquad
 (-3/8,9/16,1/2,1/16).
\]
\(B=-F_Y\)，故 (1) 中 \(R_m=-\widetilde R_m\)，主项系数为 \(-\sum_{r=j-1}^{m-1} c_{rj}\beta^{-r}\)。

令 H 为任何这样的固定次数、系数一致有界的 Y 多项式。在 t 或 x 作转移，H 为片内磁面乘法。取同起终点的两条两步路径，沿四元数实坐标延拓
\[
     \widetilde Y=\tfrac{\beta}{2}|u_1u_2-u_3u_4|^2 .
\]
在单位球上 \(|\nabla\widetilde Y|\le C\sqrt{\beta Y}\)，高阶导数至多 \(C_k\beta\)。链式公式给 \(E|\nabla^k H|^2\le C_{m,k}\beta^k\)。对片内任意单位系数面表 \(h=\sum_i a_i F_{H,i}\)，每个正阶张量坐标至少指定一条边，只被有限多张面读取，故同一上端对 h 成立。这里也允许全部 y 位置同时使用。

按 [单端高斯提升](../../../../scalar/shear_charged_inverse.md)，以 \(A(g,X) (e^{-\Delta_{\rm flat}/(2\beta)}h)(g/\sqrt\beta-X)\) 代替 A 的第二列。交叉核给 \(hT\)，两列自身的乘积给相邻片的反热交叉和。于是普通磁面负一步减正一步满足
\[
 C_{-1}^{\rm mag}(h)-C_1^{\rm mag}(h)
 \le \sum_{k\ge1}\frac{E|\nabla^k h|^2}{k!\beta^k}\le C_m.           \tag{8}
\]
零阶恰为正一步，故无需预先控制整片零阶方差。磁轴没有电间隙的同边接触项，乘 \(u_i\) 后正 Stieltjes 权至多 1，故
\[
 (u_t+u_x)\widehat C_{F_{R_m}}\le C_m .
\]
另一方面从 (1) 倒解余项，再用第 2 节以及 [裸 p 电谱指数上端](seed17-explore.md) \(\|\int dW_{pp}\|\le C(1+\beta)^{15/2}e^{4\beta}\) 和 \(N_{pp}\le1\)，得到
\[
 0\le \widehat C_{F_{R_m}}\le C_m
            \min\{M_{\beta,m},(u_t+u_x)^{-1}\}.                     \tag{9}
\]
这里 \(\beta^{2m}\) 来自倒解，\(\beta^2\) 来自 \(B=\beta F_p\)。指数上端所需阈值以下的紧耦合区间可直接用 [上一轮式 (4)](seed16-explore.md) 补齐。若只用该旧估计，全篇仍可取更粗的 \(e^{8\beta}\) 截断，指定扩盒条件则随之改变。

## 5　原面接触项与正移加权

为控制 (2) 需接触项的双侧界。令 \(\Pi_l\) 为本边表示 l 的正交投影，
\[
 w_l=Z^{-1}\operatorname{Tr}(T^{L-1}M K\Pi_l\Pi M),\qquad
 \sum_l w_l=1,\qquad w_l\ge0 .
\]
同一电面两次微分给真插入 \(p^2\)，虚拟插入给 \((b'_l/b_l)^2\)。因此 \(N_{pp}=\sum_l w_l(\log b_l)''\)。Casimir 插入还给
\[
 E_w[l(l+2)]=E[3\beta p-\beta^2(1-p^2)]\le3\beta .
\]
用第 3 节的 \(v_0,s_l\)，有 \((\log b_l)''=\operatorname{Var}(v_0)-l/\beta^2\)。令 \(a=1-v_0\)，对 \(a^{s_l}(2-a)^{s_l-1}e^{-\beta a}\) 积分分部得
\(\beta E a=s_l-(s_l-1)E[a/(2-a)]\)。对 \(\beta\) 微分，右侧导数非负，因此 \(\operatorname{Var}(v_0)\le E a/\beta\le s_l/\beta^2\)。

下端用得分 \(H=2s_l v_0-\beta(1-v_0^2)\)。分部积分给 \(E H=0\)，\(E(v_0 H)=E(1-v_0^2)\)，
\(E H^2=E[(2s_l+2\beta v_0)(1-v_0^2)]\le2(s_l+\beta)E(1-v_0^2)\)。于是
\[
 \operatorname{Var}(v_0)\ge\frac{s_l E v_0}{\beta(s_l+\beta)}
                  \ge \frac{s_l}{\beta^2}-\frac{2s_l^2}{\beta^3}.
\]
由 \(l\le l(l+2)/3\) 得 \(E_w s_l^2\le4\beta+9/4\)。合并得到
\[
                 -\frac{35}{4\beta^2}\le N_{pp}\le\frac{3}{2\beta^2}.
                                                                        \tag{10}
\]
这个估计没有要求接触项固定符号。

固定任意 t,x,z 单位权，令 \(S_p\) 为同一 y 层的 \(F_p\) 方差。对该权的电谱对逐项作差，
\[
 2S_p=C_0-C_2=N_{pp}+\int z\,\frac{1-z^{L-2}}{1-z^L}\,dW_{pp}(s).
\]
其中 \(1/2\le(1-z^{L-2})/(1-z^L)\le1\)。用 (1)、(9)、(10)，按 y 频率平均得 (2)。也可直接看见
\(\int z\,dW_{pp}\) 与 \(2S_p-N_{pp}\) 仅差有限圆因子。把二者直接等同在有限圆上会漏掉该因子。

## 6　晚时间、绝对损失与边界

额外给一个显式的单差估计。对固定 y 的 \(F_p\)，沿 x 或 t 切，单面采用半迹的多仿射延拓再减 \(\lambda\sum_{d=1}^4(|u_d|^2-1)/2\)，其中 \(\lambda=(\beta-3/2)/(\beta+2)\)。两张 y 层无共边。同层每面两条 y 边可能与沿 z 邻面共享，另两条 z 边私有。第一次导数和同边二次导数计数至多 \(2+2\cdot2=6\)，不同边的混合导数只来自一张面。对 k 个不同指定边，多仿射半迹的导数张量平方和为 \(4^{k-1}\)，可逐一固定前 \(k-1\) 个四元数基方向后使用最后一个单位线性泛函。故 (8) 右端乘 \(\beta^2\) 对 \(F_p\) 至多
\[
 \tfrac12\left[
   6\beta(1-2\lambda(1-3/(2\beta))+\lambda^2)
   +12\lambda^2+24+64/\beta+64/\beta^2\right]\le669/16 .
\]
这里 \(E p\ge1-3/(2\beta)\) 来自第 2 节。将中括号与 \(669/8\) 作差，乘 \(8\beta^2(\beta+2)\) 后，上端减中括号为 \((\beta-2)(237\beta^2+1024\beta+512)\)。

固定空间盒和 \(\beta\) 后先取 t 真空。记归一时间转移为 P，x 单位平移为 \(U_x\)。取长度趋于无穷的单位常数时间表得到
\[
 \left\langle (I-U_x)F_{p,a},
    \frac{1+P}{1-P}(I-U_x)F_{p,a}\right\rangle
 \le\frac{669}{16\beta^2}\|a\|^2 .
\]
有限长度用三角形相关和，正谱单调收敛。对 \(n\ge1\)，置 \(w=-\log\lambda_P\)，有
\(e^{-2nw}\tanh(w/2)\le1/(4en)\)。故
\[
 \|(I-U_x)P^n F_{p,a}\|^2\le
                    \frac{669}{64 e n\beta^2}\|a\|^2 .               \tag{11}
\]
同理将 \(P^n\) 换成谱投影 \(P\ge e^{-E}\)，系数改为 \(669\tanh(E/2)/(16\beta^2)\)。这是联合低能与空间差的绝对上端。若需归一后的相对宽度，还需传播后范数的下端。

对 \(f_H=\sum_{t\ge0}P^t F_{H,a_t}\)，\(\sum\|a_t\|^2\le1\)，精确恒等式
\[
 (2+3/\beta)\beta f_p=-f_{G_1}-\beta^{-1} f_{Y^2}
\]
与 (8) 的时间差上端给
\[
 \|(I-P)[(2+3/\beta)\beta f_p+f_{G_1}]\|\le C/\beta .
\]
可先作有限时间和，欧氏臂乘时间差后条件投影到中央片，再以四维 \(u_t\widehat C\) 上端延拓。也可沿用 [原面稿第 1 节](../casimir-plane/RAW.md) 的算子行估计。因此在 [共同固定前缀条件](../casimir-plane/UNIFORM.md) 下，\(\|(I-P)\beta f_p\|\) 对充分大的 \(\beta,L_y\) 有共同正下端。

若要未取差的相对损失，(9) 固定盒先令 t 圆趋于无穷。对单个 x,t 和任意 z 单位表，余项的方差至多
\(C_m(1+\log M_{\beta,m}+\sqrt{M_{\beta,m}}/L_x)\)。因 t 积分至多 \(C\min(\sqrt M,1/|k_x|)\)，非零 x 频率按递减积分求和，零频单列。故 \(\liminf\log L_x/\beta>2\) 且 \((\sum_{x,t}\|a_{x,t}\|_{\ell^2_z})^2\le\beta^D\) 时，取固定 \(2m>D+1\)，余项的平方代价趋零。这个结论保留全部 z 模，允许时距任意大。任意有限 x 周期上无条件删去零频、把固定 m 的估计用于 \(m\to\infty\)、或从 (11) 推断任意归一低能尾都被排除，均缺少依据。

## 7　复算

同目录 `python3 -B seed17-proof.py` 使用有理运算重建 \(m=1,\ldots,10\) 的多项式，检查相邻 Bessel 比的平方根展开，并在六边二态环上独立算实谱、半逆步和交换子两种表达式。一次结果为平方根二阶余项比样本最大值 0.31490922，交换子与逆步最大偏差 \(1.42\cdot10^{-14}\)。距二的矩阵元约为 \(-5.33\cdot10^{-4}\)，距三约为 \(1.39\cdot10^{-15}\)。二态环仅用于核对次序、幂次与支撑，SU(2) 的一致性来自上文估计。
