# 所有空间平坦三元组的图和逐空间频率的衰减

本页开始给 [固定正常数下界](README.md) 的加强。
仍取 [TREE (T0)](TREE.md) 的格数和任意固定的形状正紧矩形。
以下 \(0<\delta<1/10\) 固定，\(K>0\) 是另一个固定常数，允许很大。
\(\epsilon=\beta^{-1/2}\)，\(\mathcal P=\ell^{O(1)}\)。
不再用 \(\rho\ge d\) 排掉任何一类三元组。这里的 \(f_i\) 可为任意两两交换群元。
空间移位要同时记录三根非平凡的颜色扭角。

## 1　整圈和片坐标

给定一个可交换三元组 \(f=(f_i)\)，记其共同中心化子为 \(K_f\)，
李代数为 \(\mathfrak k\)。允许 \(\mathfrak k=0\)。
置 \(f_i(y)=f_i^{\mathbf1_{y_i=L_i-1}}\)，
\[
       S_i v(y)=\operatorname{Ad}(f_i(y))v(y+e_i),\qquad D_i^f=S_i-I .
\]
在 [CENTER (C1)](CENTER.md) 中仍用原群及两个指数的写法。将约束改成
\[
 \begin{gathered}
   x_j\in\mathfrak k^3,\quad k_j\in K_f,\qquad
   A_j\perp\{\text{常值 }\mathfrak k\},\\
   z_j\perp\{\text{常值 }\mathfrak k^3\},\qquad
              (D_s^f)^\dagger z_j=0 .                             \tag{A4}
 \end{gathered}
\]
空间扭转的调和点场恰为常值 \(\mathfrak k\)，因为在无跨界边上恒定，
跨界再要求各 \(f_i\) 固定它。\(S_i\) 两两交换，
\(S_i^{L_i}=\operatorname{Ad} f_i\)。给定 \(f\)，所有非调和空间频率
\[
 p_i=(2\pi j_i+\phi_i)/L_i\bmod 2\pi,\qquad
        e^{i\phi_i}\text{ 为 }\operatorname{Ad} f_i\text{ 的共同色角},
               \qquad p\ne0
\]
满足 \(n|p|\ge\gamma_f>0\)，其中 \(p\) 用主代表。由有限个共同色角和形状紧性可知
\(\gamma_f\) 不依赖 \(n\)。有界半径 \(\eta_f>0\) 可按每个 \(f\) 分别选得任意小。
用 (C2) 的慢、快域，将 \(\eta\) 换成 \(\eta_f\)。
下文证明可用这些图覆盖所有 \(\max q_f\le\epsilon\ell^P\) 的场，且只需有限个图。

**三元组坐标。** 沿用 [R91 SLICE §1](../../2026-12-13/physical-renorm91/SLICE.md)
中三元组的法向管论证。在同时共轭轨道附近，除去共同共轭后，
三个圈可写成 \(\exp w_i\exp Y_i f_i\)，\(Y_i\in\mathfrak k\)，
\(w\) 在轨道切空间与 \(\mathfrak k^3\) 的共同正交补上。
因为轨道切空间为 \(v\mapsto((I-\operatorname{Ad} f_i)v)_i\) 的像，
这确为局部可逆映射。群交换子的对数微分在 \(w\) 上为相应差分外积，单射且像垂直于
\(\mathfrak k^3\)，可在每个联合色角上核对。\(w=0\) 时交换子对数属于 \(\mathfrak k\)。
投影到此像先得 \(|w|\le C_f\max q([H_i,H_l])\)，再得
\(\max|[Y_i,Y_l]|\le C_f\max q([H_i,H_l])\)。
同时若两组 \(\exp Y_i f_i,\exp Y'_i f_i\) 经一个共轭元 \(g\) 对齐至 \(\zeta\)，
则 \(g\) 距 \(K_f\) 至多 \(C_f\zeta\)，可换成对应的 \(K_f\) 元后仍对齐至 \(C_f\zeta\)。
这是小法向管中轨道脚点的 Lipschitz 性，轨道紧，且 \(\exp Y_i f_i\) 正是法向指数。

**逐片恢复。** 取 \(f\) 轨道的小邻域使 \(|Y_i|/L_i\le\eta_f/(4n)\)。
在某个空间起点的圈落在更小邻域并且所有面 \(\le\epsilon\ell^P\) 时，
任意起点、时间的三轴圈经同一连接路共轭后都只差 \(\epsilon\mathcal P\)，
由三根轴分别作条带填充。以 \(x_i^*=Y_i/L_i\) 作背景，
\(w\) 引起的误差为 \(\epsilon\mathcal P\)。同 [CENTER §2](CENTER.md) 树规后求逆。
只须把点规变水平微分的起始项换成 \(-D_s^f\)，
在调和补上逆范数 \(\le C_f n\)，扰动 \(O(\eta_f/n)\)。
图内两套表示的相对根点规变先由上面的法向管论证贴到 \(K_f\)，
再沿树、去常值、用局部逆得到唯一性。时间边 \(g_j(0)\) 同样先贴到 \(K_f\)
至 \(\epsilon\mathcal P\) 内，再沿树比较所有 \(g_j(y)\)。
在 \(K_f\) 上求近邻 \(k_j\) 时使用
\(\sum_y\operatorname{proj}_{\mathfrak k}\log(g_j(y)k_j^{-1})=0\)；
除以 \(S\) 的微分在该子空间可逆。若 \(\mathfrak k=0\) 就选唯一近邻。
这给 (A4)、(C2) 及时间边的同一唯一性。域上的 Haar 体积仍逐片分解，
因为水平截面只把常值 \(\mathfrak k\) 方向留作纤维，时间换元对固定规变三角；
逆阵及对数微分均为固定多项式上端。图的公共因子无须在不同 \(f\) 之间比较。

**覆盖与计权。** 先在每个 \(f\) 取到下文 §3 需要的小半径，
再取轨道小邻域的有限子覆盖，覆盖全部可交换三元组。
紧性保证交换子足够小时仍落入此并。按固定次序把这些小邻域做成互不相交的共轭不变 Borel 集
\(E_f\)，每个闭包都在较大的合法图内。在第零片取
\[
       w_f(U)=S^{-1}\sum_y {\bf1}_{E_f}
                          (\text{从 }y\text{ 出发的三根直圈}).
\]
若 \(w_f>0\) 且 \(\max q_f\le\epsilon\ell^P\)，该场必在对应图的 (C2) 中。
选完有限图再取共同 \(P_x,P_v,P_0\)，保证所有图像都在 \(\chi=1\)。
各图上积分 \(w_f\) 后求和，其余质量非负，且至多为 (T6) 的极小尾。
任一单图上**去掉** \(w_f\) 的正积分不超过该缝的全积分，因为图内没有多计。
这允许忽略各图之间的相对大小。\(w_f\) 只占一个时间片，是有界可测插入，
无须把它换成背景值。

## 2　空间移位与水平子空间

对 \(b\in\mathbb Z^3\) 记 \(P_b=S_1^{b_1}S_2^{b_2}S_3^{b_3}\)。
它在 (A4) 上正交。把 \(h_b\) 按 (C1) 定义，任意整数移位在覆盖上满足
\[
 P_b v(y)=\operatorname{Ad}h_b(y)\,v(y+b),\qquad
 h_b(y) f_i(y+b) h_b(y+e_i)^{-1}=f_i(y).
\]
\(h_b\) 与所有 \(K_f\) 元、\(\exp x\) 交换。
因此在图内时间闭合仍是 (C3)，快变量的 \(P_b\) 要用上式。
每个局部时间窗口的完整空间和在同时作用 \(P_b\) 后保持不变。
事实上该变换把空间平移与逐点规变 \(h_b\) 组合在一起。
时间边两端用同一 \(h_b\)，空间边用上式。
Haar 因子不变也可由水平微分的正交共轭看出。
第零片的 \(w_f\) 按起点平均和共同共轭不变。这里无需消去非中心的 \(f_i\)。

背景面及其颜色行在各自时间层空间常值且在调和分量。
直接弦差的矩阵值在所有 \(f_i\) 的共轭下不变。
各线性化快项的时间层空间和与背景正交，因为线性化与全部 \(P_b\) 交织，
快变量中没有平移不变模。故 [CENTER §4 的 (C4)–(C5)](CENTER.md)
仍成立，在条件期望内另乘 \(w_f\)。这些结论包括 \(k_j\) 消到单个
\(k_{\rm col}\in K_f\) 后，在覆盖线上用 \(O=\operatorname{Ad}k_{\rm col}\) 延拓的版本。
特别 \(P_{L_i e_i}=F_i=\operatorname{Ad} f_i\) 一般不是恒等，
\(f_i\) 在 \(K_f\) 中为中心元，\(F_i\) 在慢变量上恒等。后面将用最后两个性质恢复整数周期。

## 3　无穷时间线上的预解式

固定慢域 \(x,k_{\rm col}\)，以 \(x_{j+T}=O x_j\) 延拓到时间覆盖线。
所有快一阶字按原次序放到 \(\mathbb Z\) 上。记 \(L_\infty\) 为该一阶算子，
\(A_\infty=L_\infty^\dagger L_\infty\)。它与空间平移 \(P_b\) 交换，
时间平移一个 \(T\) 后的系数是原系数以 \(O\) 共轭。
对每个空间频率 \(p\ne0\) 写 \(A_p\) 为相应块。
对任意事先固定的 \(K>0\)，可取足够小的 \(\eta_f>0\)，使
\[
 \begin{split}
   \|(A_p+s)^{-1}_{j,l}\| &\le
       \frac{C_\delta}{s+\mu_f}\,e^{-\lambda_p |j-l|},
       \quad s\ge0,\qquad \mu_f=c_f n^{-2}y^{-C},\\
   \|(\log A_p)_{j,l}\| &\le\mathcal P e^{-\lambda_p|j-l|}
                         \quad(j\ne l),\\
   \lambda_p&=(1-\delta)\min(|p|,K/n).
 \end{split}                                                       \tag{A5}
\]
\(|p|\) 为 Euclidean 长度。关键是低频的 \(1-\delta\)。
以下给出证明，以免把 [DECAY (D6)](DECAY.md) 中的固定小系数直接改大。

(1) [DECAY §§1–2](DECAY.md) 逐字用于 (A4)。各 \(S_i\) 仍对易，
\(x_i\in\mathfrak k\) 使 \(g_{i,j}=\operatorname{Ad}(\exp x_{i,j})-I\)
与它们交换。零背景的面字改用扭转平移后有完全相同的标量符号。
直接矩阵弦差在单位处给等距嵌入。零空间频率符号只用于比较 \(M(p,t)\)，
并不往快空间加模。在无穷线上时间平移用普通 Fourier 变换，
(D2)–(D5) 用同一证明，对常数允许依赖 \(f\)。特别在零背景范数 \(N\) 下，
\[
       \|(L_\infty-L_*)v\|\le(C_f\eta_f+o(1))N(v),\qquad
       \min(|p|,K/n)\|z\|\le(1+o(1))N(v)                            \tag{A6}
\]
对单一频率的向量成立。后一式在四维频率长度 \(\le c y^{-C_1}\)
处由 \(M\ge(1-o(1))I\) 及 \(|e^{ip_i}-1|/|p_i|=1+o(1)\) 得到。
阈值可另取 \(c (1+y)^{-C_1}\ell^{-1/4}\) 保证趋零。
补区的损失至多 \((K/n)y^{C'}\ell^{1/4}=o(1)\)。
上述下界及逆阵界也对实整平移的有限圆成立，故可选 (C5) 的快球。

(2) 对任意两时刻 \(j,l\) 取有界的实函数 \(h\)，使
\(h_j-h_l=\lambda_p|j-l|\)，\(|\Delta_t h|\le\lambda_p\)，
\(|\Delta_t^2 h|\le\lambda_p/n\)。可在两点间取常斜率，
在各端之外各用 \(n\) 步把斜率线性降到零。有限的字长 \(W=o(n)\)
使每个局部权比有界。按 [DECAY §3](DECAY.md) 的逐字估计，
对该频率上任意 \(v\) 有
\[
       L_\infty^{\pm h} v=L_\infty v\ \pm B_h v+R_\pm v,\qquad
       B_h v=\mathcal J_0(0,(\Delta_t h) U z),\qquad
       \|R_\pm v\|=o(1)N(v) .
\]
确实 \(\mathcal J_x^{\pm h}-\mathcal J_0\) 的范数至多
\(C y^C(\eta_f+K)/n\)，乘 \(\|d_x^{\pm h}v\|\le C_f y^C N(v)\)
后可吸收。\(E_x^{\pm h}\) 仍至多 \(\epsilon\mathcal P\)。
\(e^{\mp\Delta_t h}-1\pm\Delta_t h=O(K^2/n^2)\)，乘 \(\|z\|\le C_f n N(v)\)
和行范数后仍可吸收。由 (D3) 第一式，保留
\(\|\mathcal J_0(0,0\text{ 频率})\|\le1+o(1)\) 的准确系数，
\[
  \|B_h v\|\le(1+o(1))\lambda_p\|z\|+
               C y^C\lambda_p(\|\nabla z\|+n^{-1}\|z\|)
        \le(1-\delta+o(1))N(v).
\]
以上估计均匀于 \(j,l\)，不对 \(e^{\sup h-\inf h}\) 计价。
这里 \(\mathcal J_0\) 的零频值特指 (H2) 线性字在 \(p=0,t=0\) 的系数矩阵，
其 Gram 阵为 \(M(0,0)\)。

(3) 取实部时两项一次交叉恰好相消，
\[
 \Re\langle v,A_p^h v\rangle
   =\Re\langle L_\infty^{-h}v,L_\infty^{h}v\rangle
   \ge\big[(1-C_f\eta_f)^2-(1-\delta)^2-o(1)\big]N(v)^2 .
\]
取 \(C_f\eta_f<\delta/4\)，再取 \(H\) 大。此下界和 (D2)
给加权预解式范数 \(\le C_\delta/(s+\mu_f)\)。
\(h\) 有界，因此相似变换与取逆有效。取 \(j,l\) 块并撤权得 (A5) 第一行。
在 (D7) 后的对数积分公式中，\(s\ge 2\|A_p^h\|+1\) 用
\(\|(A_p^h+s)^{-1}-s^{-1}I\|\le 2\|A_p^h\|/s^2\)，
其中 \(\|A_p^h\|\le\mathcal P\)，小 \(s\) 用已证的预解式。
非对角块中标量项为零，得 (A5) 第二行。

选这些小半径时只牵涉每个 \(f\) 和固定的 \(\delta\)，
不是在有限子覆盖选完之后再缩小其覆盖范围。
后文所需的 \(K\) 可预先固定，其大小只改变达到小 \(o\) 余量的起点。
