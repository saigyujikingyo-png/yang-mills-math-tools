# 第 259 轮　单墙非负算子的群分次和整条热根上的配对

2026-12-28。式号 GRD。[两基 ILC](../physical-interlace254/README.md) · [单墙乘法 PCH](../physical-pinch255/README.md) · [任意两臂的约化 NCK](../physical-necklace257/README.md) · [动量与零迹判据 PSM](../physical-prism258/README.md) · [各次迹的比较](CHAIN.md) · [复算](check.py) · [有限引理](Audit.lean)

**有固定秩质量的最高层原子必须有同一条解析热根、同一套原场可达的激发态内积。** 这里在周长四任取两站点切口，把时间圆分成两条固定正长的弧。先按有固定秩质量的原子与原列的关联图分连通部分，在每一部分内取第四次迹系数最高的一层。两弧等长且用站点反射对齐时，也可按 PCH16 的第三次迹系数取最高层。

[PCH20–22](../physical-pinch255/README.md) 在最高层给出有限阿贝尔群。新的结论是该群的对偶群同时置换**所有有质量的原子**，同一轨道上的热根和内积全部配对。最高层只有一条轨道。较低层允许有稳定子，但原子在原列各相位类上的平方质量一定均匀分布在一个子群陪集上。若时间中心在最高层的相位类间移动，每条有质量的轨道都恰好一半中心正、一半中心负，即使同一观测组在别处还有中心固定列。

证明用到的是实际可放入一堵横墙的非负收缩。每只这样的收缩在四处只从一个相位类转到规定的另一类。沿横向放多只收缩，若回不到原类则在四处零迹。PSM24 使这种零迹在更细的解析分组中也成立。对所有混合矩使用这条性质，得到逐原子的置换。第 5 节还把置换传给夹在两组激发态之间的一只收缩及其任意逐点掩膜。

## 1　口径、分组和所用的零迹判据

四维各向同性基本表示 \(SU(2)\) Wilson 裸史，正边概率 Haar，反边取逆，每张正面一次 \(\exp[-\beta(1-\operatorname{ReTr}U_p/2)]\)。保留原时间键、点规、普通 Gauss 全迹、动量通量整数重数、指定相及共同四体积扣除。单位 \(u_j=2^ju_0\)，每单位 \(k\) 格，\((t,x,y,z)=(s,T,8,32)\)。标准空间 \((4,8,32)\) 的单位热长概率 \(p_n\) 满足普通全尾 S1 有界支
\[
    X_{\rm th}=(\textstyle\sum_n p_n^2)^{-1}=O(1),\qquad
    X_{\rm th}\textstyle\sum_n p_n(X_{\rm th}p_n-1)^2=O(1).
\]
使用 [BU3–8](../physical-bulk201/README.md)、[ALS §1](../physical-aliastight249/README.md) 的同一裸史、固定正紧盒普通热迹上端和相容格。固定有限几何、菜单和正余量，先在共同晚外盒和其中充分细格取原限，再升物理层，记 \(*\)。可用共同保尾超滤或按稠密网、所需见证和有限前缀共同提取。横长、秩、次数的增长均在后。没有使用正峰或 BU28。

沿 \(x\) 的单位传递 \(X_s\) 扣除体积后再除以固定的四处最大根极限 \(a>0\)。在四处首簇 \(Q_4\) 恰有 \(r\) 根趋一，余根有正能隙。两两不交的实非负近首列记为 \(\xi_i\)，站点正锥原子记为 \(h_\alpha\)，两边均取单位正交基。酉阵 \(U_{i\alpha}=\lim_*\langle \xi_i,h_\alpha\rangle\)，从此用极限阵取原子代表 \(h_\alpha=\sum_i U_{i\alpha}\xi_i\)。这只改消失的二范误差。由 [ILC24–29](../physical-interlace254/README.md)，时间反射在原列上为 \(\sigma\)，复共轭在原子上为 \(\zeta\)，真实时间中心翻层在原列上为 \(\tau\)，且
\[
  U_{\sigma i,\alpha}=\overline{U_{i\alpha}}=U_{i,\zeta\alpha},
    \qquad U_{\tau i,\alpha}=\epsilon_\alpha U_{i\alpha},
      \qquad \epsilon_\alpha=\pm1 .                              \tag{GRD1}
\]
原列与原子按 \(U_{i\alpha}\ne0\) 连边，完整二部图的连通分量为 \(D\)。本稿的 \(C\) 采用 [PSM §1](../physical-prism258/README.md) 的定义，即在任意固定横窗内，所有时间宽严格小于四的原记录在原列开段律下都 TV 等同。若只取宽严格小于二，则为原粗组 \(B\)。[LFD2](../physical-latticefold257/README.md) 给 \(D\subset C\subset B\)。各组按完整 \(D\) 把原子也编入。后文删去零质量原子后再取连通部分，可比 \(D\) 小。

跟随从一出发的整批解析正根。只要它们不和其余根碰撞，称该 \(s>0\) 为规则点，投影记为 \(Q_s\)。各条被选择的原子线 \(h_{\alpha,s}\) 和热根 \(\mu_\alpha(s)\) 用 PSM11，在原子线间发生重根时仍可由短弧检验区分。规则点以外只延续解析迹字，不给碰撞格上的人为基底赋值。

下文反复使用 PSM22–24 的空筛选情形。每一件试验允许是保持逐点非负性的私臂收缩或模至多一的非负原词，也允许用固定正横空程串成一件，单件时间宽 \(<4\)。多件之间及两端加 \(Q_s\)。记
\[
   z_\alpha(K,s)=\lim_*\langle h_{\alpha,s},K(s)h_{\alpha,s}\rangle,
    \qquad
   R(K)=U\operatorname{diag}\big(z_\alpha(K,4)\big)U^* .           \tag{GRD2}
\]
\(R(K)\) 在原列基中逐元非负。\(z_\alpha\) 是四处的复值实解析芽，件间有投影的乘积在各坐标上相乘。按所有在四处 \(R\) 为对角阵的试验的 \(z_\alpha\) 解析芽，在每个 \(C\) 内分份 \(P\)。这包括全部原场词的均值芽，原词可按实虚正负分解。PSM24 给
\[
       \sum_{\alpha\in C}z_\alpha(K,4)=0
        \quad\Longrightarrow\quad
       \sum_{\alpha\in P} z_\alpha(K,s)=0
                       \qquad\text{每份 }P\subset C .            \tag{GRD3}
\]
右侧是解析恒等式。左侧仅要求该试验在**整个** \(C\) 的零迹。下面构造的试验在相应连通部分以外压缩为零，从而满足这里的组别要求。

## 2　在任意两臂上得到非负矩阵

### 2.1　一条私臂中的两列收缩

在 \(s=4\) 的一堵 \(x\) 墙上取长度 \(v,4-v\) 的互补真弧，\(0<v<4\)，两端均为站点。本文所有“任意一刀”都限于这种切法。过时间键中点需另作 [MTX15–18](../physical-matrix256/README.md) 的拆面和压缩，所得直线上的实符号尚未全部确定，这里不将站点公式直接搬过去。共同控制 \(c\) 为两道交线上所有 \(y,z\) 键，接入这些线的时间键仍在各自的私弧。按前臂为行、后臂为列，把原列排成矩形核 \(Y_i(c)\)，原子核为 \(Y_\alpha=\sum_i U_{i\alpha}Y_i\)。记逐纤维 Schatten 范数为 \(\|\cdot\|_p\)，并置
\[
 \begin{split}
 z(c)&=\sum_i\|Y_i(c)\|_2^2=\sum_\alpha\|Y_\alpha(c)\|_2^2,
       \qquad \int z(c)\,dc=r,\\
 l_\alpha&=\lim_*\int\|Y_\alpha(c)\|_{\rm op}^2\,dc,\qquad
 b_\alpha=\lim_*\int\frac{\operatorname{Tr}((Y_\alpha Y_\alpha^*)^2)}
                                  {z(c)}\,dc .
 \end{split}                                                     \tag{GRD4}
\]
一律零分母置零。\(l_\alpha>0\) 称该原子在本刀有质量，等价于存在固定有限个最大平方奇异值之和的积分星限为正。对矩形两侧这个量相同。直接用首平方奇异值和 Cauchy 得
\[
            l_\alpha^2/r\le b_\alpha\le l_\alpha,\qquad
                         b_{\zeta\alpha}=b_\alpha .              \tag{GRD5}
\]
这里允许大量质量落在任何固定秩以外。

在前臂放一只私臂算子
\[
              K_{ij}(c)=Y_i(c)Y_j(c)^*/z(c).
\]
它的核逐项非负，算子范至多 \(\|Y_i\|_2\|Y_j\|_2/z\le1\)，对复向量也成立。由 [NCK10](../physical-necklace257/README.md)，不同原子有
\(\int\|Y_\alpha^*Y_\beta\|_1\,dc\to0\)。于是
\[
 \begin{split}
 z_\alpha(K_{ij},4)&=b_\alpha\overline{U_{i\alpha}}U_{j\alpha},\\
 R_{ij}(k,l):=R(K_{ij})_{kl}
   &=\sum_\alpha b_\alpha U_{j\alpha} U_{k\alpha}
                 \overline{U_{i\alpha}U_{l\alpha}}\ \ge0 .
 \end{split}                                                     \tag{GRD6}
\]
确实展开 \(\operatorname{Tr}(Y_\alpha^* Y_iY_j^*Y_\alpha)/z\)，只要第一个相邻乘积 \(Y_\alpha^*Y_\beta\) 有异号，第二个的算子范至多 \(z\)，积分误差消失。另一处同理。原子基中的非对角消失也由 PSM20。GRD6 给出了在**每个固定 \(v\)** 上的 PCH17 型矩阵，其非负性直接来自单墙收缩。无需假定两只加倍盒首位与本盒对齐。

### 2.2　等臂时还可用一列

若两臂各为二，按站点时间镜反对齐后记原列核为 \(X_i\)。此处 \(X_i\) 只指单墙核。原子可用逐纤维算子正的 \(Z_\alpha\) 代表，取 \(Y_\alpha\) 的正部压缩，误差的二范平方积分趋零，\(\|Z_\alpha\|_2\le\sqrt z\)。另放一只
\[
   K_i=X_i^*/\sqrt z,\qquad
   a_\alpha=\lim_*\int\frac{\operatorname{Tr}Z_\alpha^3}{\sqrt z}\,dc,
   \qquad
        l_\alpha^{3/2}/\sqrt r\le a_\alpha\le\sqrt{l_\alpha}.
                                                               \tag{GRD7}
\]
\(K_i\) 也是保持非负的收缩。[PCH16](../physical-pinch255/README.md) 的分母在这里取所有原列的总量，故每个误差因子都有同一上端，原证明的 Hölder 下端用 \(r\)。直接在压缩中展开得
\[
 \begin{split}
     z_\alpha(K_i,4)&=a_\alpha U_{i\alpha},\\
     R_i(j,k):= R(K_i)_{jk}
       &=\sum_\alpha a_\alpha U_{i\alpha}U_{j\alpha}
                                \overline{U_{k\alpha}}\ \ge0 .
 \end{split}                                                     \tag{GRD8}
\]
例如对角值来自 \(\operatorname{Tr}(Y_\alpha^* X_i^*Y_\alpha)/\sqrt z\)，每次换 \(Z\) 的误差用另两因子的二范乘积除以 \(\sqrt z\) 后的 \(\sqrt z\) 上端支付。异原子用 NCK10。这个版本和 GRD6 在半墙都可使用，两套最高层分别计算。

## 3　最高层的相位类控制全部矩阵元

择定上述两种构造之一。删去 \(l_\alpha=0\) 的原子及无邻点原列。在剩下的二部图中固定一个连通部分，记其原子集为 \(A\)，相邻原列集为 \(I\)。若没有这样的部分，本节不产生结论。取 GRD6 的 \(w_\alpha=b_\alpha\) 或 GRD8 的 \(w_\alpha=a_\alpha^2\)。两种情形都有逐元非负阵
\[
     H_{ij,kl}=\sum_{\alpha\in A} w_\alpha U_{i\alpha}U_{j\alpha}
                                \overline{U_{k\alpha}U_{l\alpha}},
                      \qquad i,j,k,l\in I.                       \tag{GRD9}
\]
二列版本用 GRD6 重排，单列版本将两次 GRD8 在末指标上作 Gram。每个 \(\alpha\in A\) 的列只在 \(I\) 上非零，任何有质量且不在 \(A\) 中的原子在 \(I\) 上全零。故取私臂试验下标在 \(I\) 内，GRD6、8 的完整矩阵在 \(I\times I\) 之外均为零。

令 \(w_*=\max_A w_\alpha\)，\(T=\{\alpha\in A:w_\alpha=w_*\}\)，\(n=|T|\)。按 PCH20–22 的结论存在 \(n\) 阶有限阿贝尔群 \(G\)，每个 \(i\in I\) 有标号 \(g_i\in G\)，\(T\) 对应 \(G\) 的全部角色 \(\lambda_\alpha\)，且
\[
 \begin{split}
 U_{i\alpha}&=d_i s_\alpha\lambda_\alpha(g_i),\qquad
       \alpha\in T,\quad d_i>0,\quad s_\alpha\in\{1,-1\},\\
 \sum_{i:g_i=g} d_i^2&=1/n,\qquad
          g_{\sigma i}=g_i^{-1},\qquad
          \lambda_{\zeta\alpha}=\overline{\lambda_\alpha}.
 \end{split}                                                     \tag{GRD10}
\]
单列版本可以令全部 \(s_\alpha=1\)。

复核其在此的适用性。\(u_\alpha=(U_{i\alpha})_{i\in I}\) 正交归一，故 \((H/w_*)^m\) 趋于 \(u_\alpha\otimes u_\alpha,\alpha\in T\) 的和投影 \(L\)，仍逐项非负。非负正交投影的每个连通非零块严格正且秩一，因取幂沿路径得到严格正，比较两个不动向量的分量比即得秩一。若 \(i,j\) 交于任一有质量原子，则 \(H_{i\,\sigma i,j\,\sigma j}>0\)。从一只与最高层相邻的 \(i\) 出发，由 \(LH=w_* L\) 得 \(L_{i\,\sigma i,j\,\sigma j}>0\)。沿路径使所有 \(I\) 的行都与最高层相邻，行 \((|U_{i\alpha}|^2)_{\alpha\in T}\) 两两正比。列归一给出 \(d_i\)。

各行的相位向量 \(h_i=(U_{i\alpha}/d_i)_{\alpha\in T}\) 的任意两份逐项乘积，彼此相同或正交，因 \(L\) 是相应 Gram 阵且上述比例为正。固定一个因子即可知不同 \(h_i\) 彼此正交。它们张满 \(n\) 维，故恰有 \(n\) 个。以 \(\mathcal S\) 表这些相位行，\(\mathcal S h_j\) 对每个 \(j\) 都是同一份正交基。故 \(\mathcal S/h_0\) 对任一 \(h_0\in\mathcal S\) 是逐项乘法群。不同列给出全部不同的角色，行类的质量由酉性求得。GRD1 给列 \(\zeta\) 取逆，所以有平凡角色这一固定列。归一相位表为方酉阵，复共轭在行、列两边都是置换，二者相似，故存在一条实相位行。以它取 \(h_0\)，得 GRD10。

记原列基中的投影为
\[
      Q_T=\sum_{\alpha\in T}u_\alpha u_\alpha^*,\qquad
      (Q_T)_{ij}= n d_i d_j\,1_{\{g_i=g_j\}}\quad(i,j\in I),
                                                               \tag{GRD11}
\]
组外补零。单列时 \(R_i Q_T\ge0\) 逐项成立，故
\(p_g=n^{-1}\sum_{\alpha\in T}s_\alpha\lambda_\alpha(g)\ge0\) 对每个 \(g\) 成立。由角色正交，\(\sum p_g^2=1,\ \sum p_g=s_{\rm triv}=\pm1\)，从而恰是一个点的单位质量。吸收这一个实相位标号到每个 \(g_i\)，就得到单列无符号版本。实相位对应的群元平方为一，取逆规则不变。

称一只试验具有群度 \(d\in G\)，若四处的完整压缩只在 \(I\times I\) 内非零，并且第 \(k,l\) 元非零必须有 \(d g_k=g_l\)。两只试验之间放 \(Q_s\) 相乘，群度相乘。零矩阵可以指定任一度。**单墙试验的群度为**
\[
       K_{ij}:\ g_i^{-1}g_j,\qquad K_i:\ g_i
               \quad\text{分别在相应构造中}.                    \tag{GRD12}
\]
例如
\[
    (R_{ij} Q_T)_{kl}
       = n w_* d_i d_j d_k d_l\,1_{\{g_jg_k=g_i g_l\}} .
\]
符号在四个因子中相消。单列时由无符号版本得到
\((R_i Q_T)_{kl}= n\sqrt{w_*}\,d_i d_k d_l\,1_{\{g_i g_k=g_l\}}\)。
由于 \(Q_T\) 在每一行的对角元都严格正，且原矩阵逐项非负，原矩阵的每个正元都在这个乘积的正支撑内。这一步把最高层的相位约束带回了全部有质量的原子。

## 4　角色在所有有质量原子上的作用

### 4.1　每份解析资料上分别取矩

取任意有限批具有指定群度 \(d_j\) 的试验 \(J_j\)，包括 GRD12 相应构造中的全部基本试验。令
\[
      Z_\alpha(s)=(z_\alpha(J_j,s))_j .
\]
对每个 \(\chi\in\widehat G\)，在每份 \(P\) 中，下列两张解析芽的多重集相同，
\[
  \{Z_\alpha(s):\alpha\in P\}
     =\{(\chi(d_j)z_\alpha(J_j,s))_j:\alpha\in P\}.              \tag{GRD13}
\]
取各坐标的任意非负整数次幂 \(m_j\) 并连乘。若总度 \(d=\prod_j d_j^{m_j}\ne e\)，其压缩在 \(I\) 里无对角元，且在 \(I\) 外为零。故在完整 \(C\) 上的迹为零，GRD3 使每份 \(P\) 中的这一个矩恒为零。若 \(d=e\) 则乘角色不改该矩。因而所有混合矩相同。可在复值实解析芽的分式域中插值，对一有限点集中的指定点与每个其它点选一个值不同的坐标，取相应一次差的乘积并归一，就读出指定点重数。故得 GRD13。这一步不在重根空间挑相位，也不需控制不同热根的距离。

只看基本试验的坐标在四处的值。对 \(\alpha\in A\) 它们分别是
\[
        b_\alpha(\overline{U_{i\alpha}}U_{j\alpha})_{i,j\in I}
              \quad\text{或}\quad a_\alpha (U_{i\alpha})_{i\in I}.
                                                               \tag{GRD14}
\]
非零且两两不同，前者是正倍的互相正交秩一投影，后者是正倍的正交列。在 \(A\) 外这些坐标全为零。于是对每个 \(\chi\)，GRD13 唯一指定了 \(A\) 上的置换 \(\pi_\chi\)，保持每个 \(P\cap A\)，并满足
\[
 \boxed{\quad
     z_{\pi_\chi\alpha}(J,s)=\chi(d)\,z_\alpha(J,s)
       \quad(\alpha\in A,\ J\text{ 为任一度 }d\text{ 的试验}).
   \quad}                                                       \tag{GRD15}
\]
把所求的 \(J\) 加进基本试验表即可，唯一性保证置换不变。乘两次角色得 \(\pi_\chi\pi_\psi=\pi_{\chi\psi}\)，包括恒等元。GRD15 各自延拓到 \(J\) 可放入的所有周长。只要支撑能容纳即可，无需随同携带分组见证和其它基本试验。

### 4.2　换基矩阵、稳定子及共轭

设 \(\beta=\pi_\chi\alpha\)，由 GRD14 的范数与坐标，
\[
 \begin{array}{ll}
 b_\beta=b_\alpha,\quad
    U_{i\beta}=\omega_{\chi,\alpha}\chi(g_i)U_{i\alpha},
              \quad\omega_{\chi,\alpha}\in\{1,-1\}
                      &\text{二列版本},\\
 a_\beta=a_\alpha,\quad U_{i\beta}=\chi(g_i)U_{i\alpha}
                      &\text{单列版本}.
 \end{array}                                                    \tag{GRD16}
\]
二列先给一个模一常数，比较 \(\sigma i\) 行和 \(i\) 行的共轭，GRD1、10 使常数为实。不能在一般二列情形事先扔掉它。式中 \(i\in I\)，其它行均为零。在最高层由 GRD10，\(\lambda_{\pi_\chi\alpha}=\chi\lambda_\alpha\)，故最高层是一条自由传递轨道。对全部 \(A\)，共轭保持本部分且
\[
         \zeta\pi_\chi=\pi_{\bar\chi}\zeta .
                                                               \tag{GRD17}
\]
这是由 GRD14 取共轭及唯一性得到。特别 \(\zeta\) 不必逐个固定原子，复原子也按整条轨道计入。

令 \(I_\alpha=\{i:U_{i\alpha}\ne0\}\)，定义
\[
   G_\alpha=
   \begin{cases}
       \langle g_i^{-1}g_j:i,j\in I_\alpha\rangle &\text{二列版本},\\
       \langle g_i:i\in I_\alpha\rangle           &\text{单列版本}.
   \end{cases}
\]
则
\[
 \begin{split}
    {\rm Stab}(\alpha)&=G_\alpha^\perp,\qquad
       |\widehat G\alpha|=|G_\alpha|,\\
    \sum_{i:g_i=g}|U_{i\alpha}|^2
         &=|G_\alpha|^{-1}1_{\{g\in g_* G_\alpha\}} .
 \end{split}                                                    \tag{GRD18}
\]
二列取任一 \(i_0\in I_\alpha\) 的 \(g_*=g_{i_0}\)，单列取 \(g_*=e\)。稳定子直接由 GRD14 得到。对平方质量取角色变换，若 \(\pi_\chi\alpha\ne\alpha\)，由 GRD16 与两列正交，变换为零。否则为 \(\chi(g_*)\)。反演即得第二式。二列时 \(g_*^2\in G_\alpha\)，因 \(\sigma\) 取逆且保持支撑。单列时每个有质量原子都在单位元类上有邻点。只有当相应支撑生成全群时，低层的轨道才必须有最高层那么大。

时间中心也保持 \(I\)。由最高层的全部角色及 GRD1、10，存在同一 \(t_0\in G\) 满足
\[
      g_{\tau i}=t_0 g_i,\qquad t_0^2=e,\qquad
      \epsilon_{\pi_\chi\alpha}=\chi(t_0)\epsilon_\alpha .
                                                               \tag{GRD19}
\]
确实在最高层每个角色上，\(g_{\tau i}/g_i\) 的值恰为该原子的中心符号，与 \(i\) 无关。末式在任一非零支撑行比较 GRD16 的两份即可。因 \(\tau\) 保持 \(I_\alpha\)，\(t_0\in G_\alpha\)。只要 \(t_0\ne e\)，取一个 \(\chi(t_0)=-1\) 的角色，便在每条轨道内等数交换两种符号。\(t_0=e\) 时还允许中心在同一相位类的多行之间移动。

### 4.3　只用正支撑即可核对分次

若对 \(i\in I\) 赋模一数 \(r_i\)，二列时要求
\(r_j r_k=r_i r_l\) 每当 \(R_{ij}(k,l)>0\)，单列时要求
\(r_i r_j=r_k\) 每当 \(R_i(j,k)>0\)。则所有解恰为
\[
        r_i=\omega\chi(g_i)\quad(|\omega|=1)\ \text{二列},
       \qquad r_i=\chi(g_i)\ \text{单列}.                         \tag{GRD20}
\]
一个方向由 GRD12。反向取 \(Z=\operatorname{diag}(r_i)\)。在二列时 \(R_{ij} Z=(r_j/r_i) Z R_{ij}\)，在单列时 \(R_i Z=r_i Z R_i\)。故 \(Z u_\alpha\) 是全部基本矩阵的共同本征向量，其非零联合本征值表只乘了若干模一因子。GRD14 的范数分别是 \(b_\alpha,a_\alpha\)，最高层保持，且非零联合本征表简单。取最高层平凡角色的列，GRD10 给 \(r_i=\omega\chi(g_i)\)。单列时再看 GRD14 的一次坐标，无符号版本迫使 \(\omega=1\)。这给出不对简并的 \(H\) 另选本征基的核查办法。

## 5　解析热根、激发态与真实私臂约化

### 5.1　整条可达塔的识别

对固定规则 \(s>0\) 在任意有限批正热根整簇中，用 \(Y\) 表由这些投影、\(Q_s\)、时间平移和原场开核组成的字，插入前后均有相应投影。每只原词各自的时间宽 \(w_j<\min(4,s)\)，横窗任意固定，所有位置可独立选择。令 \(\mathcal W_\alpha^{\rm raw}(s)\) 为 \(Yh_{\alpha,s}\) 的张成，随后可增大热窗取闭包。取 \(\beta=\pi_\chi\alpha\)，则
\[
  \boxed{\quad
       \mu_\alpha(s)\equiv\mu_\beta(s),\qquad
       Yh_{\alpha,s}\longmapsto Yh_{\beta,s}
       \quad\text{在两份原场可达塔之间给出酉识别}.
    \quad}                                                       \tag{GRD21}
\]
热根恒等在整个正实轴成立，包括不再居首的部分。塔的识别在各规则点作，同时保留每个中间热根和原时间动量。因为同一轨道在同一份 \(P\) 里，直接用 PSM32 即得全部内积相等。PSM20–21 给不同原子的塔正交，映射由内积唯一决定。即使 \(s<v\) 无法放入原构造的墙算子，已得的原场资料等式仍按其各自支撑延续。

可以在同一 \(U\) 上合用多刀以及半臂的两种构造。在全部原子上按得到的所有轨道连边，未连边者也各自作一块，记所得连通分量为 \(L\)。任意一条边的两端同份，所以整块同份。只需有限条边见证每一块。对任一正热根值及时间整数 \(p\)，记完整联合投影为 \(P_{\lambda,p}\)。各 \(L\) 取代表 \(\alpha_L\) 和有限批原场字 \(Y_j^L\)。由这些塔彼此正交，
\[
   \operatorname{rank}P_{\lambda,p}\ \ge\
       \sum_L |L|\ \operatorname{rank}\Big(
       \big\langle P_{\lambda,p}Y_j^L h_{\alpha_L,s},
               P_{\lambda,p}Y_k^L h_{\alpha_L,s}\big\rangle
                                  \Big)_{j,k}.                    \tag{GRD22}
\]
PSM9–10 标记包括奇周长的真格步相位。不同解析热根在所查点相等时，有限格上的 \(P_{\lambda,p}\) 要取它们合起来的整簇。恒等根的全部重数都保留。没有结论要求原场到不了的激发态也按 \(|L|\) 整除。

### 5.2　一只非负收缩可放在两个原场字之间

取 GRD12 的任一基本收缩 \(K\)，其群度为 \(d\)，私弧宽为 \(v\)（单列取二）。任意可测 \(0\le f(c,a,b)\le1\) 可以同时读两侧私变量 \(a,b\) 及交线 \(c\)，置
\[
                 F(c;a,b)= f(c,a,b)K(c;a,b) .
\]
这是对函数核作逐点乘法。因 \(|F h|\le K |h|\) 逐点成立，\(F\) 仍为收缩。\(R(F)\) 在四处逐元介于零和 \(R(K)\) 之间，故具有同一群度。更一般，在 \(F\) 两侧各放若干真空程和模至多一的非负原场词，全部横向作用用固定正空程分开。把各词换成空词，所得完整核逐项支配原插入。四处 \(X_4^a Q_4\) 与 \(Q_4\) 对任意固定 \(a>0\) 的算子范差趋零，所以这种**一件复合插入**的 \(R\) 也逐项受 \(R(K)\) 支配。

从而在 \(s>v\) 的每个规则点，任意 §5.1 的 \(Y_1,Y_2\) 给出
\[
 \boxed{\quad
 \langle Y_1h_{\beta,s},F Y_2h_{\beta,s}\rangle
       =\chi(d)\,\langle Y_1h_{\alpha,s},F Y_2h_{\alpha,s}\rangle
                       \quad\text{按共同星限}.
       \quad}                                                    \tag{GRD23}
\]
先将每只原词和 \(F\) 分别放进宽严格小于 \(\min(s,4)\) 的同带，留独立小位移，所有横接口取正整数热幂。用上段的群度和 GRD15，原词按实虚正负分解即可，再从四处把各项沿其包络宽可用的周长继续。对固定 \(s\)，在各接口用无常数项多项式逼近隔离正热簇，所有算子范数有界。\(F\) 本身不动，夹在它两侧的投影也这样恢复。各个原词可独立平移，用 PSM9–10 在小位移盒作有限 Fourier 插值。两端的时间整数为零，各次位移频率是相邻整数之差除以 \(s\)。令 \(F\) 所在处的位移为零时，左侧从左端恢复标号，右侧从右端恢复标号，即知全部中间动量。故允许任意位置及各处联合标号。若用解析芽作比较，先对大簇使用 PSM §3.1 的压缩迹字延拓，LFD16 在交点去极点，实格仍按整簇读取。

GRD23 允许 \(f\) 逐格依赖整套预定数据。可在指定目标点先选出这套掩膜，再用相对坐标放回四处。每一次解析延拓都保持相应原格的掩膜固定。不要求 \(F\) 在原场可达塔上闭合。这里只比较两侧都是原场可达向量的矩阵元。两只这样的任意 \(F\) 之间若仅有正横程且没有首簇投影，不能从 GRD12 直接把群度相乘。

### 5.3　掩膜全体对应一个迹密度估计

把 \(u_\gamma=Y_1h_{\gamma,s},\ v_\gamma=Y_2h_{\gamma,s}\) 在 \(K\) 所在臂上排成矩形，补臂私变量为 \(w\)，记
\[
      M_\gamma(c;b,a)=\int v_\gamma(c;b,w)
                                 \overline{u_\gamma(c;a,w)}\,dw .
\]
有限格取相应代表。配对 \(K\) 后核的绝对积分有 \(\|u_\gamma\|_2\|v_\gamma\|_2\) 上端，先沿补臂作 Cauchy，再用 \(K\) 的收缩性即可。按差的实虚部正负区域分别选 \(f\)，GRD23 给
\[
       \lim_*\int K(c;a,b)
          \big|M_\beta(c;b,a)-\chi(d)M_\alpha(c;b,a)\big|
                           \,da\,db\,dc=0 .                     \tag{GRD24}
\]
核只支撑在一对私变量同时出现的记录上，不需要给任一条对角线赋值。GRD24 是有权的一范结论，权本身来自四处原列，允许 \(s\) 改变补臂宽度。

取 \(Y_1=Y_2=I,\ s=4\)，再只取依赖 \(c\) 的掩膜。记
\[
 B_\alpha(c)=\operatorname{Tr}((Y_\alpha Y_\alpha^*)^2)/z(c),
 \qquad A_\alpha(c)=\operatorname{Tr}(Z_\alpha^3)/\sqrt{z(c)} .
\]
GRD6、8 中所有误差估计均对 \(0\le f(c)\le1\) 一致。对二列版本取 \(i=j\in I_\alpha\)，由 GRD16 除去非零的 \(|U_{i\alpha}|^2\)。对单列版本取 \(i\in I_\alpha\) 除去 \(U_{i\beta}\)。从而
\[
 \begin{array}{ll}
    \displaystyle\lim_*\int|B_\beta(c)-B_\alpha(c)|\,dc=0
        &\text{二列版本},\\[3pt]
    \displaystyle\lim_*\int|A_\beta(c)-A_\alpha(c)|\,dc=0
        &\text{单列版本}.
 \end{array}                                                     \tag{GRD25}
\]
两式分属各自的轨道，不能在未比较轨道时混用。

### 5.4　原盒可直接核的二列相位

在二列版本中令
\[
     W_g(c;a,b)=\sum_{\substack{i,j\in I\\g_i^{-1}g_j=g}}
                              K_{ij}(c;a,b),\qquad W=\sum_g W_g .
\]
定义 \(\widehat d(c;a,b)\) 为任一使 \(W_g\) 最大的群元，平局按固定次序取。对不同度 \(g_i^{-1}g_j\ne g_k^{-1}g_l\)，
\[
 \lim_*\int z\,\operatorname{Tr}(K_{ij}^* K_{kl})\,dc
     =\sum_{\alpha\in A} b_\alpha U_{i\alpha}\bar U_{j\alpha}
                         \bar U_{k\alpha}U_{l\alpha}
     = R_{ji}(l,k)=0 .                                         \tag{GRD26}
\]
第一步同 GRD6，末步是群度。故不同 \(W_g\) 的加权平方内积趋零。由
\((W-W_{\widehat d})^2\le |G|\sum_{g\ne h}W_gW_h\) 得
\[
             \lim_*\int z\,|W-W_{\widehat d}|^2=0.
\]
于是对本刀有质量的每一对 \(\alpha,\beta=\pi_\chi\alpha\)，单臂约化密度
\(\rho_\gamma=Y_\gamma Y_\gamma^*\) 满足
\[
    \lim_*\int\frac{\big|\rho_\beta(c;a,b)
       -\overline{\chi(\widehat d(c;a,b))}\,\rho_\alpha(c;a,b)
                           \big|^2}{z(c)}\,da\,db\,dc=0 .          \tag{GRD27}
\]
确实 \(Y_\alpha=\sum_{i\in I} U_{i\alpha}Y_i\)，代入 GRD16，主度项的相位相同，其余误差模至多 \(2z(W-W_{\widehat d})\)。这里的共轭来自用 \((a,b)\) 代替 GRD24 的 \((b,a)\)。GRD27 对原盒也可纯由矩阵分次和约化计算核查。它不把 \(\widehat d\) 解释为单个原场样本的读数。
