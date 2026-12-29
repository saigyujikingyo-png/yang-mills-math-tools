# 无需学习的部分恰占 \(2D_gV\log\beta\)

同时揭开两缝，沿用 [CENTER](CENTER.md) 的真实裸轨道和 \(G\) 连通的约定。令 \(s>0,\ y=G_s,\ z_s=y/\sqrt s\)，
\(m_s=E[W\mid y]\)，\(C_s=\operatorname{Cov}(W\mid y)\)。
对两份圆号都使用同一个顶点规变群 \(G^{2V}\)，每条标记缝两端的规变相同。记实正交表示的无穷小生成元为 \(A_j\)，\(j=1,\ldots,d\)，取每个顶点的正交李代数基，
\(d=2D_gV\)。定义
\[
    B_z=(A_1 z,\ldots,A_d z),\qquad
    P_s=\text{到 }\operatorname{im}B_{z_s}\text{ 的正交投影}.
\]
这里输出空间是两条缝的**全部实矩阵坐标**。\(P_s\) 完全由报告决定。

## 1　直接消去一整组方向

下列恒等式不含极限。
\[
 B_{z_s}^T m_s=0,\qquad
         (s C_s-I)B_{z_s}=B_{m_s-z_s}.                            \tag{39}
\]
确实，对第 \(j\) 个顶点规变，原 Wilson 作用和定规后的积 Haar 保持不变，只有 (2) 的观测线性项贡献对数导数，
\[
              \sqrt s\langle y,A_j W\rangle
                       =-s\langle A_j z_s,W\rangle .
\]
给报告取后验均值为零，得第一式。后验均值满足 \(m_s(gy)=g m_s(y)\)，对 \(y\) 的 Jacobian 为 \(\sqrt s C_s\)，微分得第二式。特别是两种圆的 \(d_+-d_-\) 也在 \(I-P_s\) 方向上。

以 \(\mathcal G_j\) 表第 \(j\) 个规变在所有原边上的速度，将每一速度乘以下面矩阵的第 \(j\) 列作为向量输出系数
\[
                    s^{-1} B_{z_s}(B_{z_s}^T B_{z_s})^\dagger .
\]
\({}^\dagger\) 为 Moore–Penrose 逆。这组速度之和的 (7) 散度是 **\(-P_s W\)**，因为求导时 \(y\) 固定。为避免任何逆矩要求，可以先在 \(s\ge1\) 使用，并把逆换成加 \(\eta I\) 后的逆，\(\eta\downarrow0\)。输出以 \(|W|\) 支配，平方收敛。若只用 (9)，对无中心李代数，可按 (10) 在固定格逼近该流的散度。式 (12) 用于已经控制导数代价的多项式试流。对有阿贝尔因子的群，这个规变含改变商的方向，不能当成 (9)。

因此对任意预测和其余试流都可作如下替换。用 \(I-P_s\) 乘它们的所有输出，另加上面这一份公共散度，所得残差正好是原残差经 \(I-P_s\) 投影的结果。\(s<1\) 时也可完全不动。给定这笔共同校正后，请求计算的只剩正交补内的平方。没有使用真时间键或真框架来估计 \(P_s\)。

## 2　这个免费消元在原轨道上实际省多少

在 [CENTER (35)](CENTER.md) 的条件下，
\[
 \boxed{\begin{split}
  \int_1^\beta E|P_s(W-m_s)|^2 ds &= d\log\beta+O_G(V),\\
  \int_0^\beta E|(I-P_s)(W-m_s)|^2 ds&=O_G(V),\\
  \int_1^\beta E\|s C_s-P_s\|_{\rm HS}^2\frac{ds}{s}&=O_G(V).
 \end{split}}                                                     \tag{40}
\]
第二行即使在 \(s<1\) 不作消元也成立。此处正交补的总剩余仍按裸空间体积计费。

**低奇异值的计数。** 用两条缝各一侧的整片 \(X_*\)，按缝并列。对每个固定 \(s\ge1\)，
\[
 E\|B_{z_s}-B_{2X_*}\|_{\rm HS}^2\le C_G V/s,\qquad
 E\|B_{m_s-z_s}\|_{\rm HS}^2\le C_G V/s .
\]
确实每个坐标只受两顶点作用，首式由电面矩及噪声方差、\(s\le\beta\)，后式用条件 Jensen 和 \(W-z_s=-N/\sqrt s\)。

对 \(B_{2X_*}\) 只保留第一空间方向的开线边。每条线的速度平方正好为
\(4\sum_{e=xw}|v_x-\operatorname{Ad}X_{*,e} v_w|^2\)。沿线作正交变换去除运输，成为普通开链差分。长 \(L_1\) 线上每色奇异值含零为
\(4\sin(\pi k/(2L_1)),\ 0\le k<L_1\)，由半格余弦基代回可证。增加其余行不降低奇异值。因此对 \(0<\epsilon\le1\)，小于等于 \(2\epsilon\) 的域方向不超过 \(C_G V(\epsilon+L_1^{-1})\)。

记 \(P_{s,\epsilon}\) 为 \(B_{z_s}\) 在输出侧奇异值超过 \(\epsilon\) 的投影。若一个单位向量在 \(B_{z_s}\) 的低段，同时又在 \(B_{2X_*}\) 的大于 \(2\epsilon\) 段，则两算子之差在该向量上至少为 \(\epsilon\)。在交空间取正交基，得
\[
 d-E\operatorname{tr}P_{s,\epsilon}
         \le C_G V(\epsilon+L_1^{-1}+s^{-1}\epsilon^{-2}).
\]
在保留段用 (39) 乘截断右逆，得
\[
 E\|(s C_s-I)P_{s,\epsilon}\|_{\rm HS}^2
          \le C_G V/(s\epsilon^2).
\]
取 \(\epsilon=s^{-1/4}\)，在迹上用 Cauchy，\(C_s\) 非负，故
\[
 E\operatorname{tr}(P_s s C_s)
         \ge d-C_G V(s^{-1/4}+L_1^{-1}).
\]
按 \(ds/s\) 积分，利用 \(\log\beta=O(L_1)\)，得 (40) 首行下端。用 (35) 的总量给首行上端和第二行。上述下端甚至只需要 \(P_{s,s^{-1/4}}\)，保留下来的逆奇异值至多 \(s^{1/4}\)。

**矩阵误差。** 记 \(e(s)=E\operatorname{tr} C_s\)。由 [RANK §1](RANK.md)，\(-e'(s)=E\operatorname{tr}C_s^2\)。故
\[
  \int_1^\beta s E\operatorname{tr}C_s^2\,ds
       \le e(1)+\int_1^\beta e(s)\,ds\le d\log\beta+O_G(V).
\]
用 \(P_s^2=P_s,\ \operatorname{tr}P_s\le d\) 及已证首行下端，展开平方即得末行。这里的算子是给定实际噪声报告的条件协方差，不能据此把每个物理低能态的响应设为零。

## 3　对自选输出维数的两个加强

第一，(22) 的平方根内第一因子可直接用
\[
 \int_0^\beta(1+s)E\operatorname{tr}C_s^2 ds
       \le e(0)+\int_0^\beta e(s)ds\le 2D_g V\log\beta+O_G(V).
\]
与 [CENTER §4](CENTER.md) 的一棵树下端合用，那里 \(\liminf\) 的常数提高到 \(D_g/2\)。若 \(H\) 取两条缝各一侧的两片，(38) 给 \(\liminf\) 至少 \(2D_g\)。这与直接消元的维数相合，但要把剩余的 \(O_G(V)\) 也降到有界，仍须额外的试流。

第二，若 \(H\) 不含任何在标记顶点规变下变化的边，如 \(X_r,\ 2\le r<b\)，则给定 \(H\) 后仍有 (39) 第一式。所以 \(P_s f_s=0\)，其中 \(f_s\) 用 [RANK §1](RANK.md) 的记号。将其中的 \(\Sigma_s\) 上控为 \((I-P_s)C_s(I-P_s)\)。对 \(s\ge1\)，(40) 末行给
\[
       \int_1^\beta(1+s)E\operatorname{tr}\Sigma_s^2 ds
               \le 2\int_1^\beta E\|s C_s-P_s\|_{\rm HS}^2\,ds/s
               \le C_G V .
\]
\(s<1\) 直接用 \(2e(0)\)。因此 (22) 的平方根可换成 \(C_G\sqrt{V\mathcal K}\)；在 (26) 适用的 \(2\le r\le\beta^{1/8-\epsilon}\) 内，第二行加强为
\[
           \frac{\mathcal K}{\log(1+\beta)}
             \ \ge\ c'_\epsilon\frac{V}{r^6\log(1+\beta)} .        \tag{41}
\]
这一步正是利用了给远片以后，两份后验中同一个大方向都消失。若输出子空间本身依赖未报告的真片，上述秩计算仍不适用。

## 4　连共同预测也不用学习的起步值

给出一个由几何和裸参数指定的共同试解，避免把 (40) 的后验均值 \(m_s\) 当成已知。取 [CENTER §3](CENTER.md) 的两片有限网编码。对规变网点、闭合边和行首各用均匀参考质量，其余网点给前点后按该页的高斯型参考转移。两条缝的编码独立。记所得有限概率为 \(q(c)\)，恢复的两片乘二为 \(\widehat W_c\)。该页用的正是这个交叉熵上端，故两只圆各有
\[
 E_b[-\log q(C(X))]+\tfrac\beta2 E_b|W-\widehat W_{C(X)}|^2
                    \le D_g V\log\beta+O_G(V).
\]
定义试报告密度 \(Q\) 为 \(\mathcal N(\sqrt\beta\widehat W_c,I)\) 按 \(q\) 的混合，\(P_b\) 是真实报告。则
\[
 I_b(W;\mathcal Y)+D_{\rm KL}(P_b\Vert Q)
       =E_bD_{\rm KL}(\mathcal N(\sqrt\beta W,I)\Vert Q)
       \le D_g V\log\beta+O_G(V),
\]
只保留与 \(C(X)\) 相等的混合分量即可。用 (35) 扣去首项。取同一个有限和
\[
 h_s(y)=\frac{\sum_c q(c)\widehat W_c
                 e^{-|y-\sqrt s\widehat W_c|^2/2}}
                {\sum_c q(c)e^{-|y-\sqrt s\widehat W_c|^2/2}},
\]
按 [CUT §2](CUT.md) 的两种先验路径计算，得
\(\|d_b-h\|_b^2=2D_{\rm KL}(P_b\Vert Q)=O_G(V)\)。
因此用第 1 节的公共校正及共同预测就有
\[
 \sum_{b=\pm}\int_0^\beta
      E_b|(I-P_s)(W-h_s(G_s))|^2ds=O_G(V).                       \tag{42}
\]
\(s<1\) 也可不投影，\(s\ge1\) 可只用第 2 节的显式截断。该起步值以未经校正的零预测平方
\(\int_0^\beta E_b|W|^2ds=24\beta V+O_G(V)\) 为比较，后式由电面矩即得。对指定无中心李代数，(10) 和报告多项式逼近允许在各固定格用有限字典达到任意附加精度。计算该有限和的成本未必小。剩余的 \(O_G(V)\) 仍是格点体积阶，不能当作 (15) 所需的红外小量。
