# 平坦背景上一阶线性项的抵消

本页只计算 [GREEN (480)](GREEN.md) 的有限维算子 \(\mathfrak B\)。在原 Wilson 的价格、单边 Haar 及完整固定墙切片换元下
\[
                            \mathfrak B=0 .                       \tag{481}
\]
结论针对内点渐近式中一次依赖均值的零动量收缩，不涉及非平凡背景的精确有效作用。以下用全格 Fourier 位置平均，低频仅取可积函数，不使用无限行列式。

## 1　按频率定义二阶系数

令 \(Z\) 为 Lie 代数四元组，\(A_i(x)=Z_i\) 为所有正边上的常值场，\(B_\theta(Z)\) 为未乘 \(\beta\) 的 Wilson 面作用 Hessian 对边对数的 Fourier 矩阵。它是有限支撑微分式的符号，定义不需要全格总作用有限。令
\[
   D=(e^{i\theta_l}-1)_l\otimes I_{\mathfrak g},\quad
   \lambda_0=\sum_l|e^{i\theta_l}-1|^2,\quad
   \mathcal H_\theta=\ker D^*,\quad E:\mathcal H_\theta
                                  \longrightarrow \mathfrak g_\mathbb C^4
\]
为随频率变化的等距嵌入。对 \(\theta\ne0\)，用 \(P_\theta(Z)\) 表 [DIRICHLET (261)](../bulk-loop61/DIRICHLET.md) 的顶点导数符号。定义实函数
\[
 \begin{split}
 b_\theta(Z)={}&
   \tfrac12\log\det(E^* B_\theta(Z) E)
       -\sum_l\log j_G(Z_l)
       -\log\left|\det\big(\lambda_0^{-1}D^*P_\theta(Z)\big)\right| .
 \end{split}
\]
每个非零频率只需 \(Z=0\) 的某个邻域，半径允许依频率变化。\(B_\theta(0)|_{\mathcal H_\theta}=\lambda_0 I\)，故该定义有效。密度 \(j_G\) 的常数归一对导数无影响。对于实四元组 \(Z,X\)，有
\[
     \langle X,\mathfrak B Z\rangle
     =\int_{\mathbb T^4} b_\theta''(0)[X,Z]\,
                                             \frac{d^4\theta}{(2\pi)^4}.
                                                                    \tag{482}
\]

下面验证精确系数和可积性。写 \(K_\theta=E(E^*B_\theta(0)E)^{-1}E^*\)。第一项的 Hessian 为
\[
 \tfrac12\operatorname{Tr}\big(
     K_\theta B_\theta''(0)[X,Z]
   - K_\theta B_\theta'(0)[X]K_\theta B_\theta'(0)[Z]\big).
\]
按作用梯度的极化，三次项的第三导数与 \(X\) 配对给 \(2Q\)，四次项的第四导数与 \(X,Z\) 配对给 \(6 M(Z,\cdot,\cdot)\)。因此上式第一份积分是
\(\langle X,3M(Z,\cdot,\cdot):K_\infty\rangle\)，第二份是
\(-\langle X,Q:B(Z)\rangle\)。逐点解释时，先把第一格点的基点定在零，其他基点按相对位移求和。二阶项只需有限个位移。两个三次导数相乘时，由 (398) 同样的常值抵消，\(B_\theta'(0)[Z]=O_Z(|\theta|)\)。故 \(K_\theta B_\theta'(0)[Z]\) 在 \(L^2\)，乘积迹可由 Parseval 积分。等价地，将 \(B_\theta'(0)[Z]\) 的差分作用于一份 \(K_\infty\) 后得到 \(O(U_3)\)，另一份为 \(O(U_2)\)，位置和绝对收敛。这里 \(K_\infty B'(0)[Z]K_\infty\) 的位置核就是 (478) 的 \(B_{ef}(Z)\)。可先在中间用一份光滑低频切除 \(|\theta|<h\) 的 \(K_\theta\) 作验证。其核及一阶差分仍统一由 \(C U_2,C U_3\) 控制，按 (393) 的二进壳求和。再令 \(h\downarrow0\)，在位置侧用 \(U_2U_3\)，在频率侧用局部可积的 \(C|\theta|^{-3}\) 取极限。故不涉及两份裸 \(U_2\) 的临界卷积。

最后一项取二次微分，给
\[
 -\operatorname{ReTr}\left(
      2G_\theta P_{2,\theta}(X,Z)
             -G_\theta P_{1,\theta}(Z)G_\theta P_{1,\theta}(X)\right),
                  \qquad G_\theta=\lambda_0^{-1}D^* .
\]
此处 \(G_\theta=O(|\theta|^{-1})\in L^2\)。按有限支撑乘积和 Parseval，连同单边第二项，恰为
\(-\langle X,J(Z)\rangle\)。这验证 (482)，特别 \(\mathfrak B\) 关于颜色与方向的联合实内积自伴。

## 2　只开一个方向的精确恒等式

取 \(Z\) 仅在方向 \(i\) 非零，将 \(Z_i=t Z_*\) 作为参数。常值联络严格平坦，所有背景面乘积为一。用 \(\mathcal J_t\) 表各边指数的左速度微分，即 \(\dot U U^{-1}=\mathcal J_t\dot A\)。在顶点上定义
\[
                (D_t)_l=e^{i\theta_l}\operatorname{Ad}_{e^{Z_l}}-I.
\]
由顶点旋转的定义，逐频有 \(\mathcal J_t P_\theta(Z)=D_t\)。对边左速度 \(v_l\)，平坦面 \(lm\) 的一阶变化为
\((D_t)_l v_m-(D_t)_m v_l\)，将面四边的有向速度插入共同起点即得。在平坦点二阶作用正是这些变化的平方和。所有出现的颜色算子均为同一个反自伴 \(\operatorname{ad}Z_*\) 的函数。将其复酉对角化，取一个特征值 \(i\gamma\)，记
\[
 \lambda_t=\sum_l |e^{i(\theta_l+t\gamma\mathbf1_{l=i})}-1|^2 .
\]
该颜色上，\(D_t\) 是列向量，\(\mathcal J_t\) 是四维对角矩阵，面作用 Hessian 为
\(\mathcal J_t^*(\lambda_t I-D_t D_t^*)\mathcal J_t\)。
\(\theta\ne0\) 固定时，对足够小的 \(t\) 有 \(\lambda_t>0\)。

令该颜色的 \(E\) 为 \(D^\perp\) 的正交列，\(N=\lambda_0^{-1}D^*P_\theta(Z)\)。比较方阵
\[
          [\,\mathcal J_t E,\ D_t/\sqrt{\lambda_0}\,]
             =\mathcal J_t[\,E,\ P_\theta(Z)/\sqrt{\lambda_0}\,].
\]
右侧行列式模平方为 \(|\det\mathcal J_t|^2|N|^2\)，由最后一列在 \(D/\sqrt{\lambda_0}\) 上的投影得到。左侧按最后一列作正交投影，模平方为
\[
  \frac{\lambda_t}{\lambda_0}
    \det\big(E^*\mathcal J_t^*(I-D_tD_t^*/\lambda_t)\mathcal J_t E\big).
\]
所以在此颜色上，写 \(d=4\)，
\[
 \boxed{\quad
     \det(E^*B_\theta(Z)E)
           =\lambda_t^{\,d-2}\lambda_0
                             |\det\mathcal J_t|^2 |N|^2 .
 \quad}                                                          \tag{483}
\]
各种颜色相乘后，\(|\det\mathcal J_t|\) 按 Haar 体积恰为 \(\prod_l j_G(Z_l)\) 除以零点常数。切片行列式给 \(N\) 的所有颜色积。(483) 因而在 \(b_\theta\) 中消去全部这两种体积项。每个颜色只留下
\[
       \tfrac{d-2}{2}\log\lambda_t
                             +\tfrac12\log\lambda_0
\]
以及不含 \(t\) 的常数。没有忽略穿墙规范的系数，(479) 已将其内点一次系数化成了同一全格表达。

## 3　积分与方向极化

每个颜色在 \(t=0\) 的二次导数是
\(\frac{d-2}{2}\gamma^2\partial_{\theta_i}^2\log\lambda_0\)。
它在 \(\theta=0\) 至多为 \(C_\gamma|\theta|^{-2}\)，四维可积。删去半径 \(r\) 小球后在环面分部积分，边界通量至多为 \(C_\gamma r^2\)，因为一阶导数至多 \(C_\gamma/r\)。故其积分为零。这里先在每个非零频率微分，再对 (482) 积分，没有交换带奇点的任意背景微分和无限体积极限。

对不同坐标方向的混合项，可反射任一坐标轴。反射将该方向的正边对数移位后取负，其他方向只移位。它在边与顶点上都是等距映射，和 \(d_0\) 相容，保面作用及 Haar。给定常值背景和顶点扰动，先作顶点旋转再反射与先反射再旋转相同，故 \(P\) 及 \(N\) 的相应符号也等距共轭。反射后的常值背景仅该方向变号，频率作同一轴反射。于是 (482) 的实二次型在每个方向独立变号下不变，不同方向的混合项为零。单个方向已对任意 \(Z_*\) 证明二次型为零，用自伴性极化即得 (481)。

这项零性依赖 [GREEN](GREEN.md) 中三个贡献的系数。若只固定线性 Coulomb 条件而省去 Haar 或切片行列式，(483) 中的体积因子一般会留下额外二阶项。
