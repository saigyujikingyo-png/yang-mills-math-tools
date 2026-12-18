# 四维过去插值把中心缝的裸面积代价压到对数幂

对紧连通单群和原忠实表示，固定中心元 \(h\)。令 \(n\) 为时间格周期，三空间格周期各至少 \(10\beta\)，\(A_0=n_j n_k\) 为 \(0i\) 电缝的横格面积。任一二次幂 \(2\le W\le\sqrt\beta\)，\(n\ge\max(W+2,\log\beta)\)，都有真实 Wilson 上端
\[
 0\le-\log\frac{Z_h(n)}{Z(n)}
      \le C_h A_0\left[\frac{\beta}{W^2}
                    +(1+\log\beta)^3(1+\log W)\right] .            \tag{100}
\]
下端来自普通中心电扭曲比较。取固定正物理空间三周期、同一十月细化和任一被检测的三轴电角色 \(\chi\)，则
\[
     \boxed{\quad
           -\log(aE_\chi^{\rm phys})
                       \le C_{\bf L}\,D_\chi(1+\log\beta_N)^4 .
             \quad}                                               \tag{101}
\]
这两式加强 [SWEEP (83)–(84)](SWEEP.md)。证明把扭曲同时分散到时间与一根空间轴，在整个二维截面上只付一次单位流的平方能量。用 [PAST](PAST.md) 解决了四维原场参与选取对数时的 Haar 积分。

## 1　单位流

在 \(0i\) 平面取 \(W\times W\) 张正向面组成的方块 \(B\)，面尾点为
\(1\le t\le W,\ 0\le x_i<W\)，首角面为 \(p_0=(1,0)\)。在内部公共边上可取实一上链 \(\alpha\)，满足
\[
 d\alpha=-\mathbf1_{p_0}+W^{-2}\mathbf1_B,\qquad
       \|\alpha\|_\infty\le C,\qquad
         \sum_e|\alpha_e|^2\le C(1+\log W).                       \tag{102}
\]
将首角面上的单位质量逐次由边长 \(r\) 的首角方块均匀分布移到边长 \(2r\) 的首角方块均匀分布，\(r=1,2,\ldots,W/2\) 按二次幂取值。先沿 \(i\) 轴把每个点的一半质量移 \(r\) 步，再沿时间轴同做。沿相邻面中心的每条流跨过唯一一根原边，定符号使接收面旋度增加。每级边流不超过 \(C/r\)，支撑至多 \(Cr^2\) 根边。两级 \(r\le R\) 的内积绝对值至多 \(Cr/R\)，求和给 (102)。把该链平行复制到所有横坐标，不在横边上取值。旋度只有 \(0i\) 分量。各横点也复制 \(p_0,B\)。

## 2　精确保 Haar 的段变换

取 \(l=W+1\)。在时间 \(0,\ldots,l\) 用 [PAST (97)](PAST.md) 选 \(X\)。另取整数一上链 \(\gamma\)，只在 \(x_i=0\) 且 \(t\ge2\) 的正向 \(i\) 边为 1，余处为零。在段中 \(d\gamma=\mathbf1_{p_0}\)，末片为一张平坦中心缝。对 \(\sigma=\pm1\) 在每条正向边 \(e=xy\) 取
\[
           U'_e=h^{\sigma\gamma_e}
                    \exp(\sigma\alpha_e X_x)\,U_e .                \tag{103}
\]
初片与末片均无 \(\alpha\)，故两端为 \(U^0,R^\sigma U^l\)，其中 \(R\) 在一张 \(i\) 缝上乘 \(h\)。同一片的所有正向边，含离片的时间边，均只依赖更早片及辅助数来选择左乘子。初片不动。递推恢复各原片，得到固定端点和辅助数下的保 Haar 双射。若将末片中心平移留在最后一步核中，(103) 在原闭链上的两份作用差满足
\[
                       \mathbf E e^{-\Delta_\sigma}
                        =Z_{h^\sigma}(n)/Z(n)\le1 .
\]
这一步和 [DOUBLE (75)](DOUBLE.md) 同理。作用含裸参数 \(\beta\)。

## 3　面价需要正反合计

固定一张有改动的正向面 \(p\)，设
\[
    b_p=\sum_{e\subset p}|\alpha_e|,\qquad
    D_p=\sum_{xy\subset p}|X_x-\operatorname{Ad}_{U_{xy}}X_y|,
      \qquad r_p=W^{-2}\mathbf1_B(p),\qquad Q_p=q(U_p).
\]
第一项与第二项都只取四根无向边各一次。新面等于 \(H_\sigma U_p\)，其中
\[
       H_\sigma=h^{\sigma\mathbf1_{p_0}(p)}
                           \prod_{j=1}^{4}\exp(\sigma a_j Z_j).
\]
这里 \(a_j\) 是沿面取相应正负号的 \(\alpha\)，\(Z_j\) 为原正边尾点的 \(X\) 沿原面前缀带回面基点。对逆向边用包含该逆边的前缀。若 \(X_*\) 为基点的 \(X\)，则各 \(|Z_j-X_*|\le D_p\)，包括整圈带回的情形。把全部 \(Z_j\) 换成 \(X_*\) 后，
\[
                      H_\sigma^0=\exp(\sigma r_p X_*).
\]
所以有以下统一矩阵估计，
\[
 \|H_\sigma-I\|\le C(r_p+b_p D_p),\qquad
 \|H_++H_--2I\|\le C(r_p^2+b_p^2 D_p).                            \tag{104}
\]
第一式按四项逐一换回。若 \(p\ne p_0\)，为证第二式，比较
\(\prod_j\exp(v a_j Z_j)\) 与 \(\prod_j\exp(v a_j X_*)\)，\(-1\le v\le1\)。二阶导数之差至多 \(C b_p^2 D_p\)。确实，每一项含两个 \(a\) 因子，余下乘子在有界集上 Lipschitz。两端相加时一阶项相消。若 \(p=p_0\)，则 \(b_p\ge1-W^{-2}\ge3/4\)，按第一式证明中的逐项换回同样得到所需误差 \(C b_p^2 D_p\)。

将面价写成归一矩阵弦距平方的一半，展开在 \(U_p-I\) 处，(104) 给
\[
 \begin{split}
 s(H_+U_p)+s(H_-U_p)-2s(U_p)
       &\le C\left[r_p^2+b_p^2(D_p^2+Q_pD_p)\right]\\
       &\le C\left[r_p^2+b_p^2(D_p^2+Q_p^2)\right].
 \end{split}
\]
用 (97)、[FRAME §1](FRAME.md)、\(\sum_p b_p^2\le C A_0(1+\log W)\) 以及 \(\sum_p r_p^2=A_0/W^2\)，
\[
       \mathbf E(\Delta_++\Delta_-)
           \le C\beta A_0[W^{-2}+\eta(1+\log W)] .                 \tag{105}
\]
于是每一符号的正部期望都至多右端加 2，因负部期望各至多 1。由 Jensen 得 (100)。未对原面的相互独立或相关正号作假设。

## 4　电角色

对任一 \(h\) 检测到的 \(\chi_i\)，(103) 有需要的端点及逐路径保 Haar，故 [SMOOTH (66)–(69)](SMOOTH.md) 原样可用。取 \(W\) 为不超过 \(\sqrt\beta\) 的最大二次幂，令 \(C_0 A_0(1+\log\beta)^4\) 支配上节正部期望。以
\[
           N=256 C_*^2 C_0 A_0(1+\log\beta)^4,\qquad
           C_*=\frac{Z(n_0)^2}{Z(2n_0)}
\]
及 \(l=W+1\) 作该处选择，\(n_0\) 在固定正物理时间附近。取检测轴中的最小横面积 \(A_0=D_\chi\) 得 (101)。只在最后把普通无量纲热量 \(C_*\) 取同一物理提取的上端，(100) 完全没有使用该输入。

在 \(\beta_N\asymp\log(1/a)\) 下，裸面积前的损失降到了 \(O((1+\log\log(1/a))^4)\)。仍有完整的裸面积 \(A_0\asymp a^{-2}\)，所以没有推出正物理质量间隙。
