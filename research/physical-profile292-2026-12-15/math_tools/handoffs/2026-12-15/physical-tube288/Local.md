# 不用形状条件的原场局部估计

[Ordinary](../physical-perimeter287/Ordinary.md) 的 O4 在原假设下可用。把除未投影端点外的点规平均 \(P_0\) 放在补弧上，再沿各核移过，使用到的是路径延拓对内部顶点的等变性。两同侧的幂迹比较在 \(P_0\) 平均的扭转闭合路径上逐项进行。省去的端点扭转积分恰对应这些列的联合密度在单位处取值。每列选 \(N/2\) 个棋盘私键，LD3 的单行部分直接给 O4，未用 LD4 或 P2 作循环论证。

本稿的 H1–3 还可去掉 \(N_{\min}\gtrsim\beta\)。只要求各周期至少 \(4b\)，无需周期偶数。以下只处理本稿所需的矩，不声称得到任意长弧或任意交叠清单的 O3。设 \(b\to\infty\)，\(\beta\to\infty\)，\(b\le A\beta\)。

## 1　一层全部电面

单步核写成
\[
  T(X,Y)=w(X)w(Y)\exp(-\beta|X-Y|^2/2).
\]
在这一整步取开弧时间规。\(X,Y\) 是相邻两张片上按真实时间键对齐的全部四元数坐标。记 \(R=PT^{N-1}\)。令 \(\theta\) 是任意同维实向量，\(v=\theta/\beta\)。精确完成平方有
\[
 T(X,Y)e^{\theta\cdot(X-Y)}
  =e^{|\theta|^2/(2\beta)}
       w(X)w(Y)e^{-\beta|(X-v/2)-(Y+v/2)|^2/2}.
\]
取 Euclidean Gaussian 特征
\(u_z(\xi)=e^{\sqrt\beta z\cdot\xi-\beta|z|^2}\)，\(\xi\) 是标准实高斯。右侧去掉首个纯量后是 \(A^*B\)，两端特征分别为 \(w(X)u_{X-v/2}\)、\(w(Y)u_{Y+v/2}\)。同侧 \(A^*A=B^*B=T\) 完全相同。\(R\) 正半定，故以 \(AR^{1/2},BR^{1/2}\) 的 Hilbert–Schmidt 内积作 Cauchy，得到
\[
   E e^{\theta\cdot(X-Y)}\le e^{|\theta|^2/(2\beta)}.              \tag{L1}
\]
这一步没有取未投影迹。单根坐标边的差的模为相应电面的弦距。由 L1，任一原面在任一固定阶 \(q\ge1\) 下满足
\(\||U_p-1|\|_q\le C\sqrt{q/\beta}\)。
用至多 \(Cn\) 张面串成的单位宽矩形就得到 [R1](Rows.md) 以后的全部 \(L^q\) 估计。因 R1 只要 \(O(n/\sqrt\beta)\)，不需单位宽矩形的锐长度因子。

## 2　P2 的二阶部分

在 [Transport](Transport.md) 中 T2、T3、T4 的证明完全独立于 P2。对任一长短边为 \(d\ge c\) 的辅助矩形，\(d\le C_A\beta\)，若 \(d>\beta/40\)，确定界已给弦距二范 \(\le C\sqrt{d/\beta}\)。若 \(d\le\beta/40\)，套用 [Fan](../physical-perimeter287/Fan.md) 的几何分解 P8，仅用其确定性三角和边占用率。把其中每项检验按 T4 估计，得
\[
     \|D\|_2\le C\sum_\nu \sigma_\nu/\sqrt\beta
                       \le C\sqrt{d/\beta}.                        \tag{L2}
\]
Fan 中的 P8 不使用 P2。本稿所有辅助矩形的最长边至多 \(b\) 或 \(o(b)\)，可局部提升。T5 和 T9 的树规估计还可直接由 L1 逐面得到。T7、T8 的换序只用 L2。这解释了为何这些推导不依赖总体积。

## 3　熵尾不需 P2 的四阶部分

[Density](Density.md) 里 P2 的四阶输入也可删掉。设
\[
 J_o=\int(p-k_t)(h)\,|1-h|^2/s^2\,dh .
\]
由 R7 与 R8，在宽矩形下
\[
 E|J_o|\le C_A/\sqrt n.
\]
确实 \( |1-h|^2=2(1-\Re h)\)，故误差只用 \(1-\Re M\) 的非负均值、时长差及 R6 的基本表示余项。窄矩形用 R9 的非负缺口、R5–6 及 \(|b\Gamma_D/\beta-t|\le Cs^2/n\) 同样得此界。由角弦比较，D3 中 \(R_o\le C_A+C|J_o|\)。记 \(d_o=\|p-k_t\|_1\)。先取 \(r=b^{1/768}\)，用 \(d_o=2\int(k_t-p)_+\) 在半径 \(rs\) 球内付 H2，球外只付热核四阶矩。得 \(E d_o\le C_A b^{-1/192}\)。再用
\[
 \int |p-k_t|\,\theta^2/s^2
 \le C |J_o|+C\int(k_t-p)_+\,\theta^2/s^2
 \le C |J_o|+C_A d_o^{1/2},
\]
最后一步对 \((k_t-p)_+\le k_t\) 用 Cauchy。由 D3、\(d_o\le2\)，平均双向熵至多 \(C_A(E|J_o|+E d_o^{1/2})\)。仍得 H3。于是整个证明只需四周期至少 \(4b\)，且允许 \(b/\beta\) 任意趋零。
