# 第 70 轮　固定比例的全图覆盖与规范体积

普通四维 Wilson 原概率，紧连通矩阵群的给定忠实酉表示。四个偶周期 \(l_i\in[m,Am]\)，\(N=\prod_i l_i,\ \tau=\beta^{-1/2},\ \ell=\log(2m)\)。先固定任意有限长宽比上端 \(A\) 和 \(0<K_-\le m\tau\le K_+<\infty\)，再取格极限。对给定 \(D>0\)，[正交代表 (967)](COVER.md) 在原概率至少 \(1-\beta^{-D}\) 上成立。有限个交换图心及角半径可独立于 \(A,K_\pm,D\) 选择。

**主结论可直接用 [ASPECT (987)–(990)](ASPECT.md)。** 给定 \(G_0^*y=0,\ \pi_0 y=0\)，把真实背景 Hessian 的白化坐标写成 \(y=\tau R(x+\eta)\)。先选充分大的八次范数常数 \(M\)，再选充分大的固定 \(B\) 分割 \(\kappa<B/m\) 与其余动量。在
\[
   l_i|b_i|<d_a,\qquad m^2f_b<\epsilon_A,\qquad
           |x|<m^{11/20},\qquad \|P_Hy\|_8<M\tau N^{1/8}
\]
上，单图商去完整共同中心化子后单射，原概率好事件被这些图覆盖。可改限整 \(y\) 的八次范数。真实末列的 Jacobian 与简化版之比为 \(1+O_{a,A,K}(m^{-1})\)，不另乘格点数。全中心根坐标也有单射性，适用不连通及正维中心。[上一轮 (955)](../bulk-nine69/COVER.md) 的小四次球漏失由改变积分域处理。

## 证明入口

* [AXIAL (956)–(961)](AXIAL.md) 给出沿各轴部分和到顶点半阶范数的椭圆估计。[LIFT (962)–(966)](LIFT.md) 从真原概率的矩形周长界选框架，按从细到粗合并同轴段，得到 \(O(\tau\sqrt{m\ell})\) 的轴和控制。
* [COVER (967)–(973)](COVER.md) 在半阶范数直接解规范方程。短环使用真实空间八次平均，长环用轴和。
* [JACOBIAN (974)–(981)](JACOBIAN.md) 只对顶点输入或输出之一要求高频，另一侧由自伴性获得，低低块只读低频场。保留 (980) 的额外凸限制时，整个对数体积可逐场展开到四次，误差 \(O_{a,K}(m^{-1/24}\ell)\)。
* [UNIQUE (982)–(986)](UNIQUE.md) 对环境矩阵配对，中心相位逐轴只付本轴差平方的一半。[ASPECT](ASPECT.md) 给角半径次序、白化和精确换元。
* [BANDS (991)–(996)](BANDS.md) 的多层版允许 \(K=\max(1,m\tau)=o(m^{1/10}/\ell^{3/10})\)，取 \(B=C_B K^2,\ |x|\le C_rB^{3/2}\sqrt{m\ell}\)。保留 (994) 的平滑约束，仍有覆盖、单射和四次体积余项 \(o(1)\)。
* [TRIAL (997)–(1001)](TRIAL.md) 对纯高斯和两种真实二次试变换给出整个低球共用的截断。固定比例主域含 (980) 可得 \(O(e^{-c m})\) 的概率和 Fisher 费用，多层限制为任意预给的多项式精度。

本轮没有把试分布当作原条件分布。高频积分的指数余项、增长的低球维数、极限后对 \(A\) 的精确常数和原物理质量隙仍需分别论证。

## 来源和复算

十月构造的归一按 [第 68 轮 SOURCE §1](../bulk-eight68/SOURCE.md)，用本地固定快照重验 MatrixGroup、Wilson/Law 和 Scale 三份 Lean 源。原格几何取 [RECT](../variance62/RECT.md)、[FOURIER](../variance62/FOURIER.md)、[ASPECT](../spatial-pressure68/ASPECT.md)。原概率采用 [PERIMETER (52)](../spatial-maxwell66/PERIMETER.md)、[联合矩 (J1)–(J3)](../current-audit67/COVER.md)。同轮平行的 [FP](../pressure-ghost70/FP.md) 有独立的全微分界，[INPUT](../pressure-ghost70/INPUT.md) 给条件速度。各页指出所用前序结论。没有新增外部文献依赖，本轮推导未宣称经过 Lean 验证。

本目录冷复算只需 Python 3 和 NumPy。

    OPENBLAS_NUM_THREADS=1 python3 -B check.py

单独复制时可加 --standalone。加 --source-root 及十月提交 3456e5e75cf8d4cd558955a5c7638fba2d68f464 的本地源码根可核验 SHA-256。[check.py](check.py) 核对 46 个连续公式号、相邻链接、9453 个四元数轴区间以及普通和扭转两份 \(SU(2)\) 规范反演。用直接组装的全方阵验证简化列对数公式，并以独立指数级数核到四次。负对照在去掉横向条件后失去自伴性。扭转格六维低块的未过滤范数约 \(0.0769\)，去掉低频系数后小于 \(10^{-12}\)。中心相位测试逼近 \(1/2\)。有限维核验不代替原概率尾和渐近估计。
