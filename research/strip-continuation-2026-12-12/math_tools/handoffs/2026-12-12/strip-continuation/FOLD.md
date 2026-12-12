# 两个对跖电切口的联合高斯电流

本页衔接 [gaussian-currents 的 SHIFT](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d2de7b459e17442f17cd71121e577960bd600c3c/research/gaussian-currents-2026-12-12/math_tools/handoffs/2026-12-12/gaussian-currents/SHIFT.md) 和 [VACUUM](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d2de7b459e17442f17cd71121e577960bd600c3c/research/gaussian-currents-2026-12-12/math_tools/handoffs/2026-12-12/gaussian-currents/VACUUM.md)。下面固定真实普通 \(2n\) 层 Wilson 圆，\(n\ge2\)，有限空间体积，保留完整 Gauss 平均、空间磁权与同一整圆分母。群的酉表示按实归一迹计，允许在紧像上作论证。电参数 \(\beta>0\)。

## 1　折叠与反射

切开 \(0\to1\) 及 \(n\to n+1\) 两个电步，把另一臂反向对齐。记
\(X=(X_1,X_n)\)，\(Y=(X_0,X_{n+1})\)，均为两份完整空间片。两根缝各自先用真正的时间链接作平行移动，再作独立共同的站点 Haar 变换。旧裸场的条件时间键没有改成独立 Haar。等价地，在两切口的 \(PKP\) 内分别给前后片使用独立规范变量，把相对变换留在电因子里。用每个端点的独立规范不变性换元后，相邻电势相乘成为
\[
 d\mathbb P(X,Y)=Z^{-1} e^{\beta X\cdot Y}\,d\nu(X)\,d\nu(Y),\qquad
 \nu(dx_1,dx_n)=\sqrt{W(x_1)W(x_n)}\,
      T^{n-1}(x_1,x_n)\,dx_1dx_n .                                 \tag{23}
\]
这里 \(T=W^{1/2}PKP W^{1/2}\)，\(K(x,y)=e^{\beta x\cdot y}\)，\(Z=\operatorname{Tr}T^{2n}\)。已省略每步相同且在比值中抵消的常数。式 (23) 对分臂规范不变的读数成立。给定 \(X,Y\) 后各臂按原 \(n-1\) 步条件律独立填入。若只接一根缝，余弧在两端间仍有耦合，不能用 (23)。

对一侧平方可积的规范源 \(U\) 设 \(f(X)=E[U\mid X]\)，其反射副本记作 \(\Theta U\)。\(\Theta\) 在时间上交换两臂，并处理链接方向。令
\[
      G_1=\sqrt{\beta}(X+Y)+\xi,\qquad F(g)=E[U\mid G_1=g],
\]
\(\xi\) 为独立标准高斯。给 \(G_1\) 后两臂独立同律。将
\(e^{\beta X\cdot Y}\) 与似然合并，留下的单臂端片律成比例于
\(e^{\sqrt{\beta}g\cdot X-\beta|X|^2/2}\nu(dX)\)。
所以对实源表 \(U_i\)，
\[
     E[(\Theta U_i) U_j]-E[U_i]E[U_j]
       =\operatorname{Cov}(F_i(G_1),F_j(G_1)).                       \tag{24}
\]
复源可分实虚部，或在第一因子取共轭。这个分母是两电缝的键心反射，换到站点反射需要另付换面费用。

## 2　零空间与整表指数费用

对任意 \(0<\theta<1\) 令
\[
 G_\theta=\sqrt{\theta\beta}(X+Y)+\xi_\theta,\quad
 D=\sqrt{(1-\theta)\beta}(X-Y),\quad
 C_i(g)=E[D U_i\mid G_\theta=g].
\]
把 \(G_\theta\) 实现为 \(\sqrt\theta G_1+\sqrt{1-\theta}\xi'\)，其中 \(\xi'\) 独立。由 (23) 条件独立及求导有
\[
             C_i(G_\theta)=\sqrt{1-\theta}\,
                           E[\nabla F_i(G_1)\mid G_\theta].           \tag{25}
\]
若 \(\sum c_i C_i=0\)，对 \(\sum c_i\nabla F_i(g)\,d\Pr_{G_1}(g)\) 作缩放后高斯卷积得到零测度。这是有限向量测度，Fourier 乘子处处非零，故原测度也为零。\(G_1\) 密度处处正，\(\sum c_i F_i\) 光滑，故为常数。反向由 (25) 直接得到。由于 \(\nu\) 紧支撑，Laplace 变换的唯一性进一步给 \(\sum c_i f_i\) 是同一常数。于是
\[
 \ker E[C^*C]=\ker\operatorname{Cov}(F(G_1))
    =\{c:\textstyle\sum c_i f_i(X)\ \text{是常数}\}.                \tag{26}
\]
无需极限假设或时间真空。只看任一端的一组方向，不能单独推出 (26)。

任取读取两缝全部 \(G_\theta\) 的可测有限向量 \(h\)，有
\[
                 E\exp(D\cdot h(G_\theta)-|h(G_\theta)|^2/2)\le1 . \tag{27}
\]
证明按 SHIFT 的两份 Lebesgue 半核，将**两处切口看成一个张量核**。在第一份高斯 \(g\) 取值后，对第二份高斯变量 \(z\) 的两臂分别作 \(z\pm h(g)\) 的平移。同侧内积都是 \(e^{\beta X\cdot X'}\)。用 \(\nu\) 积掉两份臂端后，两个向量的模平方都等于 \(Z\)。它们的内积先对 \(z\) 积分，再对 \(g\) 积分，恰是 (27) 左端乘 \(Z\)。一次 Cauchy 即证。这里无需把跨切口的读数拆成各自一份。

令 \(C\) 为把 \(C_i\) 并列的矩阵。\(h(g)=C(g)c/(1+\|C(g)\|_{\rm op})\) 同时给所有方向统一的次高斯上端 \(e^{\|c\|^2/2}\) 和净响应 \(E[C^*C/(1+\|C\|_{\rm op})]\)，零空间仍为 (26)。也可用点态极分解，对所有 \(\|H(g)\|_{\rm op}\le1\) 的可测矩阵有
\[
     \sup_HE\operatorname{tr}(H^* C)= E\|C\|_* .
\]
每个这种矩阵都可用 \(h=Hc\) 代入 (27)。若要原路径读数，把电流给定原路径做条件平均，方向交叉保持，指数矩由 Jensen 保持上界。两端联合试词覆盖了相距半圆的两个时刻，**不具有单个固定短时间带的支架**。因此不能直接接 COUNT 的物理短带计数。多组不同切口不能重复使用 (27) 而不证明新结算。

## 3　同一投影的可量化余项

取 \(F=F(G_1)\) 为任意实线性组合，\(M(g)=E[\sqrt\beta(X+Y)\mid G_1=g]\)。定义
\[
 V(s)=E\operatorname{Var}(F\mid G_s),\quad
 A_s=E[\nabla F\mid G_s],\quad
 B_s=\operatorname{Cov}(F,M(G_1)\mid G_s).
\]
所有 \(G_s\) 用 (25) 的耦合，只需各自与 \(G_1\) 的联合律。则
\[
       -V'(s)=E\|A_s+B_s\|^2,\qquad V(0)=\operatorname{Var}F,\quad V(1)=0.   \tag{28}
\]
一份直接验算如下。以 \(\phi\) 表示标准高斯密度，\(\rho=\Pr_{G_1}/\phi\) 为密度比。若 \(P_t\) 是 \(e^{-t}=\sqrt s\) 的 Ornstein–Uhlenbeck 半群，则 \(G_s\) 相对高斯的密度和分子分别为 \(P_t\rho,P_t(\rho F)\)。对
\(\int(P_t(\rho F))^2/(P_t\rho)\,d\phi\) 求 \(t\) 导数并分部积分得负二倍条件均值的梯度平方积分。按 \(ds/dt=-2s\) 转换，且 \(\nabla\log\rho=M\)，\(\nabla P_t=e^{-t}P_t\nabla\)，即得 (28)。有限格的紧支撑保证每项在任意紧内区间可由高斯可积函数控制。端点由高斯近似恒等和独立极限得到。

还有一个不需要嵌套后验的计算式。记 \(U\) 为产生此 \(F\) 的原臂源。由 (23) 的交换对称性，
\[
 \begin{split}
 A_s&=\sqrt\beta\,E[(X-Y)U\mid G_s],\\
 A_s+B_s&=\sqrt\beta\,\operatorname{Cov}(U,X+Y\mid G_s),\\
 B_s&=2\sqrt\beta\,\operatorname{Cov}(U,Y\mid G_s).
 \end{split}                                                       \tag{28a}
\]
第二行对 \(E[U\mid G_s]\) 直接求导得到。特别地，误差恰好来自另一侧臂和源在给定当前带噪读数后的剩余相关。它可由同一对臂的条件二矩计算。式中使用两份臂的共同框架，不得对 \(Y\) 追加独立旋转。

取 \(q(s)=E\|B_s\|^2/V(s)\)，分母零时取零，\(q(s)\le\sup_g\|M(g)\|^2\)。Young 不等式及积分因子给每个 \(\alpha>0\)
\[
 V(0)\le (1+\alpha)\int_0^1
       e^{(1+\alpha^{-1})\int_0^s q(r)\,dr}
       \frac{E\|C_F(G_s)\|^2}{1-s}\,ds ,                            \tag{29}
\]
这里 \(C_F\) 取产生 \(F\) 的原臂源按 (25) 计算。确切地，
\(-V'\le(1+\alpha)E\|A_s\|^2+(1+\alpha^{-1})q(s)V(s)\)，移项乘积分因子即可。用整片维数给 \(q\) 粗上端会产生指数代价。截到某个 \(s_*<1\) 时还要加 \(V(s_*)\) 乘同一积分因子。本式解释了 (26) 的单射性为何不保证跨格的定量覆盖。\(B_s\) 是后验均力的条件协方差，不能置零。

## 4　一个完整磁作用的整数检查

取单个空间方格，四条 \(\mathbb Z_2\) 边，普通时间周期四层。电和磁耦合都取 \(\log2\)。磁面记 \(F(x)=\prod_{i=1}^4x_i\)，读原臂 \(F(X_1),F(X_2),F(X_1)F(X_2)\)。按 (23) 用未归一整数权
\(W(x)=2^{1+F(x)}\)，\(K(x,y)=2^{4+x\cdot y}\)。
内部电核在八个偶号变换上求和，外面两缝留实际坐标。因此未除常数的两臂和为 \(\operatorname{Tr}(W K_g)^4/8^2\)，\(K_g\) 是求和核。整数表用同一分母。

逐缝只读该缝的和 \(X_i+Y_i\) 时，将全部 \(3^4\) 种和的四个差坐标都列出。两个响应表分别秩一，合并秩二。允许同时读两处时，设 \(S=(X+Y)/2,\ L=(X-Y)/2\) 共八个坐标，取
\[
 L_1S_2 S_3 S_4,\quad L_5 S_6 S_7 S_8,\quad
 L_1S_2 S_3 S_4 S_5 S_6 S_7 S_8 .
\]
三个原响应在同一整数分母上为
\[
 \begin{pmatrix}
25960815001600&1804861440000&16659405864960\\
1804861440000&25960815001600&16659405864960\\
12081608785920&0&13692489957376
 \end{pmatrix}.
\]
行列式严格非零。真正的带噪读法把 \(S_i\) 换为相应坐标的高斯符号，条件均值为
\(\operatorname{erf}(\sqrt{2\theta\beta})S_i\)。各行只多正倍数，每行电流还原 \(2\sqrt{(1-\theta)\beta}\)。三列向量系数同除 \(\sqrt2\) 确保联合算子范数至多一。取 \(\theta=1/2\) 后归一响应的最小奇异值约 \(0.001279\)，只就该表和该尺度。该小图没有四维连续极限含义。[currents.py](currents.py) 同时检查有符号交叉、原反射 Gram、两份切口的全部单独读法和各自的零空间。
