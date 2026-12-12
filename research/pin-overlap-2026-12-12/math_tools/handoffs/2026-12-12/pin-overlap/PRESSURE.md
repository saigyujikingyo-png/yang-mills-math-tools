# 最小联合散度的局部压力

采用 [IDENTITY](IDENTITY.md) 的普通 \(SU(2)\) 真圆。固定物理周期、切口长度和源表后，\(a\to0\)，\(\beta/\log(1/a)\to c_*=11/(3\pi^2)\)。每层 \(f_j\) 的上界为 \(M\)。允许 \(M\) 依赖先固定的表与体积。任取只读 \(X_j\) 的非负有界乘法势 \(0\le\chi_j\le 2I\)，可逐边不同。设

\[
 T_j=J_j^*J_j+\chi_j,\qquad v_j=T_j^{-1}D_j f_j.
\]

## 1　不用外加正则项

固定一层，省下标。令 \(\bar J=E[J\mid X]\) 表示将联合散度输出投到 \(X\) 上的算子，它是 \(D\) 的边缘伴随。对任一切场

\[
 \|JV\|^2=\|\bar J V\|^2+E\langle V,\Gamma V\rangle,\qquad
 \Gamma=\beta\,\operatorname{Cov}(\nabla_X S\mid X).
\]

以两个相邻时间片的全部空间边分别按方向及其余两根空间坐标和的奇偶分六色。周期偶且至少四，同色边不共面。给定释放的一色以外全部边，活动边条件独立。四张相邻片互异且对面不共电面。每条活动边在对应的电面力中，其线性配对系数为 \(\sqrt\beta\) 乘相应的 \(V_e\) 经正交搬运。内外侧各一根，时间键保留。活动边的真实条件密度是 \(e^{z\cdot u}\) 乘球 Haar 再归一，\(|z|\le6\beta\)。

对 \(x=t\cdot u,\ |t|=1,\ s=|z|\)，有
\[
             \operatorname{Var}(x)\ge {3\over(4+s)(3+2s)}.
\]
证明只需考察轴向与横向。轴向设 \(t=z/s\)；积分 \(\operatorname{div}(x\nabla x\,e^{sx})\) 得 \(3=4E(1-x^2)+sE[x(1-x^2)]\)。横向的 \(E(1-x^2)\ge3/4\) 是因为轴向二矩在 \(\cosh(sx)\) 倾斜后至少 \(1/4\)。两种情形均有 \(g=E|\nabla x|^2\ge3/(4+s)\)。对加权生成元 \(\mathcal L=\Delta+\nabla(z\cdot u)\cdot\nabla\)，轴向 \(-\mathcal L x=3x-s(1-x^2)\)，故 \(E(\mathcal L x)^2=E[(3+2sx)|\nabla x|^2]\le(3+2s)g\)。横向 \(-\mathcal L x=(3+z\cdot u)x\)，与 \(\nabla x\) 配对求导得 \(E(\mathcal L x)^2=E[(3+z\cdot u)|\nabla x|^2-(z\cdot u)x^2]\le(3+s)g\)。末项按轴向坐标反射非正。用 \(g^2\le\operatorname{Var}(x)E(\mathcal L x)^2\) 即得。零外场直接用球对称。

给定 \(X\) 的条件方差先下控每一个颜色的条件方差，再取六色平均。得到逐点形式

\[
       C:=\Gamma+\chi\succeq\Gamma\succeq
       \kappa_\beta I,\qquad
       \kappa_\beta={\beta\over(4+6\beta)(3+12\beta)}.                 \tag{7}
\]

两个因子来自两侧和六色平均。若仅有一侧可用就减半。此处不要求 \(\Gamma\) 对角。由 \(B^\circ\preceq(1+2/\kappa_\beta)T\) 和 [IDENTITY (5)](IDENTITY.md)，

\[
 \sum_j\|v_j\|^2\le \kappa_\beta^{-1}\sum_j\langle D_j f_j,v_j\rangle
 \le {\kappa_\beta^{-1}(1+2/\kappa_\beta)\over4}\mathcal D .           \tag{8}
\]
在取根以前只需多项式上端。

## 2　标量预解与平方截断

由 \(T=D\bar J+C\) 的二次型分解，最优场等于
\[
       v=C^{-1}Dg,\qquad
       g=(I+\bar J C^{-1}D)^{-1}f,\qquad g=f-\bar Jv.                \tag{9}
\]
固定格是有限维紧流形。边缘密度光滑且严格正，\(C^{-1}\) 有界、严格正，可用弱解定义。以弱解测试得到 \(\bar Jv=f-g\)，再代回场的变分式即得 (9)。本片函数空间上的标量形式 \(E\langle Du,C^{-1}Du\rangle\) 允许实值截断收缩，故预解保正并保常数。也可用 \((g-M)_+\) 作弱测试再取反号。复值取所有实相位，得到 \(|g|\le M\)。没有假设 \(v\) 的逐边最大值受控。

取完整原场上的局部光滑 \(0\le\eta\le1\)，置 \(\phi=E[\eta^2\mid X]\)。条件密度的分母给

\[
 D\phi=2E[\eta D\eta\mid X]-\sqrt\beta\,\operatorname{Cov}(\eta^2,\nabla_X S\mid X).
\]
对第二项用 \(\Gamma\) 支付，条件协方差块半正定给
\[
  |C^{-1/2}D\phi|^2
       \le 8\kappa_\beta^{-1}E[|D\eta|^2\mid X]+2\phi .              \tag{10}
\]
确切地说，协方差项被 \(\operatorname{Var}(\eta^2\mid X)\le E[\eta^4\mid X]\le\phi\) 控制。**不允许在这里除以 \(\phi\) 后仍保留右侧的 \(\phi\)**。取概率 \(p\) 的 Bernoulli 事件，令得分为它自身减均值，协方差的 Schur 比就是 \(p(1-p)\)。再除 \(p\) 得 \(1-p\)。该误差由复算脚本单独检出。

在 (9) 的标量方程用 \(\phi^2g\) 作测试。以
\(2xy\le x^2/2+2y^2\) 控制梯度交叉，得到
\[
 E[\phi^2 |C^{1/2}v|^2]\le
        2M^2 E[\phi^2]+4M^2 E|C^{-1/2}D\phi|^2 .                  \tag{11}
\]
结合 (7)、(10) 即有 \(E\phi^2|v|^2\le C_0 M^2(1+\beta)^2 E(\eta^2+|\nabla\eta|^2)\)（\(\beta\ge2\)），常数不含片边数。

## 3　根选取只付一次四维体积

对每条缝的每根边，以对应格点为中心取同一固定原四维小盒 \(B\)。指标 \(i\) 包括时间层、片侧与边。原场角标 \(v_i\) 是 \(v_j\) 的一根分量，必要时把两端分别计入，重数至多二。设 \(\eta_i\) 是局部作用 \(S_B\) 的光滑截断，在 \(S_B\ge s_1\) 为一、在 \(S_B\le s_0\) 为零，\(4/c_*<s_0<s_1\)。导数有固定上端。先从 (11) 截出这一根的分量，再用全指标 Cauchy，

\[
 \sum_i E\,\eta_i^2 |v_i|^2
  =\sum_i E\,\phi_i |v_i|^2
 \le \left(\sum_i E\,\phi_i^2 |v_{j(i)}|^2\right)^{1/2}
     \left(\sum_i E|v_i|^2\right)^{1/2}.                            \tag{12}
\]
后一项用 (8)，不用重复整片场。前一项平方至多
\(C M^2(1+\beta)^C a^{-4}e^{-\beta s_0}\)，指数衰减。这里用原格压力 \(E e^{\beta S_B}\le\beta^{C_B}\)。独立核查方法如下。穿格点的反射固定两张完整墙，给定后两半条件同分布。沿每轴将当前支撑在下一空层镜像复制，跨度从 \(b\) 到 \(2b+2\)。支撑处于闭半圆时可做条件 Jensen。最终至少 \(c_B L^4\) 个无重叠拷贝，抵消相应作用后余下权至多一。对配分下端把所有边限在半径 \(\beta^{-1/2}\) 的单位球帽中，得 \(-\log Z=O(L^4\log\beta)\)。取相应根即得压力上端。物理长方体各周期的固定比例亦可逐轴计数。

所以对任一固定 \(s_1>4/c_*\)，在 \(S_B\ge s_1\) 上的 \(\sum_i E|v_i|^2\) 指数小。此断言允许总量按 (8) 多项式增长。它在总量有界时蕴含任何弱极限支持在 \(S\le4/c_*=12\pi^2/11\)。用非负面和的可数穷尽即可。本结论只适用于按最优场分量取根的测度。原无权场在整个物理体积上的总作用不受这个常数控制。
