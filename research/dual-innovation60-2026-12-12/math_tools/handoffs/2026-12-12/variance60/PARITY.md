# 为什么额外协方差不能并入前两项的统一常数

沿用 [MOMENT](MOMENT.md) 与 [HEAT (21)–(24)](../strip-tilt59/HEAT.md) 的实矩阵环境空间。以下在每个格上给出有界信号与光滑有界读数。令 \(n\to\infty\)，取
\[
    \beta=2\log n+4\log\log n,\quad s_0=1/\beta,\qquad
    S_i=\pm1\quad(1\le i\le n)
\]
相互独立且等概率。定义 \(U=\prod_i S_i\) 和终端标量场
\[
           V(z)=\prod_i\tanh(\beta z_i)
                  = E[U\mid Z_{s_0}=z] .
\]
由 \(Z_s=S+B_s\) 和 Brownian 独立增量，\(R_sV=E[U\mid Z_s]\)。有
\[
 E|V|^2\to1,\qquad s_0 E|\nabla V|^2=o(1),\qquad
 \boxed{\quad \mathcal E(V)\ge
         c\,s_0\frac{\log n}{\log\log n} .\quad}                   \tag{11}
\]
这就排除了所有 \(V\) 上把逆费用统一压到 HEAT (23) 前两项固定倍数的推导。

## 1　单个符号的损失及其乘积

对信噪参数 \(b=1/s\)，单个符号的预测损失为
\[
    e(b)=E\operatorname{sech}^2(b Z_s)
       =\frac{e^{-b/2}}{\sqrt{2\pi b}}
                     \int_{\mathbb R}\frac{e^{-v^2/(2b)}}{\cosh v}\,dv .
\]
确实 \(bZ_s\) 为均值 \(\pm b\)、方差 \(b\) 的等权高斯混合。对 \(b\ge1\)，积分限在 \([-1,1]\) 给固定正下界，去掉指数给有限上界。因此 \(e(b)\asymp b^{-1/2}e^{-b/2}\)。特别
\[
       n e(\beta)\asymp(\log n)^{-5/2},\qquad
       E|V|^2=(1-e(\beta))^n\to1 .
\]
每一阶单坐标导数至多为 \(\beta\operatorname{sech}^2(\beta z_i)\) 的绝对值，故 \(s_0 E|\nabla V|^2\le \beta n e(\beta)\to0\)。

令 \(\delta_n=4\log\log n/\log n,\ s_1=s_0(1+\delta_n)\)，则
\(1/s_1=2\log n-4\log\log n+o(1)\)，故
\(n e(1/s_1)\asymp(\log n)^{3/2}\)。由更多噪声只能降低预测平方，
\[
 \begin{split}
   \langle V,Q V\rangle
       &=\int_{s_0}^\infty(1-e(1/s))^n\,\frac{ds}{s^2}\\
       &\le \frac{\delta_n}{s_0}
                +\frac1{s_1}e^{-c(\log n)^{3/2}}
        \le C\,\frac{\log\log n}{s_0\log n}.
 \end{split}
\]
在 \(\mathcal E(V)\) 的变分中只取 \(u=tV\) 并优化 \(t\)，得到 (11)。同一计算也给 [ADAPTIVE (19)](../strip-tilt59/ADAPTIVE.md) 的积分与终端值间无法在一般信号上无损互换的例子。

## 2　紧群端点及实际 Wilson 标签的边界

用基本 \(SU(2)\) 的单位四元数表示，令 \(e_0,e_1\) 为相互正交的单位实向量。在第 \(i\) 根空间边取
\[
         X_i=(S_i e_0+\sqrt3 e_1)/2,\qquad
         X'_i=(S_i e_0-\sqrt3 e_1)/2 .
\]
二者都是合法的群端点，其和恰为 \(S_i e_0\)。只读取加噪和的 \(e_0\) 坐标，其他方向独立噪声不改变 \(R_s V\)。若希望终端预测本身是某根电差的分量，可另加一边取
\(X_* =U e_1,\ X'_*=-U e_1\)。该边的和恒为零，差沿 \(e_1\) 分量为 \(2U\)。此时 \(m_{s_0,*}=2V e_1\) 正是 HEAT 的真实终端预测。这个读数只依赖其他坐标，故仍可用 ADAPTIVE (20) 先揭示其他全部坐标再给该边计费。连续等分观测与顺序拆分的约束有区别。

在给定有限 \(n\) 的原 Wilson 圆上，所选一条缝的两端、以独立半时间键搬到共同框架后，联合分布相对于端点乘积 Haar 严格为正。固定半时间键时，两张空间片的左右乘都是可逆保 Haar 变换，其余真实原场密度严格为正，积分即可。取包含上述有限个配置的互不相交小邻域，可用一枚辅助二值标签实现如下条件律。对第 \(j\) 个邻域，若原概率为 \(p_j>0\)，在该邻域以概率 \(\min_l p_l/p_j\) 报标签一，其余情形报零。给定标签一，各邻域等权，半时间键的信息也按 ADAPTIVE 第 1 节计入。令邻域半径趋零，给定标签一的端点和收敛到上述离散分布。

此近似能保留 (11) 所需的各项。每个固定格上的 \(V,\nabla V\) 有界连续，\(E|V|^2,E|\nabla V|^2\) 连续。对固定 \(s>s_0\) 的 \(R_sV\)，分子、分母都是紧支撑先验变动下的高斯卷积积分，逐点连续，分母严格为正。由 \(|R_sV|\le1\) 和同一紧支撑给出的可积高斯尾，\(E|R_sV|^2\) 连续。最后用 \(ds/s^2\) 的有限质量作支配收敛，\(\langle V,Q V\rangle\) 也连续。故对每个 \(n\) 可选足够小的半径使 (11) 的变分下界至多少一个固定因子。

这里的标签可依赖整份端点和半时间键，概率可以极小。它排除的是对 ADAPTIVE 所有容许标签值分别提出的统一常数。它没有否定 [BUDGET (25)–(29)](../strip-tilt59/BUDGET.md) 所需的**未发标签**原先验上端，也没有给定标签只由远处两端生成的反例。
