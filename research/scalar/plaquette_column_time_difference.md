# 物理时距作差后，窄时间管外仍能预测多少

沿普通四维周期 \(SU(2)\) Wilson 格的弱裸耦合轨迹，设 \(N_\mu\ge\beta^{1/20}\)，\(Y_i=\beta(1-\operatorname{ReTr}U_{p_i}/2)\)。各 \(p_i\) 是同一空间位置、同一取向的裸磁面在不同时间的拷贝。取固定有限个时刻，两两之间在时间圆上的最短格步数趋于无穷。固定物理圆上彼此不同的物理时刻满足这个条件。

对右侧 \(y\) 边的整条周期时间列作条件积分，并在每个读出时刻也积分该磁面的另外三条边。令 \(\mathcal G\) 为最终外部。对于任意固定复系数 \(b_i\)，有
\[
 \operatorname{Var}\mathbb E\!\left[\sum_i b_iY_i\mid\mathcal G\right]
 \longrightarrow \frac32 w^2\sum_i|b_i|^2 .
 \tag{1}
\]
这里复方差为中心化后的平方模均值。以原来每个时刻只积分磁面四边的同一预测方差为分母，非零系数向量的保留比例趋于 **84.41775674%**。把磁面的四条边全部沿时间延长、积分四条完整周期列，式 (1) 仍成立，保留比例为 **63.17682330%**。正负两项相减即 \(b=(1,-1)\)。这两个比例针对裸磁面的外部预测量，分母保留了两个时刻各自的四边条件积分。[单时刻长列的局部近似及其有理核验](plaquette_response_patch.md) · [完整空间端片上的时间差与质量判据](local_word_midpoint.md)

## 远处的交叉项

记 \(C_{\beta,N}(k)=\operatorname{Cov}(Y_0,Y_k)\)。令 \(A\) 为平衡中心化后的单片乘法探针，\(T\) 为正的普通 Wilson 转移，\(Z=\operatorname{Tr}T^N\)。在
\(\operatorname{Tr}(T^{N-k}A T^k A)/Z\) 中配对 \(\lambda_i\ge\lambda_j>0\)，将 \(x=\lambda_j/\lambda_i\le1\) 的两个方向相加。每对贡献是非负常数乘 \(x^k+x^{N-k}\)。同能量行给非负常数。零本征值行在 \(0<k<N\) 无贡献。因而 \(0\le C_{\beta,N}(k)\le C_{\beta,N}(n)\)，只要 \(1\le n\le\min(k,N-k)\)。固定 \(n\) 的原格局域矩先趋于 \(3c(n)^2/2\)，其中 Maxwell 的单色磁曲率 \(c(n)\to0\)。再取 \(n\to\infty\) 得
\[
 C_{\beta,N}(k)\longrightarrow0\quad\text{只要}\quad
 \min(k,N-k)\longrightarrow\infty .
 \tag{2}
\]
这个论证只对微观归一 \(Y\) 使用局域矩。它也说明中心化后的这个裸探针在任一固定正物理时距上的反射配对趋零。[周期格的局域 Maxwell 矩](equilibrium_curvature.md) · [Lüscher 的 Wilson 正转移构造](https://bib-pubdb1.desy.de/record/396349)

对每个 \(p_i\) 先只积分一个固定深度 \(j\) 的截断管 \(S_{i,j}\)，记其条件均值为 \(\Phi_{i,j}\)。两个截断管相隔足够远时，没有基本面同时触及它们。给定二者并集以外的场，Wilson 密度在两个内部因子化。各自的条件均值仅读本截断管的接触面，于是严格有
\[
 \operatorname{Cov}(\Phi_{i,j},\Phi_{k,j})
       =\operatorname{Cov}(Y_i,Y_k)\qquad(i\ne k).
 \tag{3}
\]
对任意 \(j\)，当细化足够深时 (3) 逐对适用。最初只积分原四边时，同一等式直接给出分母的所有交叉项。[格规范理论的子域积分](https://arxiv.org/abs/hep-lat/0108014)

令 \(P=\mathbb E[\cdot\mid\mathcal G]\)。长管包含每个截断管，故 \(P\Phi_{i,j}=PY_i\)。在单根列的情形，其他读出时刻额外积分的三条边与当前固定截断管及绕行边不相交。将末端沿 \(+z\) 绕行所得的代理仍可由最终外部读出。四根列采用每个末端相同的绕行。由单时刻证明有
\[
 \limsup_{\beta\to\infty}\|(I-P)\Phi_{i,j}\|_2^2
       \le \varepsilon_j,\qquad \varepsilon_j\to0 .
\]
这一步只在固定 \(j\) 的图上作条件高斯比较。正交投影的勾股恒等式给交叉误差
\[
 \operatorname{Cov}(\Phi_{i,j},\Phi_{k,j})-
 \operatorname{Cov}(PY_i,PY_k)=
 \langle(I-P)\Phi_{i,j},(I-P)\Phi_{k,j}\rangle .
\]
右端的绝对值在先细化后至多为 \(\varepsilon_j\)。结合 (2)、(3) 再令 \(j\to\infty\)，得最终外部的不同读出时刻之间协方差也趋于零。

## 对角项与归一

同一个投影误差给
\(\operatorname{Var}\Phi_{i,j}-\operatorname{Var}PY_i=\|(I-P)\Phi_{i,j}\|_2^2\)。
单根完整列取
\[
 w=\frac1{18}\frac{1-(2/5)\,2t_*}{1-(8/45)\,2t_*},
 \qquad t_*=3-2\sqrt2 .
\]
四根完整列取 \(w=1/2-4/\sqrt{77}\)。固定截断管先细化、再增长 \(j\)，两种情况下对角项均趋于 \(3w^2/2\)。只积分各时刻的原四边时有 \(w_0=1/18\)，每个对角项趋于 \(1/216\)。这连同交叉项的极限证明 (1) 和两个保留比例 \((w/w_0)^2\)。对于两时刻之差，分母实际趋于 \(1/108\)。

## 扩到完整空间层后可证明的收缩

沿原调谐取任意 \(0<\alpha<1/640\)，\(w=\lfloor\beta^\alpha\rfloor\)。设最终内部在每个 \(p_i\) 周围都包含半宽 \(w\) 格的完整四维小盒。各读出点同边界有固定正物理距离的全空间时间带满足这个条件。用原平衡壳估计 (9) 的零阶绝对方差上界、条件期望的嵌套性以及 \(L^2\) 三角不等式，得
\[
 \operatorname{Var}\mathbb E\!\left[\sum_i b_iY_i\mid
                    \mathcal G_{\rm far}\right]
    \le C_\alpha\left(\sum_i|b_i|\right)^2\beta^{-8\alpha}.
 \tag{4}
\]
这里上界对包含这些小盒的任意确定内部都成立。结合 (1) 的正分母，在同一原格、同一时距、同一裸差分上，完整时间带的预测方差与四根窄列的预测方差之比趋于零。沿原轨迹 \(a\beta^\alpha\to0\)，这个界已经在物理半宽趋零的小盒上生效。式 (2) 同时给出裸探针的正物理时距配对趋零。对持有非零连续态的重整化词，仍须控制它们自身的归一以及预测方差随物理距离的共同指数。[原格平衡壳的零阶上界](equilibrium_upper.md) · [两壁预测的充分条件](local_word_midpoint.md)

周期六步的自旋链可逐状态核对 (3)、完整外部投影的交叉误差和配对谱核的单调性。保留一个可见自旋副本后，截断条件均值的远时刻交叉积与原两点都等于 \(16/65\)，完整列的交叉误差严格非零。[有理有限模型复核](plaquette_column_time_difference.py)
