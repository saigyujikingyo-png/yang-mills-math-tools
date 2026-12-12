# 真空扣除后的平坦势　振幅、斜率与统一半凸性

沿 [SPEED](SPEED.md) 的记号，\(m=\min_i L_i,\ L=\max_i L_i,\ V=\prod_i L_i\)，权 \(a_i=\sqrt V/L_i\)。群紧连通简单型，任意空间长宽比。用 [SPECTRAL (1013)–(1014)](../small-flat71/SPECTRAL.md) 的真实标量协变 Laplacian \(\Delta_X=\sum(2-T_i-T_i^*)\)，其中
\(T_i u(v)=\operatorname{Ad}_{X_{v,i}}u(v+e_i)\)。写
\[
 \begin{split}
 \omega(s)&=2\operatorname{arsinh}(\sqrt s/2),\qquad
 \Omega(p)=\omega\left(\sum_i 4\sin^2(p_i/2)\right),\\
 \mathcal D(X)&=\operatorname{Tr}\omega(\Delta_X)-d\sum_p\Omega(p),
 \qquad d=\dim G,\quad p_i=2\pi k_i/L_i,\quad 0\le k_i<L_i .
 \end{split}
\]
这个势规不变且对三轴中心平移不变。所有分支上，均扣除同一个单位背景值。

## 1　各分支实提升

固定 [COMPONENT (1474)](COMPONENT.md) 中的一份 \(A,K\)。在 \(\mathfrak g_{\mathbb C}\) 同时酉对角化 \(\operatorname{Ad}_{A_i}\) 及 \(\operatorname{Ad}_K\)，实相位与实权分别记为 \(\theta_{\nu i}\)、\(\lambda_\nu\)，含重数 \(\nu=1,\ldots,d\)。则
\[
 D_A(x)=\mathcal D(Y(x))=
  \sum_{\nu=1}^d\sum_p
   \left\{\Omega\left(p+\left(
       \frac{\theta_{\nu i}+\lambda_\nu(x_i)}{L_i}
                       \right)_{i=1}^3\right)-\Omega(p)\right\}.
                                                                    \tag{1504}
\]
沿 (1479)，第 \(\nu\) 色方向的常边贡献相移 \(\lambda_\nu(x_i)/L_i\)，最后一缝再贡献绕圈相位 \(\theta_{\nu i}\)。沿轴作一次标量酉换基将末缝角均匀铺开，便得 (1504)。等价地可直接同时对角化三个搬运平移。根与反根都计入，复化不再多乘二。

由 (1013)–(1014)，若 \(B=A\exp x\)，则
\[
 D_A(x)\ \ge\ \frac cL\max_i\|I-\operatorname{Ad}_{B_i}\|_{\rm HS}
                       \ \ge\ 0 .
                                                                    \tag{1505}
\]
平坦时各起点的三根圈仅相差共同共轭，故可将 (1014) 的起点平均去掉。零点恰是所有三圈均在中心的点。由于非单位连通分支与所有这些点紧而不交，这些分支的下端统一为 \(c_G/L\)。

## 2　长宽比无关的上端

对每个分支，在整个实空间 \(\mathfrak a^3\) 上均有
\[
 \boxed{\qquad
 \|D_A\|_\infty\le C V/m^4,\qquad
 \operatorname{Lip}_{a}D_A\le C\sqrt V/m^3,\qquad
       D_A(x)+\frac{C}{2m^2}|x|_a^2\ \text{为凸函数}.
 \qquad}                                                           \tag{1506}
\]
最后一条是分布意义或沿任意直线意义的 Hessian 下界，保留了颜色零模穿过原点的尖点。无需扭转角离开奇异集。

证明。先处理单色的平移动量 \(\delta\in\mathbb R^3\)，记
\(S(\delta)=\sum_p[\Omega(p+\delta)-\Omega(p)]\)。
取光滑径向函数 \(\chi\)，在单位球为一、半径二外为零，令
\(\Omega_{\rm lo}(p)=\chi(mp)\Omega(p)\)，在原点附近定义后以 \(2\pi\) 作各轴周期延拓。剩余记 \(\Omega_{\rm hi}\)。在 \(0<|p|\le1\) 有
\[
 |\partial^j\Omega(p)|\le C_j|p|^{1-j},\qquad
 |\partial^j(\Omega(p)-|p|)|\le C_j |p|^{3-j}
                       \qquad (0\le j\le 6).                        \tag{1507}
\]
由 \(p=r z,\ 1/2\le|z|\le2\) 时
\(\Omega(r z)/r=|z|+r^2 b(r,z)\) 即得，\(b\) 在 \(r=0\) 光滑，来自正平方根在该环带的展开。故低部振幅至多 \(C/m\)，斜率至多 \(C\)，Hessian 从下控制为 \(-Cm I\)。原点外用 (1507) 将 \(|p|\) 的非负 Hessian 分出，截断区二阶项成本至多 \(Cm\)。过原点的直线有一个向上的一阶导数跳跃，保持同一下界。

对任意 \(\delta\)，落入低部支架的网格点数至多
\(C\prod_i(1+L_i/m)\le C V/m^3\)。因此低部的 \(S\) 振幅至多 \(CV/m^4\)，斜率至多 \(CV/m^3\)，二阶下界为 \(-C V/m^2\)。斜率及下界可沿任意有限线段逐段积分，遇原点时只出现非负跃升。若线段退化则结论直接成立。

高部由 (1507) 在三维球壳积分，\(\|D^6\Omega_{\rm hi}\|_1\le C m^2\)。分部积分六次给非零 Fourier 系数上界 \(C m^2|k|^{-6}\)。网格求和只保留 \(k=(L_i n_i)_i,\ n\in\mathbb Z^3\)。零次项在差中抵消，所以对 \(j=0,1,2\)
\[
 \|\partial^j S_{\rm hi}\|_\infty
  \le C V m^2\sum_{0\ne n\in\mathbb Z^3}
                        |(L_i n_i)_i|^{j-6}
  \le C V m^{j-4}.                                                  \tag{1508}
\]
三项绝对收敛。合并高低部后用
\[
 \left|\left(\lambda_\nu(v_i)/L_i\right)_i\right|
                         \le C |v|_a/\sqrt V
\]
给出 (1506)。所用 \(K\) 和权均属固定有限份分支，故常数统一。这个估计也适用于势沿有限仿射商中的任一短直线，或任一绝对连续实提升。未在有折返的商空间上直接提出全局凸性。
