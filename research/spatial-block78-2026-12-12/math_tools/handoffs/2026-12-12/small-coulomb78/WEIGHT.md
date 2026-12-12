# 指定中心步的跨根权

取固定 \(N\ge2\)，\(G=SU(N)\) 及一个固定忠实酉表示，度量及 Wilson 单面价按该表示取，角用定义表示读。与 [第 77 轮 RESULT](../small-coulomb77/RESULT.md) 相同，
\[
 h=\beta^{-1/2},\quad 4\le L_i\le L=h^{-o(1)},\quad V=\prod_i L_i,\quad
 \kappa=(h^2/V)^{1/3}.
\]
\(P(L)\) 表常数固定、逐处可变的多项式上界。取以下参数
\[
   r_0=h^{7/15},\quad h_0=h^{3/1000},\quad \eta=h^{2/5},
      \quad \delta=h^{99/100},\quad \sigma=h^{49/50}.              \tag{W1}
\]
固定一轴 \(i\)，记 \(m=L_i,\ M_i=V/m,\ c_i=\sqrt V/(m\sqrt{C_{\rm ad}})\)。
\(\Phi_i\) 是 [AXIS (1)](../spatial-flux76/AXIS.md) 的单个色角贡献。\(E_0\) 为原李代数慢真空。以 \(E_H\) 表给定的固定非负数，预期取主簇李代数 \(\mathfrak{su}(N-1)\) 在原内积下的慢真空。\(N=2\) 取零。本文在需要该项的内域只给权与导数，内域真算子另行处理。

## 1　有选择的计费

令 \(z=\exp(2\pi i/N)I\)。首要目标是第一井到第 \(z\) 井的步。以下兼容从第一井到 \(z^k,\ 1\le k<N\)，置
\[
       n=N-k,\qquad Q=2kn,\qquad
       d(t)=\operatorname{dist}(t,2\pi\mathbb Z).
\]
当 \(k\ne1\)，本页令 \(E_H=0\)。若目标为 \(z^{-1}\) 并需保留 \(E_H\)，只要将 \(k=1\) 的圈权合成 \(g\mapsto g^{-1}\)，全部估计不变。

固定非降光滑函数 \(\gamma\) 在 \([0,1]\) 为零，在 \([2,\infty)\) 为一。取 \(0\le t\le2\pi\)，定义
\[
 \begin{split}
 p(t)&=\frac\kappa Q\{E_0-E_H\gamma(d(t)/h_0)\}
                  +h^{7/10}+\frac{h^{47/50}}{2\sin(t/2)},\\
 w(t)&=\gamma(d(t)/r_0)\sqrt{2(\Phi_i(t)-p(t))}\quad(d(t)>r_0),\\
 w(t)&=0\quad(d(t)\le r_0),\qquad
             \ell(t)=\int_0^t w(u)\,du .
 \end{split}                                                      \tag{W2}
\]
\(p\) 只在远离端点处使用，\(2\sin(t/2)\) 与 \(d(t)\) 可比且穿过 \(\pi\) 时光滑。由 [SHAPE (P2)](../small-coulomb76/SHAPE.md)，\(\Phi_i(t)\ge c d(t)/m\)。在 \(d(t)\ge r_0/4\)，有
\[
  |p|/\Phi_i\le P(L)(h^{2/3}/r_0+h^{47/50}/r_0^2)=o(1).
\]
此处 \(47/50-14/15=1/150>0\)。对任意固定 \(1\le j\le 5\)，
\[
                |\ell^{(j)}(t)|\le P(L)d(t)^{3/2-j}
                         \qquad(0<t<2\pi).                        \tag{W3}
\]
确实，\(\Phi_i\) 在 \(d>0\) 的 \(a\) 阶导数为 \(O(P(L)d^{1-a})\)，\(0\le a\le4\)。零空间动量项可直接用 \(2\operatorname{arsinh}|\sin(t/(2m))|\) 在 \(t=0\) 附近验证，靠近 \(2\pi\) 改用周期性。其余频率格长至少 \(c/L\)，有限次求导只付多项式。常数项界由 Lipschitz 性及端点归零得到。在 \(d\ge r_0/4\) 上 \(p\) 同样满足这些界，两段截断的每个导数分别只在 \(d\) 与相应尺度可比时出现。用链式法则和 \(\Phi_i-p\gtrsim d/m\) 即证 (W3)。

## 2　闭室内的两簇

令 \(x_1\ge\cdots\ge x_N\) 为 \(g\) 的实本征角，按 \(\sum x_a=0,\ x_1-x_N\le2\pi\) 取闭室提升。定义
\[
 \begin{split}
    B_+&=\{1,\ldots,n\},\qquad B_-=\{n+1,\ldots,N\},\\
    \rho(g)&=\max_{a,b}d(x_a-x_b),\qquad
    D(g)=\max_{\pm}\max_{a,b\in B_\pm}d(x_a-x_b),\\
    r(g)&=2 c_i\sum_{a\in B_+,\, b\in B_-}\ell(x_a-x_b),\qquad
    A_i^{(k)}=c_i Q\ell(2\pi).
 \end{split}                                                       \tag{W4}
\]
单点簇的直径为零。闭室坐标是 Lipschitz 的，理由见 [ALCOVE 第 1 节](../small-coulomb77/ALCOVE.md)。这里的 \(r\) 是从全根权和经过中心平移的全根权之差中取出的项。具体地，若
\(R(g)=c_i\sum_{a\ne b}\ell(|x_a-x_b|)\)，由循环移位及 \(\ell(t)+\ell(2\pi-t)=\ell(2\pi)\)，有
\(2r(g)=R(g)-R(z^{-k}g)+A_i^{(k)}\)。
所以 \(0\le r\le A_i^{(k)},\ r(1)=0,\ r(z^k)=A_i^{(k)}\)。
在任一中心 \(z^j\) 处，\(r(z^j)=2c_i\min(j,k)\min(N-j,N-k)\ell(2\pi)\)，\(0\le j<N\)。
\(\rho\le r_0/2\) 时每个实角差均在 (W2) 的某个零斜率段，局部取常值。

令 \(U_i(g)=\sum_{a\ne b}\Phi_i(x_a-x_b)\)，
\(U_\times(g)=2\sum_{a\in B_+,b\in B_-}\Phi_i(x_a-x_b)\)。在简单谱点对每个有序根求导，按
\(\sum_\alpha\alpha\otimes\alpha=C_{\rm ad}I\) 使用 Cauchy，可得
\[
  \frac m{2M_i}\|\nabla r(g)\|^2
       \le \sum_{a\in B_+,b\in B_-}w(x_a-x_b)^2
       \le U_\times(g)+P(L)h^{2/3},\qquad
  U_i-U_\times\ \ge cD/m .                                       \tag{W5}
\]
所有梯度用左侧速度 \(e^{t v}g\)。由 (W3) 亦有
\(\|\nabla r(g)\|\le P(L)\sqrt{\rho(g)}\)，相同的局部 Lipschitz 界由闭室坐标直接成立。第一式中的系数使用 \(m c_i^2 C_{\rm ad}/M_i=1\)。

若 \(\rho>0,\ D\le\rho/4\)，每一跨簇圆角差至少 \(\rho-2D\)。同簇的实角跨度至多 \(D\)。否则某一簇的跨度至少 \(2\pi-D\)，因两簇各占一段连续次序，另一簇的一点必在这段跨度外且距某个极端不超过 \(D\)，与跨簇下端冲突。故两个潜在的跨簇奇壁
\(x_n=x_{n+1}\) 和 \(x_1-x_N=2\pi\) 都不能出现在此区域。

在上述区域且 \(\rho>0\)，\(r\) 有连续左梯度，其局部 Lipschitz 常数至多 \(P(L)/\sqrt\rho\)。确实在角本征基中实角导数为
\[
 q_a=2c_i\sum_{b\in B_-}w(x_a-x_b)\quad(a\in B_+),\qquad
 q_b=-2c_i\sum_{a\in B_+}w(x_a-x_b)\quad(b\in B_-).
\]
由 (W3)，改变排序角表的梯度差不超过 \(P(L)/\sqrt\rho\) 乘角表的变化。同簇内两坐标的差商也有此上界，因为连接两差的线段保持远离 \(0,2\pi\)。跨簇用分子上端 \(P(L)\sqrt\rho\) 和弦分母下端 \(c\rho\)。即
\(|q_a-q_b|\le P(L)|e^{ix_a}-e^{ix_b}|/\sqrt\rho\)。
将两梯度矩阵写在相应两套本征基之间的混合矩阵元，再取平方和，证明梯度 Lipschitz 界。内积改变只给固定比例。重角点处 \(q\) 在该块为常数，以简单谱线段逼近和积分延拓，详见 [ALCOVE 第 3 节](../small-coulomb77/ALCOVE.md)。

## 3　目标方向的 Taylor 参数

现在 \(k=1,\ \rho\ge h_0/5,\ D\le5\eta\)。令 \(n=N-1\)，
\[
        \bar x=n^{-1}\sum_{a<N}x_a,\qquad
        t=\bar x-x_N,\qquad \tau_a=x_a-\bar x.
\]
则 \(d(t)\asymp\rho,\ \max_a|\tau_a|\le5\eta,\ \sum_a\tau_a=0\)。
在此区域不作任何平滑。下面的 \(\partial_t\) 在 \(\tau\) 固定时取，即沿一维中心化方向。由 (W3) 的实变量 Taylor 界，
\[
 \begin{split}
  r(g)&=c_i Q\ell(t)+O(P(L)\eta^2/\sqrt{d(t)}),\\
  \partial_t r(g)&=c_i Q w(t)+O(P(L)\eta^2/d(t)^{3/2}),\\
  \|\nabla_{\mathfrak{su}(n)}r(g)\|&\le P(L)\eta/\sqrt{d(t)} .
 \end{split}                                                       \tag{W6}
\]
前两行一次项因 \(\sum_a\tau_a=0\) 消失。第三行取上面 \(q_a\) 的无迹部分。与跨块方向相应的一阶导数在此本征基中为零。

若顶簇在固定子空间内用无迹 Hermitian 矩阵 \(B\) 表示，非零块为 \(e^{i\bar x}e^{iB}\)，孤立块为 \(e^{ix_N}\)，则
\[
                 r=2c_i\operatorname{Tr}\ell(t I_n+B).
\]
对 \((t,B)\) 的 \(j\) 阶导数，\(1\le j\le5\)，同样有 \(P(L)d(t)^{3/2-j}\) 上界。可先对多项式展开矩阵积，导数在本征基中是按各次序插入方向矩阵、核为阶数 \(j\) 的标量差商。重节点取连续值。差商绝对值至多相应区间内的第 \(j\) 阶导数上端除以 \(j!\)，可逐次积分证明。对光滑 \(\ell\) 先在该紧区间一致多项式逼近其第五导数再积分五次，故相同结论成立。这里仅需固定 \(N\) 的维数常数，并未对顶簇内部的重谱隙取逆。

## 4　端点计费

令
\[
  S_i^{(k)}=c_i Q\int_0^{2\pi}\sqrt{2\Phi_i(t)}\,dt,\qquad
  T_i^*=c_i\int_0^{2\pi}\frac{dt}{\sqrt{2\Phi_i(t)}} .
\]
则
\[
 \begin{split}
 A_i^{(k)}
   &=S_i^{(k)}-\kappa(E_0-E_H)T_i^*
       +O\!\left(P(L)(h^{7/10}+\kappa E_H\sqrt{h_0})\right).
 \end{split}                                                       \tag{W7}
\]
确实 (W2) 在 \(d\ge2r_0\) 一阶展开，端点段费用
\(P(L)(r_0^{3/2}+h^{2/3}\sqrt{r_0})\)，额外一次项
\(P(L)(h^{7/10}+h^{47/50}r_0^{-1/2})\)，二阶余项
\(P(L)(h^{4/3}r_0^{-1/2}+h^{47/25}r_0^{-5/2})\)，与 [第 77 轮 (R2)](../small-coulomb77/RESULT.md) 相同。在 \(d<2h_0\) 处关掉或部分关掉 \(E_H\) 的积分损失至多 \(P(L)\kappa E_H\sqrt{h_0}\)，故 (W7) 的总余项是 \(o(h^{2/3})\)。
