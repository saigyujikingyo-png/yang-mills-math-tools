# 树规范和随机端面能把三段 Wilson 桥的迹矩阶数降到多少

在空间 \(6^3\)、\(\beta_t=2.299188\) 的 SU(2) Wilson 格上，若允许最坏端面相关系数有 \(0.02\) 的加性误差、端面平均有 \(1.05\) 的放大因子，用下述证明所需的偶数阶可从 \(523210\) 降至 \(173656\)。有限体积结论对所有有限空间磁耦合及整数块厚 \(b\ge1\) 成立。改进来自端面规范自由以及非负平方在随机端面下的比较。物理厚度上的相关系数数值仍需动力学估计。[三段桥、迹矩和原端面界](annealed_bridge_trace.md) · [同参数确定性复算](annealed_pin_bounds.py)

## 空间生成树可同时压缩端面和截面的秩

设一张连通空间切片有 \(V\) 个点、\(M\) 条无向几何边，各选一个定向。在每一外端固定同一棵生成树、一个根，取根处规范变换为单位，沿树递推把树边置为单位。给定原树边，余下每条弦只受确定的左右平移，故 \(N=M-V+1\) 条弦仍是独立的归一 Haar 变量。三维周期立方格给 \(N=2V+1\)。两个外端可分别作这一步，规范变换由相邻时间边吸收，全部可测切片函数间的最大相关 \(\rho_{x,y}\) 和迹矩 \(H_m(x,y)\) 保持。根处的共同共轭可保留。在原文逐点密度比的端面论证中，只要 \(2N\) 条端弦每条移动至多 \(r\)，即有 \(|\rho_{x,y}-\rho_{x',y'}|\le e^{4\beta_t N r}-1\)。因此原式 (5) 的端面半径和体积指数均可用 \(N\) 取代 \(M\)。[真实 Wilson 面权和规范作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L24-L74)

对原式 (4)，先剥离截面两侧的单切片磁乘子。截断的**一个细间隔的时间面核**在左右各自的空间规范变换下不变，这是中间已经积分的顶点时间链接作左右变量代换的结果。对其左参量置树为单位，得到 \(N\) 条弦的矩阵系数多项式，每条边只含最高权 \(j\le L\) 的表示。规范不变函数限制到树规截面是单射，因此时间面核秩至多 \(d_L^N\)，其中 \(d_L=\sum_{j=0}^L(j+1)^2\)。恢复磁乘子和其余时间段后，算子复合保持这个秩界。截断时仍动了 \(M\) 张时间面，逐点误差仍按 \(M\) 计。用原文的 Poisson 尾 \(h_L\)，Hilbert–Schmidt 平方预算改为

\[
              1+H_1(x,y)\le B_{L,\mathrm{tree}}:=d_L^N(1-h_L)^{-2M}.  \tag{A}
\]

## 随机端面对指定完整路径的影响

记 \(c=\max_{x,y}\rho_{x,y}\)，取实现最大值的一对树规端面。将其中每条弦独立右乘一个在 SU(2) 球面距离 \(r\le\pi/2\) 内均匀 Haar 的四元数，所得端面记为 \(\xi\)，此扰动律记为 \(Q\)。一共扰动 \(T=2N\) 个群变量。半径 \(r\) 的球的 Haar 质量是 \(v(r)=(r-\tfrac12\sin(2r))/\pi\)，故任意好事件占据的原始端面 Haar 质量至少为 \(v(r)^T Q(\mathrm{good})\)。

删去归一化会消去的纯外端磁权。对完整的固定内部路径 \(\gamma\)，记剩余新旧未归一密度之比为 \(L_\xi(\gamma)\)。每条端弦仅进入一张未删去的时间面。对固定的 \(k\) 条路径，把一个端弦的 \(k\) 个因子相乘。若随机四元数为 \((\cos\theta,\,\sin\theta\,\hat n)\)，则这个乘积等于

\[
 \exp\{\beta[a(\cos\theta-1)+\sin\theta\,\hat n\cdot u]\},
 \qquad a^2+|u|^2\le k^2,\qquad \beta=\beta_t.                     \tag{B}
\]

固定其他边后，归一基本迹是所动单位四元数的实线性函数，系数为一个单位四元数。取逆也只作实正交变换。将各路径的系数相加即得 (B)。给定 \(\theta\)，单位方向 \(\hat n\) 在 \(S^2\) 上均匀；方向平均给 \(\sinh z/z\le e^{z^2/6}\)，可逐项使用 \((2n+1)!\ge 6^n n!\) 验证。独立端弦的因子随后相乘。令

\[
 \ell_k=Tr^2 k\beta/2,\qquad h_k=Tr^2(k\beta/2+k^2\beta^2/6).
\]

对任何给定的 \(k\) 条内部路径，从 (B)、\(1-\cos\theta\le r^2/2\) 和径向取平均得到

\[
 e^{-\ell_k}\le {\mathbb E}_Q\prod_{i=1}^{k}L_\xi(\gamma_i)\le e^{h_k}. \tag{C}
\]

下界也可由给定角度后的 Jensen 不等式直接得到。所有路径共用**同一个随机端面**。所以 (C) 可以逐点用于两份或四份路径的未归一积分，允许这些路径间有任意非负测试权。

## 两副本的非负平方比较

若 \(c>0\)，有限格上归一密度核为 Hilbert–Schmidt，故可在最坏端面取实函数 \(f(z),g(w)\)，使其各自中心化、方差为一，且协方差为 \(c\)。令 \(dW_*\) 为在此端面的未归一路径权，\(dW_\xi(\gamma)=L_\xi(\gamma)dW_*(\gamma)\)。对两条路径以 \(\Delta f=f(z_1)-f(z_2)\)、\(\Delta g=g(w_1)-g(w_2)\) 记差。定义

\[
 A_\xi=\int(\Delta f-\Delta g)^2\,dW_\xi^{\otimes2},\qquad
 B_\xi=\int[(\Delta f)^2+(\Delta g)^2]\,dW_\xi^{\otimes2}.
\]

这两个量均非负，且 \(B_\xi>0\)。两个路径配分的公共平方在比值中相消，所以

\[
 1-A_\xi/B_\xi=
 \frac{2\operatorname{Cov}_\xi(f,g)}{\operatorname{Var}_\xi f+\operatorname{Var}_\xi g}
 \le\rho_\xi,\qquad A_*/B_*=1-c.
\]

对 \(A_\xi,B_\xi\) 用 (C) 的 \(k=2\)，对展开为四路径非负积分的 \(B_\xi^2\) 用 \(k=4\)。Fubini 定理给

\[
 \frac{\mathbb E_Q A_\xi}{\mathbb E_Q B_\xi}\le (1-c)e^\Gamma,
 \qquad \frac{\mathbb E_Q B_\xi^2}{(\mathbb E_Q B_\xi)^2}\le e^D,
 \qquad \Gamma=\ell_2+h_2,\quad D=2\ell_2+h_4.                       \tag{D}
\]

在概率 \(dQ_B=B_\xi dQ/\mathbb E_Q B_\xi\) 下，\(A_\xi/B_\xi\) 的均值正是 (D) 首个比值。对它用 Markov 不等式，且对 \(Q_B(E)\) 用 Cauchy–Schwarz，即得

\[
 Q\{\rho_\xi\ge c-\zeta\}\ \ge\ e^{-D}
 \left[1-\frac{(1-c)e^\Gamma}{1-c+\zeta}\right]_+^2,
 \qquad 0<\zeta<1.                                                       \tag{E}
\]

这里始终使用原最坏端面的同一对测试函数。(E) 估计它们在扰动后仍保有指定相关的端面比例。

若选

\[
 r=\min\!\left\{\frac\pi2,
 \sqrt{\frac{\log(1+\zeta/2)}{T(2\beta+2\beta^2/3)}}\right\},
 \qquad p_\zeta=\frac{\zeta^2}{4(1+\zeta)^2(1+\zeta/2)^4},
\]

则 \(\Gamma\le\log(1+\zeta/2)\)、\(D\le4\Gamma\)，从 (E) 得到好端面的 \(Q\) 概率至少为 \(p_\zeta\)。\(\beta=0\) 时取 \(r=\pi/2\)，时间核为常数且 \(c=0\)。另一种选择将分子换为 \(\log(1+\zeta)\)。在 \(c\ge\zeta\) 时，(E) 的方括号至少为 \(1-(1-\zeta)(1+\zeta)=\zeta^2\)，故可取 \(p_\zeta=\zeta^4/(1+\zeta)^4\)。在 \(c<\zeta\) 时下式本身自动满足。由最坏端面附近的好集合质量及原式 (3)，任意偶数 \(m\ge2\) 均有

\[
 \boxed{\displaystyle
 p_\zeta^{1/(2m)}v(r)^{N/m}(c-\zeta)_+
    \le J_m^{1/(2m)}\le B_{L,\mathrm{tree}}^{1/(2m)}c^{1-1/m}.}       \tag{F}
\]

固定正 \(\beta,\zeta\) 而 \(M\) 增大时，随机角半径是 \(N^{-1/2}\) 的量级。原方法逐条取最坏误差，半径是 \(M^{-1}\) 的量级。当 \(M=3V\) 时，(F) 的端面放大因子的对数中，\(M\log M/m\) 的领先系数降为原来的三分之一。若再取 \(\zeta\) 缓慢趋零，要用此界确保迹根与最坏端面的差趋零，充分阶数依然是 \(m\gg M\log(2+M(1+\beta_t))\)。

## 利用 SU(2) Haar 球的径向分布

上面用 (C) 证明的结论，也适用于满足 (C) 的更小预算。给定角度，(B) 的方向平均的对数至多是 \(A_k\theta^2\)。以 \(x=|a|/k\in[0,1]\) 优化，得到

\[
 A_k=\max_{0\le x\le1}\{k\beta x/2+(k\beta)^2(1-x^2)/6\}
 =\begin{cases}k\beta/2,&k\beta\le3/2,\\ (k\beta)^2/6+3/8,&k\beta\ge3/2.\end{cases}
\]

Haar 球的角度密度正比于 \(\sin^2\theta\)。由于 \((\sin\theta/\theta)^2\) 在该区间递减，此密度相对于正比于 \(\theta^2\) 的密度具有递减似然比，故 \(\mathbb E\theta^2\le3r^2/5\)。下界用 Jensen。上界用凸性割线 \(e^{A_k\theta^2}\le1+(\theta^2/r^2)(e^{A_kr^2}-1)\)。于是可在 (C)–(E) 中使用

\[
 \ell_k^{\rm rad}=\tfrac35 T k\beta r^2/2,\qquad
 h_k^{\rm rad}=T\log[1+\tfrac35(e^{A_kr^2}-1)].                         \tag{G}
\]

下表固定 \(M=648,N=433,\beta=2.299188,\zeta=0.02\)。各行给其对应证明中使 \(p^{-1/(2m)}v(r)^{-K/m}\le1.05\) 的最小偶数，前两行取 \(p=1\)，原方法 \(K=M\)，其余 \(K=N\)。最后一行选有理半径 \(r=0.0024796\)，代入 (G) 得 \(\log(1+\zeta)-\Gamma>5.45\times10^{-7}\)。当 \(c\ge\zeta\) 时，可在 (E) 取 \(p=\zeta^4 e^{-D}>1.5054\times10^{-7}\)。

| 端面估计 | 每条边的球半径 | 偶数阶 \(m\) |
| --- | ---: | ---: |
| 原全边逐点界 | \(0.00000332287\) | 523210 |
| 树规逐点界 | \(0.00000497279\) | 338880 |
| 树规随机端面，\(\Gamma\le\log(1+\zeta/2)\) | \(0.00118936\) | 193150 |
| 树规随机端面，\(\Gamma\le\log(1+\zeta)\) | \(0.00167786\) | 184054 |
| 树规随机端面，径向预算 (G) | \(0.00247960\) | 173656 |

这些数字衡量证书覆盖稀有端面的代价。各行采用同一个真实桥积分 \(J_m\)，其各向同性连续轨迹上的上界仍待证明。[确定性复算](annealed_pin_bounds.py) · [原归约的量词与有限截断](annealed_bridge_trace.md)
