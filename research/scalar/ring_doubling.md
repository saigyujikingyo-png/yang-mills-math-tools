# 四边 Wilson 环的离散时间 Mehler 极限与全时标量谱权

在 \(SU(2)\) 的一个四边环上，令每条时间面的 Wilson 系数为 \(\beta\)，环内空间面的系数为 \(\Gamma\)，取 \(\beta\to\infty,\ \Gamma/\beta\to r\in(0,\infty)\)。令 \(P=\operatorname{ReTr} U_p/2\)。在无限时间真空中，对中心化的单个 \(P\) 或独立铺法中任意非零的中心化强面加权和，所有传播次数、测量步长及初始时间滤波共同满足
\[
 \sup_{s\ge0,\ b>0,\ n\in\mathbb N_0}J_n(s,b)\longrightarrow 1.
 \tag{1}
\]
这里 \(s=t_0/a_t,\ b=\ell/a_t\)。正整数 \(b\) 给真实离散测量，其他 \(b>0\) 由同一正转移的谱演算定义。在时间、空间系数相等时，首条非真空标量线的单步转移比趋于 \(17-12\sqrt2=0.02943725\ldots\)，其未归一谱权为 \((3/4+o(1))/\beta^2\)。一个铺法中的不同强面可以共顶点，所有跨环磁面的系数取零。这个假设使它们的标量扇区精确分解。本笔记给出的是该有限 Wilson 作用的极限。[差分谱与倍时量的定义](cone_sampling.md) · [四边 Wilson 转移与规范投影](discrete_strong_time.md) · [Wilson 原始作用](https://doi.org/10.1103/PhysRevD.10.2445)

## 用精确时间卷积取极限

施加四角 Gauss 约束之后，物理变量是环 holonomy 的共轭角 \(\theta\in(0,\pi)\)，\(P=\cos\theta\)。以 \(\sqrt{2/\pi}\sin\theta\) 乘类函数，将 Haar 空间等距送入 \(L^2(0,\pi;d\theta)\)。自旋 \((l-1)/2\) 的角色变成 \(e_l=\sqrt{2/\pi}\sin(l\theta)\)，\(l=1,2,\ldots\)。把每条时间卷积除以其平凡表示本征值，磁因子除以每步的 \(e^\Gamma\)，实际对称转移为
\[
 T_\beta=M_\beta D_\beta M_\beta,\qquad
 M_\beta=e^{-\Gamma(1-P)/2},\qquad
 D_\beta e_l=d_l e_l,\qquad d_l=[I_l(\beta)/I_1(\beta)]^4. \tag{2}
\]
每个指数四次方来自四条独立动态边。去掉的常数只改变绝对真空本征值，保持所有谱比与归一化谱权。类角的归一化也可从固定版本的 Wilson 作用和实际迹实现核对。[Wilson 正转移原文](https://doi.org/10.1007/BF01614090) · [单环径向规范约束的独立计算，式 95–96](https://doi.org/10.1103/PhysRevD.109.074501) · [十月公开矩阵作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L20-L33) · [Bonati 的 SU(2) 归一化实迹](https://github.com/claudio-bonati/yang-mills/blob/c402df8d7f2909a60d9cdde948fdaabcefd76fb8/include/su2.h#L613-L616)

取 \(x=\sqrt\beta\,\theta\)，将归一化拉伸后的函数在 \(x\ge\pi\sqrt\beta\) 处延零，在固定半线的 \(L^2(dx)\) 中比较。令 \(h=\beta^{-1/2}\)。整数阶 Bessel Fourier 积分作 \(u=\sqrt\beta\,\theta\) 换元。所得概率密度正比于 \(e^{-\beta(1-\cos(hu))}\mathbf1_{|hu|\le\pi}\)，由 \(e^{-2u^2/\pi^2}\) 控制，并依 \(L^1\) 收敛到标准正态密度。故 \(lh\to k\) 时 \(I_l(\beta)/I_0(\beta)\to e^{-k^2/2}\)，同时 \(I_1/I_0\to1\)。为控制所有 \(l\)，取 \(L=\lceil\sqrt\beta\rceil\)。存在 \(\rho<1\) 使充分大 \(\beta\) 有 \(I_L/I_0\le\rho\)。Turán 不等式使 \(I_{l+1}/I_l\) 随 \(l\) 递减，因而 \(I_l/I_0\le \rho^{\lfloor l/L\rfloor}\)。这给一致可积的 Fourier 尾。[整数阶 Fourier 积分](https://dlmf.nist.gov/10.32.E3) · [Baricz 的 Turán 不等式](https://arxiv.org/abs/1010.3346)

于是由 Riemann 和，在固定 \(x,y>0\) 有
\[
 D_\beta(x,y)=\frac{2h}{\pi}\sum_{l\ge1}d_l\sin(lhx)\sin(lhy)
 \longrightarrow \frac{e^{-(x-y)^2/8}-e^{-(x+y)^2/8}}{\sqrt{8\pi}}.
\]
左边一致有界。由于 \(M_\beta(hx)\le e^{-(r/2)x^2/\pi^2}\) 对充分大 \(\beta\) 成立，可在核两边加任意固定次的多项式权，仍由支配收敛得到 Hilbert–Schmidt 范数收敛。极限为
\[
 T_r=e^{-r x^2/4}\exp(2\partial^2_D)e^{-r x^2/4},\qquad 0<x<\infty ,
 \tag{3}
\]
其中 \(D\) 表示半线端点的 Dirichlet 边界条件。等价地，它是全线高斯核在奇函数子空间的限制。令
\[
 \kappa=\tfrac12\sqrt{r(1+r)},\qquad
 q=(\sqrt{1+r}-\sqrt r)^2,\qquad
 \omega=-\log q=\operatorname{arcosh}(1+2r).
\]
展开全线核，其指数为 \(-(1+2r)(x^2+y^2)/8+xy/4\)，前因子为 \(1/\sqrt{8\pi}\)。利用 \(\sinh\omega=4\kappa\)，Mehler 公式给出 Hermite 模态 \(h_m^\kappa(x)\propto H_m(\sqrt\kappa x)e^{-\kappa x^2/2}\) 的本征值 \(q^{m+1/2}\)。半线只取奇数 \(m=2j+1\)，限制后的函数另乘 \(\sqrt2\) 归一化。设 (2) 的中性本征值从 \(j=0\) 起递减排列，由范数收敛及极限谱线单重，对每个固定 \(j\) 有
\[
 \lambda_j(\beta)\longrightarrow q^{2j+3/2},\qquad
 \lambda_1/\lambda_0\longrightarrow q^2 .                       \tag{4}
\]
可选实本征函数的符号使它们在 \(L^2\) 中也收敛。由 \(\psi_j=T_\beta\psi_j/\lambda_j\) 和以上带权核收敛，固定 \(j\) 的本征函数在任意固定次多项式加权的 \(L^2\) 中同样收敛。[Mehler 公式](https://dlmf.nist.gov/18.18.E28)

## 基本面波动与首条谱线

记 \(p=1-P\)。在拉伸坐标下，\(\beta p\to x^2/2\)，且 \(0\le\beta p\le x^2/2\)。对奇 Hermite 基态，升降关系给
\[
 \tfrac{x^2}{2}h_1^\kappa=(3h_1^\kappa+\sqrt6\,h_3^\kappa)/(4\kappa).
\]
裸面算符及其方差遂具有以下前因子。这里 \(\langle\cdot\rangle_0\) 表示 \(\psi_0\) 的期望。
\[
 \begin{split}
  \beta\langle p\rangle_0&\longrightarrow \frac{3}{2\sqrt{r(1+r)}},\\
  \beta^2\operatorname{Var}_0(P),\quad
  \beta^2|\langle\psi_1,P\psi_0\rangle|^2
    &\longrightarrow A(r)=\frac{3}{2r(1+r)}.                  \tag{5}
 \end{split}
\]
特别地，在 \(r=1\) 时 \(A=3/4\)。记 \(\pi_j=|\langle\psi_j,P\psi_0\rangle|^2/\operatorname{Var}_0(P)\)，\(j\ge1\)，则 \(\pi_1\to1\)。这也是首非真空谱线确实由此标量激发的证明。其每个格点时间步的能量趋于 \(2\omega\)，物理能量则是 \((2\omega+o(1))/a_t\)。若 \(a_t\to0\)，这个独立环模型的标量激发被推向高物理能量。

## 任意短物理步长的高能控制

对真实格点步长 \(b\ge1\)，(4)–(5) 已足够。要将 (1) 扩展到 \(b\downarrow0\) 且 \(s=0\)，还需控制首线以外谱的能量矩。写 \(E_j=-\log(\lambda_j/\lambda_0)\)。以下证明
\[
 \sup_{\beta\ {\rm sufficiently\ large}}\ \sum_{j\ge1}\pi_j e^{E_j}<\infty .
 \tag{6}
\]
在角色基中令 \(J=P\)，即 \((Jf)_l=(f_{l-1}+f_{l+1})/2,\ f_0=0\)。由 Bessel 三项递推以及 \(v_l=I_{l+1}/I_l\) 的单调性，\(v_{l-1}^{-1}-v_l=2l/\beta\) 且
\[
 F((l+1)/\beta)\le v_l\le F(l/\beta),\qquad
 F(z)=\sqrt{1+z^2}-z .
\]
令 \(z=l/\beta,\ u=I_{l-1}/I_l=v_l+2z,\ v=v_l\)。由于 \(|F'|\le1\)，有 \(|u+v-2|\le z^2+2/\beta\)，以及 \(|u-1|\le2z,\ |v-1|\le z+1/\beta\)。将 \(u^4,v^4\) 在 \(1\) 处展开，结合 \(d_l^{1/2}\le C e^{-c l/\sqrt\beta}\)，可得
\[
 \sup_{l\ge1}\sqrt\beta\,\frac{|d_{l-1}-d_{l+1}|}{\sqrt{d_l}}\le C,\qquad
 \sup_{l\ge1}\beta\,\frac{|d_{l-1}+d_{l+1}-2d_l|}{\sqrt{d_l}}\le C.
 \tag{7}
\]
在 \(l=1\) 处沿用 \(d_0=(I_0/I_1)^4\)。第一项取出 \(\sqrt{d_l}\) 后的差由 \(8z(1+2z)^3\) 控制。第二项取出同样因子后由 \(C(1+z)^2(z^2+\beta^{-1})\) 控制。这些多项式乘上述指数尾有界。[Bessel 三项递推](https://dlmf.nist.gov/10.29.E1)

离散乘积公式将 \(D_\beta^{-1/2}\beta(1-J)D_\beta f\) 写成 \(D_\beta^{1/2}\beta(1-J)f\) 加两项。其中一项为 \(f_{l-1}+f_{l+1}\) 乘 (7) 的二阶差分，另一项为 \(f_{l-1}-f_{l+1}\) 乘 (7) 的一阶差分和 \(\sqrt\beta\)，数值系数的绝对值均为 \(1/4\)。余弦 Fourier 系统的 Bessel 不等式给 \(\|(f_{l-1}-f_{l+1})_{l\ge1}\|_2\le2\|\sin\theta\,f\|_2\)。因此
\[
 \|D_\beta^{-1/2}\beta(1-J)D_\beta f\|
 \le C\big(\|\beta(1-P)f\|+\|\sqrt\beta\sin\theta\, f\|+\|f\|\big).
\]
取 \(f=M_\beta\psi_0\)。因 \(\Gamma/\beta\to r>0\)，右侧三个乘子的范数均一致有界，可用 \(\sin^2\theta\le2(1-\cos\theta)\) 直接核对。对 \(T_\beta=M_\beta D_\beta M_\beta\)，其逆二次型为 \(\|T_\beta^{-1/2}g\|=\|D_\beta^{-1/2}M_\beta^{-1}g\|\)，按 \(M_\beta D_\beta^{1/2}\) 的极分解即可验证。基态方程给 \(M_\beta^{-1}\psi_0=D_\beta f/\lambda_0\)。结合 (4)–(5)，对 \(g=\beta(p-\langle p\rangle_0)\psi_0\) 得 \(\|T_\beta^{-1/2}g\|\le C\) 且 \(\|g\|^2\to A(r)>0\)。由谱定理即得 (6)。因 \(E^2\le C e^E\)，还得到
\[
 \sum_{j\ge2}\pi_jE_j\le C\sqrt{1-\pi_1}\longrightarrow0.       \tag{8}
\]

## 所有传播时间的最优常数

给定 \(s\ge0,b>0\)，令 \(W_j=\pi_j e^{-sE_j}(1-e^{-bE_j})\)，\(w_j=W_j/\sum_i W_i\)，\(d_n=\sum_{j\ge1}w_j e^{-nbE_j}\)，\(J_n=d_{2n}/d_n^2\)。这是无限时间真空的正能差分谱。充分大 \(\beta\) 时 \(E_1>0\) 单重且 \(\pi_1>0\)。对每个 \(n\)，\(1\le J_n\le1/w_1\)，其中上界通过 \(d_{2n}\le e^{-nbE_1}d_n\) 及 \(d_n\ge w_1e^{-nbE_1}\) 得到。令 \(n\to\infty\) 恰得 \(1/w_1\)。对 \(E\ge E_1\)，比值 \((1-e^{-bE})/(1-e^{-bE_1})\) 随 \(b\) 递减，在零端的极限为 \(E/E_1\)，还可用 \(t/(e^t-1)\) 的单调性核对。故分别对所有正整数步长及所有正实步长，有精确表达式
\[
 \begin{split}
  \sup_{s\ge0,\ b\in\mathbb N_{>0},\ n}J_n
   &=\frac{\sum_{j\ge1}\pi_j(1-e^{-E_j})}
           {\pi_1(1-e^{-E_1})},\\
  \sup_{s\ge0,\ b>0,\ n}J_n
   &=\frac{\sum_{j\ge1}\pi_j E_j}{\pi_1 E_1}.                  \tag{9}
 \end{split}
\]
两式均由 \(s=0\) 取到相应上确界，第二式另令 \(b\downarrow0\) 并对每个 \(b\) 取长时极限。由 (4)、(5)、(8)，两式右侧均趋于 1。特别地，任给 \(\varepsilon>0\)，所有充分大的 \(\beta\) 及所有物理测量时距都有 \(J_n\le1+\varepsilon\)。对任一给定 \(r\)，本证明的充分大阈值是隐式的。[正差分谱的倍时恒等式](cone_sampling.md)

## 一个独立铺法的体积依赖

取三维偶周期格上由互不共边的强面组成的一个完整铺法，各强面耦合相同，其余空间面作用置零。真空是各环真空的乘积。对任意复系数的非零 \(F=\sum_pc_p(P_p-\langle P\rangle_0)\)，每一项仅激发本环的中性扇区。不同环的激发子空间正交，谱测度恰为 \(\sum_p|c_p|^2\) 倍单环谱。共享顶点的物理 Gauss 投影保持这些向量。故 (9) 对所有体积和此处全部加权和是同一组常数。对固定 \(k\) 个不同环上中心化面的**乘积**，归一谱是 \(k\) 重能量卷积，底能是 \(kE_1\)，底线权为 \(\pi_1^k\)。归一能量一阶矩是 \(k\sum_j\pi_jE_j\)，代入 (9) 仍给全实步长上确界趋于 1。[铺法几何及共享顶点](strong_layers.md)

若允许乘积阶数和体积一起增长，即使真实独立环也有反例。对任何有限 \(\beta>0,\Gamma>0\)，中心化 \(P\psi_0\) 至少含两条正能谱线。证明如下。记 \(v=M_\beta\psi_0,\ u=M_\beta^{-1}\psi_0=D_\beta v/\lambda_0\)。角色基中的 \(e^{\Gamma J/2}\) 矩阵元严格正，这是半线最近邻路径的指数。于是 \(T_\beta\) 在此基底的基态和 \(v_l\) 各分量均可取严格正，且 \(v_l\to0\)。若 \((P-c)\psi_0\) 为某个 \(\lambda>0\) 的本征向量，利用 \(P\) 与 \(M_\beta\) 对易，得到
\[
 D_\beta(J-c)v=(\lambda/\lambda_0)(J-c)D_\beta v.
\]
有无穷多个尾部最大点 \(l-1\)，在它们上 \(v_{l-1}\ge v_l,v_{l+1}\)。用 \(d_{l-1}v_{l-1}\) 除上式第 \(l\) 个分量。因 \(d_l/d_{l-1}\le(\beta/(2l))^4\to0\)，左边趋于零，右边趋于 \(\lambda/(2\lambda_0)>0\)，矛盾。\(T_\beta\) 紧且单射，中心化面波动非零。故充分大但有限的 \(\beta\) 均有 \(0<\pi_1<1\)。取 \(s=0,b=1\)，此 \(k\) 重乘积在 \(n\to\infty\) 的 \(J_n\) 恰为
\[
 \frac{1-(\sum_j\pi_j e^{-E_j})^k}{\pi_1^k(1-e^{-kE_1})}.
\]
固定这样的 \(\beta\) 令 \(k\to\infty\) 即得发散，也可伴随 \(\beta\to\infty\) 选取足够大的 \(k(\beta)\)。在 \(\beta=\Gamma=8,\ k=4096\) 的双精度复算中，单面整数步上确界约 \(1.00151\)，乘积的整数步上确界约 \(401.77\)。这给“任意阶标量乘积上共同的常数”一个直接的 Wilson 反例。

## 数值复核

取 \(r=1\)。表中的本征值比、方差和公式 (9) 的整数步上确界来自有限角色矩阵。数值用于复核前因子与极限方向。

| \(\beta\) | \(\lambda_1/\lambda_0\) | \(\beta^2\operatorname{Var}_0(P)\) | \(\pi_1\) | 整数步 \(\sup J_n\) |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 0.03340609 | 0.78332062 | 0.99853723160 | 1.00151346885 |
| 32 | 0.03026573 | 0.75740703 | 0.99993472077 | 1.00006725675 |
| 128 | 0.02963646 | 0.75180382 | 0.99999619184 | 1.00000392100 |
| 512 | 0.02948659 | 0.75044808 | 0.99999976589 | 1.00000024101 |
| 极限 | 0.02943725 | 0.75000000 | 1 | 1 |

复算中将 \(D_\beta\) 截至 \(L=\lceil9\sqrt\beta+12\rceil\)，删掉的转移算子范数至多 \(d_{L+1}<10^{-15}\)（表中参数）。用 \(D_\beta^{1/2}M_\beta^2D_\beta^{1/2}\) 求非零谱，\(M_\beta^2\) 的第 \(i,j\) 个正弦矩阵元为 \(e^{-\Gamma}[I_{|i-j|}(\Gamma)-I_{i+j}(\Gamma)]\)。插入 \(P\) 对应邻行平均，插入 \(P^2\) 对应再平均一次。另以类角直接积分复核方差与首线矩阵元。实数运算由 SciPy 双精度实现，所列小数未经区间认证。脚本也检验 \(r=1/2,2\)，以及含 \(b=10^{-6}\) 的长程倍时比。[复算脚本](ring_doubling.py)

~~~bash
OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.ring_doubling
~~~

在完整均匀四维 Wilson 作用中，相邻磁面共享动态边，各环获得相同系数的时域物理机制尚不足以延续 (5) 或 (9)。当前问题是证明跨环耦合加入后，对固定物理场词仍有体积和格距一致的低能谱权控制。[四套强面态的残差](surface_residual.md) · [实际局部标量的匹配范围](wall_fields.md)
