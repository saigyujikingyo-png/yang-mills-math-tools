# 全正时长的实频率约束和有限根表的可检验后果

沿 [Sign S1–2](Sign.md) 与 [#318 B1](../physical-peaklaw318/Below.md) 的同一提取。下文的时间 \(t\) 是先取极限后才变化的正实倍长。写

\[
 g(t)=J_t(u,v)=\sum_{i=1}^r e^{t\eta_i(u,v)}\ge0,\qquad
 J_t(u,v)=\int e^{iuR+vV}\,d\nu_t(R,V).
 \tag{N1}
\]

两条性质同时使用。第一条对每个实 \(u,v\) 成立。只知第二条不能推出第一条。\(r\) 固定有限，根计重数，保持 [#318 Vary](../physical-peaklaw318/Vary.md) 的实系数和连续多重集约定。以下排除的是满足这些前件的极限表候选。

## 1　最大实部处必须留实根，并限制同高共轭对重数

固定实 \(u,v\)，令 \(\rho=\max_i\Re\eta_i\)，\(m_\omega\) 是 \(\rho+i\omega\) 的重数。则
\[
 P(t)=\sum_\omega m_\omega e^{i\omega t}\ge0\quad(t\in\mathbb R),\qquad
 m_0\ge1,\quad m_\omega\le m_0-1\quad(\omega\ne0).
 \tag{N2}
\]
事实上用有限个频率的同时回返，存在 \(t_j\to+\infty\) 使所有 \(e^{i\omega t_j}\to1\)。例如在紧环面取整数步收敛子列再取间距趋无穷的差。于是 \(e^{-\rho(t+t_j)}g(t+t_j)\to P(t)\)。取长区间平均，非负的 \(P\) 满足 \(m_0\ge |m_\omega|\)，非空给出第一项。若 \(n\) 是最小正整数使 \(m_{n\omega}=0\)，逐点
\(1-\cos(n\omega t)\le n^2(1-\cos(\omega t))\)，故
\[
        m_0\le n^2(m_0-m_\omega).
\]
重数为整数，给出严格损失。特别，首实根简单时同高谱只能有这一个根。这里没有排除实部较小的非实根。

## 2　不用跟踪代数分支的判据

令 \(D(z)=\prod_i(z-\eta_i)\)。在实 \(z>\rho\) 上，\(D>0\)，且对任意 \(j\ge0,\ y\in\mathbb R\)
\[
 (-1)^j(\log D)^{(j+1)}(z)
 =\int_0^\infty t^j e^{-zt}g(t)\,dt
 \ge \left|\ j!\sum_i(z+iy-\eta_i)^{-j-1}\right|.
 \tag{N3}
\]
取 \(y=0\) 时等号。对全部阶数的实轴非负检验已经等价于 (N1) 的第一条。给定 \(t_0>0\) 取 \(z_j=(j+1)/t_0\)，把积分乘 \(z_j^{j+1}/j!\)，所得为
\(\sum_i(1-\eta_i/z_j)^{-j-1}\to g(t_0)\)。因此发现负值时存在有限阶、实有理 \(z\) 的严格见证。若在某点已知更粗上界 \(\rho\le C\)，只需搜 \(z>C\)。对多项式根表，导数可按有理函数递推，免去分离重根的条件数。

在有限时间格上也能只用迹。任取 \(t,\alpha>0\)，展开
\[
 \prod_i(1-z e^{t\eta_i})^{-\alpha}=\sum_{n\ge0}H_n z^n,\quad
 H_0=1,\qquad n H_n=\alpha\sum_{j=1}^n J_{jt}(u,v) H_{n-j}.
 \tag{N4}
\]
在 \(z=0\) 取常数为一的分支，由对数微分直接得到。故 \(H_n\) 除了逐点非负，还是正联合测度的 Fourier–Laplace 变换，递推中的乘法对应卷积。归一化用该测度在原点的真总质量。不能把频率相关的最大实部从每个 \(J\) 中扣掉再断言正定。

例如 \(t=t_0/n\)，除以 \((r\alpha)_n/n!\)，得到
\[
 \lim_{n\to\infty}\frac{n!H_n}{(r\alpha)_n}
 =\mathbb E_\theta \exp(t_0\textstyle\sum_i\theta_i\eta_i(u,v))\ge0,
 \qquad\theta\sim\operatorname{Dirichlet}(\alpha,\ldots,\alpha).
 \tag{N5}
\]
\((b)_n\) 是上升阶乘。按各因子的二项式展开及单纯形积分，左端等于
\(\mathbb E_\theta(\sum\theta_i e^{t_0\eta_i/n})^n\) 的极限，紧单纯形上一致收敛。根的对称表达保证在 \(u=0\) 连续，故每个实 \(v\) 的极限依然正定。以上不要求 \(\eta_i\) 实，也不要求存在一个共同特征向量基。

## 3　一组被排除，另一组仍在

[#318 C8](../physical-peaklaw318/ColdLaw.md) 的四份表取 \(v=0\)，\(u^2=2\pi/t\)。当 \(t\downarrow0\) 时真读数趋
\[
 e^{-2\pi}(e^{-4\pi}+e^{\pi/10}-2)<0.
\]
故存在固定正 \(t\) 即违反 (N1)。先固定这样的 \(t\)，再按正紧段结果，无需让 \(t\) 随裸格改变。

把 C8 第二个扩散系数 \(19/20\) 改为 \(7/10\)。置 \(y=tu^2\)。负余弦项只会在 \(y\ge\pi\) 出现，此时 \(e^{3y/10}\ge e^{3\pi/10}>2\)，第二项独自盖住共轭对。在实空间，C8 的第一项及共轭对未改，原密度正性的证明不动。整个表仍有两条非实扩散根。它只展示 (N1) 的逻辑边界，未给出多形状 Wilson 实现。

[整数与有理检查](signcheck.py) 检查滤波节点、(N2) 的有限自相关样本、(N4) 的分数次幂和两组例子的标量符号。Lean 入口只验 [列明的代数式](Audit.lean)。紧极限与实圆换轴仍是纸面论证。
