# 在同一原作用上同时放开整条法向空间表

沿用[字符稿](../forward-rank/CHARACTER.md)与[有限圆稿](../forward-rank/CIRCLE.md)的四维普通各向同性 SU(2)，\(\beta\ge2\)，空间三周期为偶数且至少四，偶时间周长 \(2M\ge4\)。取 \(F=(p-\tau_y^2p)/2\)，p 是 yz 面半迹。这里 p 与沿 y 移两格的 p 不共边。记 x 周期为 L，\(\omega^L=1\)，
\[
 \sigma=|1-\omega|/2,\qquad
 \widehat F=L^{-1/2}\sum_{d=0}^{L-1}\omega^d \tau_x^d F .
\]

**原作用结论。** 固定 \(0<\sigma_0\le1\) 和 K 个固定互异非负整数时间 \(t_j\)。每个容得下它们的圆 \(M\ge\max_j t_j\) 上，令 \(g_j(\omega)=E[\widehat F(t_j)\mid X_0,X_M]\)。则
\[
 \left\|\sum_{\sigma\ge\sigma_0,j}c_{\omega j}g_j(\omega)\right\|^2
   \ge b^2\sum_{\sigma\ge\sigma_0,j}|c_{\omega j}|^2,\qquad b>0.       \tag{1}
\]
b 与 L、空间其余长度、时间周长、所用模式数均无关。时间真空成立同一结论。时间真空再令 Z 为这些列的合成，\(A=Z^*Z,\ H=Z^*PZ\)，有
\(H\preceq(1-\eta)A,\ \eta>0\)，常数同样对模式数一致。实空间可以同时用全部 L 个位置，要求每个时刻的系数沿 x 的 Fourier 支撑避开 \(\sigma<\sigma_0\)。模式系数可以随时间独立变化。

这是固定格距、固定时间表的结果。固定非零物理动量在细化时一般有 \(\sigma=O(a)\)，不在共同下端中。没有由此排除物理近零能。

## 1　带符号的循环和，只在两端短段使用逐项小量

在原 x 转移下，若 U、V 是分别只读一个 x 片的有界规范不变函数，则
\[
 c_d=E[\bar U\,\tau_x^d V]=\int y^d\,d\lambda(y),\quad 0\le d\le L,
 \quad y>0,\quad
 \int(1+y^L)\,d|\lambda|\le2\|U\|_\infty\|V\|_\infty=:Q.             \tag{2}
\]
用正转移的两个本征值之比展开，对两个端点分别以矩阵元作 Cauchy 即得。交叉测度可有符号，\(y>1\) 也保留。若 \(\max_d|c_d|\le u\)，取 \(J=\lceil4/\sigma_0\rceil\)，\(m\ge1,\ s=m(J-1)\)，则
\[
 \boxed{\quad
 \left|\sum_{d=0}^{L-1}\omega^d c_d\right|
        \le 2su+2^{-m}Q/\sigma_0 .
 \quad}                                                            \tag{3}
\]
若 \(L\le2s\) 直接求和。否则取 i 为 m 个独立的 \(0,\ldots,J-1\) 均匀数之和，对每个 i 先去掉前后各 i 项，代价至多 \(2su\)。中间部分在 y 上等于
\[
     \frac{(\omega y)^i-(\omega y)^{L-i}}{1-\omega y}.
\]
由 \(|1-\omega y|\ge\sigma(1+y)\)，\(0\le y\le1\) 时
\(\left|\sum_{j<J}(\omega y)^j/J\right|\le2/(J\sigma_0)\le1/2\)。
\(y>1\) 时反序，右端另乘 \(y^{J-1}\)。对第一项及反序的第二项取 i 平均，两者模之和至多 \(2^{-m}(\max(1,y^s)+y^L\max(1,y^{-s}))\)。在 \(y\le1\) 时第二项最坏 \(y^{L-s}\)，可能大于 \(y^L\)。可直接使用
\[
    \frac{1+y^{L-s}}{1+y}\le1\quad(y\le1),\qquad
    \frac{y^s+y^L}{1+y}\le y^L\quad(y\ge1).
\]
因为 \(L-s\ge1\) 且 \(s\le L\)。积分即证。用 \(i=0\) 不作截断也有 \(Q/\sigma_0\) 的上端。特别地 \(\|\widehat F\|^2\le2/\sigma_0\)。

**一张有厚度的词。** 若 U 读 x 片 \(-1,0,1\) 和其中的连接边，且关于中片 x 反射不变，则
\[
       \|\widehat U\|^2\le (3+2/\sigma_0)\|U\|_\infty^2.             \tag{4}
\]
证明时保留 \(d=0,1,L-1\) 三项。其余的 \(d=2,\ldots,L-2\) 是两个相同厚度二的插入，中间自由步数为 \(d-2,L-2-d\)。把两边端片的磁权按半权分到插入，积分内部得自伴算子，故这些项为 \(\int y^{d-2}d\lambda\)，\(\lambda\ge0\)。两端质量 \(\int(1+y^{L-4})d\lambda\le2\|U\|_\infty^2\)。有限几何和与 \(|1-\omega y|\ge\sigma_0(1+y)\) 给 (4)，包括 L=4 时只余一项。真实普通圆的时间方向在这个证明中是 x 片内的周期方向。

## 2　为两种用途分别实现删面权

目标在 \(x=0,t=0\)。X、Y、A 依次代表 \(t=0,1,M\) 片。E 为 X 上目标面四边。令 \(S_-\) 为涉及 E 的全部 13 张或更少的片内磁面和上一时间步四张电面的原作用指数之和。用原 Haar 测度定义
\[
 w^-=\frac{\int e^{S_-(X_E',\text{其余边})}\,dX_E'}{e^{S_-(X_E,\text{其余边})}},
 \qquad
 U^-_\ell=\chi_\ell(p_X)\, w^-/E w^- .
\]
第一项作用包括 x 方向相邻片，故 \(w^-\) 有厚度，不能当作单 x 片函数。固定 X、A 后对负时间臂积分，恰把 \(h_A(X)\) 换成 \(\int h_A(X'_E,X_{E^c})dX'_E\)。因此
\(E[U^-_\ell\mid X,A]=W\chi_\ell(p_X)\)，其中 W 是[原整圆标量归一](../forward-rank/CIRCLE.md)的权。被替换的边只在负时间臂及 X 的整份磁作用中出现。X 的另半份磁权也收入 \(h_A=m(X)T^M(X,A)\)。x 反射保持该比，\(\|U^-_\ell\|_\infty\le(\ell+1)e^{38\beta}\)。据 (4) 和条件期望收缩，
\[
 \|\widehat{W\chi_\ell}\|\le\sqrt{3+2/\sigma_0}(\ell+1)e^{38\beta}.    \tag{5}
\]

另一方面，删掉 \(0\to1\) 正时间步的四个电面，取
\(U^+_\ell=\chi_\ell(p_Y)e^{-S_{+,E}}/E e^{-S_{+,E}}\)。\(S_{+,E}\) 为四张 ty、tz 面的原指数和。这次完全在 x 片内，\(\|U^+_\ell\|_\infty\le(\ell+1)e^{8\beta}\)。令
\[
 H_\ell=E U^+_\ell,\quad
 c_{dj}=E[U^+_\ell\,\tau_x^d F(j)],\quad
 h_\ell=e^{-\beta}(\beta/2)^\ell/\ell!,\quad t=\ell/\beta .
\]
取 \(t\ge68\)。[同 z 切口的正系数和 Jensen](../corner-team/seed15-explore.md)给
\[
 H_\ell\ge h_\ell,\quad
 |c_{dj}|\le (6/5)tH_\ell=:u,\quad
 H_\ell\le(12/5)tH_{\ell-1}.
\]
这里包括 \(d=j=0\)，此项是**删面后**的原目标读数。取
\[
 m=\max(1,\lceil\log_2[2(\ell+1)e^{8\beta}/(\sigma_0 h_\ell)]\rceil),
 \quad s=m(J-1).
\]
于是 (3) 给全部 j 的 Fourier 交叉至多 \((2s+1)u\)。固定 \(\beta,\sigma_0\) 时 \(s=O_{\beta,\sigma_0}(\ell\log\ell)\)。

## 3　首项留有余量

同一 \(\omega\)，取 \(\sum |a_j|=1\)，最早时间为 0，转公共相位令 \(a_0=\alpha>0\)。其他时刻的标号写作 j。把 \(\widehat{W\chi_\ell}\) 与 \(\sum_j a_j g_j\) 配对。L 个平移及两个 \(1/\sqrt L\) 恰约掉。用[删面字符卷积](../forward-rank/CIRCLE.md)处理所有项。唯一需换回的是 \(j=d=0\) 的目标 p，其系数为 \(a_0/2\)。从和中先扣除
\(a_0\rho_\ell^4 E[U^+_\ell p_X]/2\)，再加回
\(a_0(\rho_{\ell-1}^4H_{\ell-1}+\rho_{\ell+1}^4H_{\ell+1})/4\)，其中
\(\rho_\ell=I_{\ell+1}(\beta)/I_1(\beta)\)。故配对的实部除以 \(\rho_\ell^4 H_{\ell-1}\) 至少为
\[
             4\alpha t^4-(2s+2)(72/25)t^2.                        \tag{6}
\]
因为 \(\rho_{\ell-1}/\rho_\ell>2t\)。当 \(\ell\) 足够大时 (6) 严格正。用 (5) 除即可得与所有周期无关的正下端。此步不付空间表长度，也不付尾时间列个数，只用了首系数与系数绝对和的比。

## 4　不含初始时间的表与相对量

需要一致控制一次逆矩，不能对 L 个位置分别用三角不等式。对 \(\widehat F\) 用[原带荷高斯式 (1)–(2)](../../../../scalar/shear_charged_inverse.md)，实虚分拆。各面互不共边，面系数模方和 \(1/2\)。未作径向修正的多仿射延拓在 k 条异边上求导的 Hilbert–Schmidt 模方为 \(4^{k-1}\)，所有同边重复导数为零。于是
\[
 v_{-1}\le v_1+\tfrac18[(1+4/\beta)^4-1]\le
 C_*:=2/\sigma_0+\tfrac18[(1+4/\beta)^4-1].
\]
这里 \(v_j=E\overline{\widehat F(0)}\widehat F(j)\)。实空间反射使两共轭动量的矩相等。本步不引用已撤回的径向同边断言。热圆上 \(x>1\) 的反向比保留在正测度内。将所有指数共同移出 r 后，余多项式 Q 的绝对系数和为 1，故 \(\int x^{-1}|Q|^2d\mu\le C_*\)，因展开后其余时距均在原圆内。由 Jensen，若去公共移位的范数至少 b，则恢复后的范数至少 \(b(b^2/C_*)^r\)。

如此得到每个固定非零系数表在所有相容盒和所选模式上的共同正下端。不同系数组合的范数差由 \(\sqrt{2/\sigma_0}\) 乘系数绝对差之和控制，有限维单位球紧性给出 (1)。对固定空间再取时间真空即可。不同模式由平移对称性正交。

时间真空中，将时间表和加 h 步的表合并去重，\(h\ge1\) 整数。合并表下端记为 \(b_*^2\)。乘 \(1-x^h\) 后的系数合并矩阵由若干不交的路径差分组成，每条至多 K 个顶点系数，两端都要计入，故最小奇异值至少 \(2\sin(\pi/(2K+2))\)。于是
\[
 \frac{\langle Zc,(I-P^h)Zc\rangle}{\|Zc\|^2}
 \ge \frac{4b_*^2\sin^2(\pi/(2K+2))}{2K/\sigma_0}.                   \tag{7}
\]
这里 \(1-x^h\ge(1-x^h)^2\) 只用在真空。此结果允许固定 K 时空间位置数随盒边长一起增长。固定物理时间带的 K 增长与低动量另见[有符号单行](BAND.md)。[有理复算](kernel.py)检验删面归一次序的有限对照、循环和、路径常数及选阶大小，不代替本节的原作用推导。
