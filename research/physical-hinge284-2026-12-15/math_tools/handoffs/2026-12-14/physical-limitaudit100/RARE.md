# 无限体积谱尾及极大体积的第一根

沿用 [NEUMANN](NEUMANN.md)、[SMALL](SMALL.md) 的记号，
特别是 \(m=3g_4\lambda_{\min}(C_R)>0,\ K=3h\kappa_4/2\)。
\(R\) 限制到没有共同不动向量的块。对固定 \(\beta\ge1\)，用普通四维周期 Wilson 律
的任一热力学弱极限，\(H\) 为全格协变差平方，记
\[
 N_\beta(E)=\mathbf E\,\operatorname{tr}{\bf1}_{[0,E]}(H)(0,0).
\]
此处按格点计全部颜色，未假设极限律遍历。固定有限内部边的条件积分为连续的
外部函数，有限周期的条件恒等式对柱函数过限即给所需的 Wilson 条件律。
平移不变性和各种固定有限模板的期望不等式也都保留。

**结论三。** 对任意这类极限律的选择，\(\beta\ge1,\ \beta E\to0\) 时有
\[
 \boxed{\quad
       \frac{E^2\log N_\beta(E)}{\log(1/(\beta E))}
                      \longrightarrow -K .\quad}                    \tag{R1}
\]
给定 \(0<\delta<m\)，对充分大 \(\beta\) 及 \(0<\beta E\le m-\delta\)，
令 \(F_\beta(E)=E^{-2}[1+\log_+(1/(\beta E))]\)，则
\[
 c E^2 e^{-C F_\beta(E)}\le N_\beta(E)
                        \le C E^2 e^{-c F_\beta(E)} .                \tag{R2}
\]
此处常数可随 \(\delta\) 变。固定 \(\beta\) 后，
\(\sigma_{\rm ess}(H)=\sigma(H)=[0,16]\) 几乎处处。
这些结论与 [EDGE (E4)](EDGE.md) 和主稿 (20) 的限序不同。

## 1　局部第一根与谱迹

先给出必要的局部化，避免在 Neumann 边界上损失体积常数。
取非零光滑实函数 \(\phi\) 紧支于单位方盒，令 \(L=A/\sqrt E\)。
对所有 \(z\in\mathbb Z^4\)，把 \(\phi_z(x)=\phi((x-z)/L)\) 除以
\((\sum_y\phi(y/L)^2)^{1/2}\)，则
\[
       \sum_z\phi_z(x)^2=1,\qquad
       \sum_z(\phi_z(x)-\phi_z(y))^2\le C_\phi/L^2\quad (x\sim y).
\]
展开每条边的平方可得
\[
         \sum_z \phi_z H\phi_z\preceq H+C/L^2 ,
\]
因为误差为上述平方差之和乘实配对
\(\langle u_x,R(U_{xy})u_y\rangle\)，逐边由端点模方控制。
对 \(a>1\) 固定，称含 \(\operatorname{supp}\phi_z\) 的边长 \(O(L)\) 的平移方盒
在 \(\lambda_1^D\le aE\) 时例外，记 \(b_z\) 为指示。
令 \(W(x)=\sum_z b_z\phi_z(x)^2\)，有
\[
       aE(I-W)\preceq H+C E/A^2 .
\]
取 \(A\) 大到 \(c_a=1-(1+C/A^2)/a>0\)，得到
\(P_E W P_E\succeq c_a P_E\)，其中 \(P_E={\bf1}_{[0,E]}(H)\)。
按 [EDGE §3](EDGE.md) 的平移求和及逐场热核支配，
\[
     c_a N_\beta(E)
       \le\mathbf E[W(0)\operatorname{tr}P_E(0,0)]
       \le C E^2\Pr\{b_0=1\}.
\]
由 [SMALL (S2)](SMALL.md) 得 (R1) 的上极限至多 \(-K/a^2\)，令 \(a\downarrow1\)。

反向取 [ISLAND (I1)](ISLAND.md) 中的 \(0<a<1\)。
取得该事件时有单位向量 \(u\) 支于 \(B\) 且
\(\langle u,Hu\rangle\le (1+a)E/2\)，故
\[
      \sum_{x\in B}\operatorname{tr} P_E(x,x)
                 \ge\langle u,P_Eu\rangle\ge(1-a)/2 .
\]
平移不变性、(I1) 及 Jensen 给 (R1) 下极限至少
\(-3h|\Omega|r_f^2/(2a^2)\)。体积前置因子 \(|B|^{-1}\) 在此极限不计。
放 \(a\uparrow1\)，再取 (S1) 的逼近测试即证。
由 (R1) 在 \(\beta E\) 充分小时取松弛常数可得 (R2)。
其余 \(c_0\le\beta E\le m-\delta\) 上 \(F_\beta(E)\asymp\beta^2\)，
上端由 [EDGE §3](EDGE.md)，下端直接由 (I1) 的固定测试，
此时允许 \(M=m\)。故两个常数可统一。

## 2　整个无限格的谱

固定任意有限边集，所有这些链接距单位元至多 \(\eta>0\) 的事件，
给定外部后有只依赖 \(\beta,\eta\) 和该边集形状的严格正下界。
这是因为群紧，受动面有限且每面 \(0\le s\le2\)，Haar 小球正。
取该边集的无穷多份互不相交的平移，逐次条件化给前 \(k\) 份全失败概率
至多 \((1-c)^k\)。对每一正整数 \(n\)，用边长 \(n\) 及 \(\eta=1/n\)，
可几乎处处选出一列远去且互不相交的近单位盒。
对任意 \(p\)，取 \(e^{ip\cdot x}\) 乘单位颜色和盒内尺度 \(n\) 的光滑截断，
归一后的 \((H-\lambda(p))\) 残差为 \(O(1/n)\)，由逐边截断差和链接误差给出。
先用可数稠密 \(p\) 再用闭性，得到 \([0,16]\) 包含于本质谱。
反向由 \(0\preceq H\preceq16I\)。这一点只用局部有限作用，
适用于任意相应 Wilson Gibbs 律。

## 3　极大但有限的体积

在周期格上测整个周期算子，或在无限场或更大周期场上测 Dirichlet 矩形，
记被测顶点数 \(V\)，令
\[
      W_V=\frac{\log V}{\beta^2}\to\infty,\qquad
      E_V=\sqrt{\frac{K\log W_V}{2\log V}} .
\]
假定被测矩形最短边除以 \(E_V^{-1/2}\) 趋于无穷；
有限母格要能把所用包围盒无绕回地放下。则按重数对任意固定 \(j\)，
\[
                 \boxed{\ \lambda_j(H)/E_V\to1
                                   \quad\text{依概率}.\ }          \tag{R3}
\]
这个结论允许 \(\beta\) 固定，也允许趋无穷。由于 \(\beta E_V\to0\)，
对每个固定 \(t>0\) 有
\[
      (t E_V)^{-2}\log(1/(\beta t E_V))
         =(1+o(1))\frac{\log V}{K t^2}.                             \tag{R4}
\]

取 \(t<1\)，在第 1 节的局部化中取 \(1<a<1/t\)，
使用 \(E=tE_V\)，周期格上将截断平移按周期读出。
若第一根低于 \(E\)，须有至少一只例外盒接触区域。
所需平移数 \(O(V)\)，由 (S2)、(R4) 得总概率至多
\(V^{1-1/(at)^2+o(1)}\to0\)。

取 \(t>1\)，在 (I1) 选固定试验区和 \(a<1\)，使
\(K'=3h|\Omega|r_f^2/(2a^2)< K t^2\)。
以 \(E=t E_V\) 放入互相隔至少三格的 \(c V E^2\) 只包围盒，可向下取整。
数目是 \(V^{1+o(1)}\)。先给定所有候选内部边以外的场。
由 (I1) 的期望界，除了概率 \(O(1/b)\)，至少半数满足
\(\beta\Xi_B\le b L^4\)，取 \(b=\sqrt{\log(1/(\beta E))}\)。
给定这些外部边后所有候选内部条件独立，每只达标盒的成功率至少
\(V^{-K'/(K t^2)+o(1)}\)。因此条件下成功数以趋一概率超过任意固定 \(j\)，
例如用独立 Bernoulli 和的方差不超过均值。
成功区的测试支撑不共边，任意线性组合的商仍低于 \(E\)，给第 \(j\) 根上端。
所用的外部事件只读所有候选的共同外场，因此条件化没有暗中重用内部概率。
这证明了 (R3)。

同一极端逻辑在 \(\log V=o(\beta^2)\) 时会越过 (S2) 的成立范围，
此时应改用 [EDGE (E4)](EDGE.md)。
对 \(\log V/\beta^2\) 趋于严格正的有限数，单李代数伴随的极值曲线见
[RATE (V3)](RATE.md)。
协变格拉普拉斯的上述能级均不等价于 Wilson 规范单态物理转移谱。
