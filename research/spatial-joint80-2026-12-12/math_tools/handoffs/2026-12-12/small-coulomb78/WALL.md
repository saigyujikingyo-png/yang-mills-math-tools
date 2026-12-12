# 在两簇相碰处平滑

采用 [WEIGHT](WEIGHT.md) 的闭室角、\(D,\rho,r\) 与所有小量。目标是构造光滑类函数 \(a(g)\)，使跨根权的端点和沿线导数完全不变，同时在另一种中心或闭室的奇壁附近仍有可用余量。下式以
\(b=h^{1/100}\) 计。取 \(\overline\rho=\max(\rho,r_0)\)，则
\[
 \begin{split}
  0\le a\le A_i^{(k)},\qquad
    & a(g)=r(g)\quad\text{若 }D(g)\le\rho(g)/20,\\
    & a=r\quad\text{在 }\{\rho\le r_0/2\},\\
  \|\nabla a\|&\le P(L)\sqrt{\rho},\qquad
       \|\nabla^2a\|\le P(L)b^{-1}/\sqrt{\overline\rho},\\
  \frac m{2M_i}\|\nabla a(g)\|^2
        &\le U_i(g)-cD(g)/m+P(L)h^{2/3}.
 \end{split}                                                       \tag{W8}
\]
最后一式的 \(c>0\) 可比 (W5) 小。对 \(D\le \rho/20\) 可直接使用 (W5) 中未放宽的跨根导数表达式。

## 1　变半径平均

令
\[
       R(g)=\Big(\sum_{a,b=1}^N|e^{ix_a}-e^{ix_b}|^2\Big)^{1/2}
            =\{2(N^2-|\operatorname{Tr}g|^2)\}^{1/2}.
\]
迹在定义表示中取。\(R\asymp\rho\)，在中心外光滑，\(\|\nabla R\|\le C,\ \|\nabla^2 R\|\le C/\rho\)。可将它看成 \(\|\operatorname{Ad}g-I\|_{\rm HS}\)，因而这里仅是范数在原点外的微分界。

取一个共轭不变光滑概率密度 \(\nu(v)\,dv\)，支于李代数开单位球。对充分小的常数或参数 \(u>0\)，定义
\[
       {\cal J}_u f(g)=\int f(e^{uR(g)v}g)\nu(v)\,dv .
\]
它保持类函数。中心外的积分核对 \(g\) 光滑，一、二阶导数的总变差至多 \(C/(u\rho)\)、\(C/(u\rho)^2\)。为核对，将积分变量换为 \(y=e^{uR(g)v}g\)，相对概率 Haar 的密度是
\[
   (u R)^{-d_G}\nu(\log(yg^{-1})/(uR))/j(\log(yg^{-1})),\qquad
   d_G=\dim SU(N),
\]
其中 \(j\) 是指数图的概率 Haar 密度。核只支于测地半径 \(uR\) 的球，球上对数及其前两阶导数有标准局部界，\(j\) 正且光滑。由 \(R\) 的导数界直接微分得上述两项。任一正阶导数对常数积分为零，故可在此处将 \(f(y)\) 换成 \(f(y)-f(g)\)。

取固定的光滑截断 \(\xi\) 把 \(D/\rho\le 1/12\) 送零，\(D/\rho\ge1/8\) 送一，中间在 \([0,1]\) 内。令
\[
        B={\cal J}_{u_*}(\xi(D/\rho))
\]
其中固定 \(u_*>0\) 足够小。\(D,\rho\) 都是全局 Lipschitz 的，故可令
\(B=0\) 在 \(D/\rho\le1/20\)，\(B=1\) 在 \(D/\rho\ge1/6\)。中心外 \(\|\nabla^jB\|\le C\rho^{-j}\) 对 \(j=1,2\)。定义
\[
           a=(1-B)r+B\,{\cal J}_b r .                              \tag{W9}
\]
在中心按 \(a=r\) 延拓。若 \(\rho\le r_0/2\)，则 (W9) 中所有点的圆角径都小于 \(r_0\)，连续小球内 \(r\) 的每项均在同一常值段。因此 \(a=r\) 且局部为常数，中心处没有奇性。

在 \(B<1\) 的支架邻域两簇已分离，(W5) 后的计算给 \(r\) 的梯度及其 Lipschitz 界。该域内 \(r\) 也光滑。具体在任一此类点的邻域取无跨簇重角的两份光滑谱投影和一份避开局部谱的对数切口，使用各块相应的实角提升。两块 Hermitian 对数之差在张量积中的本征值正好是全部跨簇实角差。对这个差取 \(\ell\) 的迹即可，光滑性由 (W6) 后的差商法对任一固定阶给出。在 \(\rho\ge r_0/2\) 上，
\[
 |{\cal J}_b r-r|\le P(L)b\rho^{3/2},\qquad
 \|\nabla^j{\cal J}_b r\|\le P(L)(b\rho)^{1-j}\sqrt\rho
                                    \quad(j=1,2).
\]
第一式使用球内 \(r\) 的局部 Lipschitz 界，第二式使用积分核导数的总变差。代回 (W9) 并用 \(B\) 的导数界，得 (W8) 前三行。

## 2　梯度余量仍然保留

只须在 \(D\ge\rho/20,\ \rho\ge r_0/2\) 证明最后一行。球内每点
\(y=e^{bR(g)v}g\) 的同簇直径有 \(D(y)\ge D(g)-Cb\rho(g)\)，并且
\(|U_i(y)-U_i(g)|\le P(L)b\rho(g)\)。映射 \(g\mapsto y\) 的微分范数至多 \(1+Cb\)，因为冻结 \(R\) 后是等距变换，剩余项由 \(b\|\nabla R\|\) 控制。
对 \({\cal J}_b r\) 可先沿该映射对被积函数微分。固定 \(g\) 时，积分中的非简单谱群元为零测集，且 Lipschitz 上端允许支配收敛。由 Jensen、(W5) 和上述界，
\[
 \frac m{2M_i}\|\nabla{\cal J}_b r(g)\|^2
   \le U_i(g)-cD(g)/m+P(L)(b\rho(g)+h^{2/3}).
\]
对 (W9) 再作一次凸组合估计。额外向量
\(({\cal J}_b r-r)\nabla B\) 的模至多 \(P(L)b\sqrt\rho\)，在梯度平方中只需多付 \(P(L)b\rho\)。因 \(D\ge\rho/20\) 且 \(P(L)b=o(1)\)，所有这种误差被 \(cD/m\) 的一部分吸收。若 \(\rho<r_0/2\)，梯度为零，\(U_i\ge c D/m\) 即可。证得 (W8)。

## 3　返回整条轴的边表

令
\[
      \phi_i(X)=M_i^{-1}\sum_y a(H_{i,y}(X)),\qquad
                      \zeta(X)=\nabla\phi_i(X).                    \tag{W10}
\]
整场上的梯度、二阶导数至多为 (W8) 对各圈给出的界乘 \(P(L)\)。在
\(\|R_X\|,\|R_Y\|,\operatorname{dist}(X,Y)\le\delta\)
时，写 \(Y=e^\xi X\)，以 \(g=H_{i,0}(X)\) 定义 \(\rho,D,\overline\rho\)。沿短电步各平行圈共轭后与 \(g\) 相差至多 \(P(L)\delta=o(r_0)\)。故
\[
 \begin{split}
 |\phi_i(Y)-\phi_i(X)-\zeta\cdot\xi|
             &\le P(L)b^{-1}\delta^2/\sqrt{\overline\rho},\\
 \|C_X\zeta\|&\le P(L)b^{-1}\delta/\sqrt{\overline\rho},\\
 \tfrac12\|\zeta\|^2 &\le
         U_i(g)-cD/m+P(L)(h^{2/3}+\delta).
 \end{split}                                                       \tag{W11}
\]
第一式沿短步积分。第二式因 \(a\) 是类函数，一个轴向边上的梯度是以该边为起点的整圈左梯度除 \(M_i\)。相邻两条平行圈沿横边搬运后相差一排面，逐项用二阶导数控制，面导数中另有 \(O(P(L)\delta)\) 的面交换误差，详见 [ALCOVE 第 4 节](../small-coulomb77/ALCOVE.md)。第三式用精确计数
\(\|\zeta\|^2=m M_i^{-2}\sum_y\|\nabla a(H_{i,y})\|^2\)。

当 \(\rho\ge r_0/2,\ D<\rho/40\)，所有平行圈均服从 (W4) 的未平滑公式。每个跨簇圆角 \(d_{ab}=d(x_a-x_b)\) 至少为 \(0.95\rho\)。在这一域可用更精确的
\[
 \tfrac12\|\zeta\|^2
        \le 2\sum_{a\in B_+,b\in B_-}
                \{\Phi_i(d_{ab})-p(d_{ab})\}+P(L)\delta .           \tag{W12}
\]
确实每个跨角都大于 \(r_0/3\)，即使落入低端截断也有 \(w^2\le 2(\Phi_i-p)\)，而 \(\Phi_i-p\) 在该处的局部 Lipschitz 常数至多 \(P(L)\)。这一步无 \(\sqrt\rho\) 分母。下文以 (W11) 或 (W12) 匹配协变频率。
