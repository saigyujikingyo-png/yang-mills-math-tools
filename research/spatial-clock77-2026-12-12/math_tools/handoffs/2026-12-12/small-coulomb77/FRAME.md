# 以整圈角定位最近平坦场

本页及 [SCHUR](SCHUR.md) 在 \(SU(2)\) 基本表示上工作。保持 [第 71 轮 TRANSFER (1002)](../small-flat71/TRANSFER.md) 的概率 Haar、正边度量、每几何面一次和每电边除一次原积分。周期 \(L_j\ge4,\ L=\max_j L_j=h^{-o(1)},\ V=\prod_jL_j,\ h=\beta^{-1/2}\)。用 \(P(L)\) 表依赖群及固定估计次数的正多项式上界，逐处可变。每次只用有限多个，故 \(P(L)=h^{-o(1)}\)。所有范数皆按真实边或面表的平方和，不形成体积平均。取
\[
        r_0=h^{7/15},\qquad \delta=h^{99/100}.
\]
固定一条空间轴 \(i\)。对整圈 \(H_{i,y}(X)\) 用
\[
 \theta(g)=\arccos(\operatorname{ReTr}g/2)\in[0,\pi],\qquad
 b(X)=M_i^{-1}\sum_y\theta(H_{i,y}(X)),\qquad
 s(X)=\min\{b(X),\pi-b(X)\},\qquad M_i=V/L_i .
\]
这里 \(y\) 遍历 \(i\) 的横向截面。记
\({\cal F}(X)=(P_p(X)-I)_p,\ R(X)=\|{\cal F}(X)\|\)，故真实单端磁作用 \(S(X)=R(X)^2/2\)。在本页只看
\[
                     R(X)\le\delta,\qquad s=s(X)\ge r_0 .         \tag{F1}
\]
到平坦场的距离使用产品测地度量。左侧速度 \(z\) 表示边表 \(e^z A\)。在同一固定正交坐标中写 \(C_A z=\partial_\tau{\cal F}(e^{\tau z}A)|_{\tau=0}\)。

## 1　近似平坦与正频率

存在最近平坦场 \(A\)，令 \(z=\log(X A^{-1})\)，则
\[
 \|z\|\le P(L)\delta/s,\qquad s(A)=s+O(P(L)\|z\|)\asymp s,\qquad
 z\perp\ker C_A,\qquad
 \mu_{\min}^+(C_A)\ge c s/L .                                    \tag{F2}
\]
\(\mu_{\min}^+\) 是最小正奇异值。下文还证 \(A\) 唯一。所需小量是 \(P(L)\delta/r_0^2=o(1)\)。

证明。沿两横截位置间的坐标路移动整圈，每次交换两步读一个原面，故同轴的圈经共轭后互距至多 \(P(L)\delta\)。从根到每个顶点取固定轴序坐标路，沿树规变，内部边距单位至多 \(P(L)\delta\)，各方向跨缝边距根处相应圈 \(g_\ell\) 也至多 \(P(L)\delta\)。这些都是 [ROOTS (1020)](../small-flat71/ROOTS.md) 的轴向树估计，先不要求圈在中心附近。根处三圈两两交换子的弦距至多 \(P(L)\delta\)。因 \(\theta\) 是到单位元的测地距离，得 \(\sin\theta(g_i)\ge cs\)。

用单位四元数表示 \(g_i=(\cos\theta,\sin\theta\,u)\)，\(|u|=1\)。若 \(g_j=(a,v)\)，则
\[
          |g_ig_j-g_jg_i|=2|\sin\theta|\,|u\times v|.
\]
把 \(g_j\) 投影到平面 \(\mathbb R\oplus\mathbb R u\)，再归一为单位，代价至多 \(P(L)\delta/s\)。另一个圈同理。用所得三个对易元作相应方向的固定缝值，内部置单位，得到精确平坦表。逆规变给原空间中的距离上端。平坦场集紧，故最近点存在。所有整圈距离在原边表上是 \(P(L)\)-Lipschitz，得 (F2) 前两条。

平坦场 \(A\) 可用对易三圈 \(g_\ell\) 表示。因为 \(g_i\) 非中心，其余两圈同在一个极大环面。沿坐标分摊三根对数，得到各方向为同一环面内常边的规。此时伴随平移有一个中性色和两个共轭带电色。中性色用普通频率，两个带电色的 \(i\) 向角分别移 \(\pm 2\theta(g_i)/L_i\)。如 [SPECTRAL (1017)](../small-flat71/SPECTRAL.md)，每个协变非零频率的旋度有两个非零奇异值，均为该频率格 Laplace 值的平方根。中性色的正值至少 \(c/L\)，带电色至少 \(cs/L\)。因此 \(\dim\ker C_A=9V-2(3V-1)=3V+2\)。

规轨道切空间维数为 \(3V-1\)，因平坦场的无穷小稳定子恰是一个协变常值中性色。三个方向的中性常边各给一条精确平坦曲线，三者切向彼此正交且正交于规方向。故这些曲线和规变曲线的切向张成 \(\ker C_A\)。沿每条曲线对平方测地距离求导即得 \(z\perp\ker C_A\)。此处只用最近点的必要条件，未对非正则平坦场假定流形结构。

## 2　相邻电步与最近点的移动

设 \(X'=e^\eta X\) 也满足 (F1)，\(\|\eta\|\le\delta\)。写 \(A'\) 为任一最近平坦场，\(z'=\log(X'A'^{-1}),\ u=\log(A'A^{-1})\)。所有乘法和对数在各边逐个作。记 \(D_A=C_A^* C_A\)。有
\[
 \begin{split}
   &\|u\|\le2\|\eta\|,\qquad
     \|C_Au\|+\|C_{A'}u\|\le P(L)\|u\|^2,\\
   &z'=z+\eta-u+e,\qquad
     \|e\|\le P(L)\delta(\|z\|+\delta).
 \end{split}                                                      \tag{F3}
\]
确实，\(s(X')\asymp s\)。先由三角不等式得 \(\|u\|\le P(L)\delta/s\)。在 \(A,A'\) 两端用平坦等式作 Taylor 展开，得到第一行第二式，包括反向速度 \(-u\)。于是由 (F2)
\[
     |\langle z,u\rangle|+|\langle z',u\rangle|
                \le P(L)(\|z\|+\|z'\|)\|u\|^2/s=o(\|u\|^2)
\]
对 \(u\ne0\) 一致成立。另一方面
\(z'=\log(e^\eta e^z e^{-u})\)，在 \(\eta=u=0\) 的线性近似余项由
\(P(L)(\|\eta\|+\|u\|)(\|\eta\|+\|z\|+\|u\|)\) 控制。这可从光滑对数乘法对 \((\eta,u)\) 一次积分得到，因在三者全零处导数恰为 \((I,-I)\)。将等式点乘 \(u\)，用上式和 \(\|z\|+\|\eta\|+\|u\|=o(1)\) 即得 \(\|u\|\le2\|\eta\|\)。代回给出第二行。特别 \(X'=X\) 时证明最近点唯一，在 (F1) 上的选取连续可测。

## 3　随平坦场变化的振子精度

设
\[
 \sigma=h^{49/50},\qquad
 D_A'=(D_A-\sigma I)_+,\qquad
 M_A=\sqrt{D_A'+(D_A')^2/4}.
\]
正部及平方根都按同一非负谱取。由 (F2) 有 \(\sigma\ll s^2/L^2\)，故
\(\ker D_A'=\ker C_A\)，
\(\langle z,(D_A-D_A')z\rangle=\sigma\|z\|^2\)。再有
\[
 \|M_{A'}-M_A\|_{\rm op}\le P(L)\delta,\qquad
       \|M_A u\|\le C\|C_Au\|\le P(L)\delta^2 .                     \tag{F4}
\]
后一个不等式在谱上直接比较。为证前式，取
\(\mathcal B_A=\left(\begin{smallmatrix}0&C_A^*\\ C_A&0\end{smallmatrix}\right)\)。
标量函数
\[
  f(t)=\sqrt{(t^2-\sigma)_+(1+(t^2-\sigma)_+/4)}
\]
在两个矩阵谱的并集上有统一 Lipschitz 常数。确实两谱均只含零及
\(2\sqrt\sigma\le |t|\le C\) 的数，后段导数有界，且 \(f(0)=0,\ |f(t)|\le C|t|\)。取两矩阵的本征基，在两基之间表示矩阵元，有
\[
 \|f(\mathcal B_A)-f(\mathcal B_{A'})\|_{\rm HS}
      \le C\|\mathcal B_A-\mathcal B_{A'}\|_{\rm HS}.
\]
逐项即为标量差乘本征基内积再平方求和。取左上角得所需估计，右侧由 (F3) 和局域面微分的 Lipschitz 性控制。这里无需对趋零本征值单独求本征向量导数。

令 \(w=z+\eta\)，则
\[
 \begin{split}
 |\langle z',M_{A'}z'\rangle-\langle w,M_Aw\rangle|
        &\le P(L)\delta(\|z\|^2+\delta^2),\\
 \big|R(X)^2-\langle z,D_Az\rangle\big|
   +\big|R(X')^2-\langle w,D_A w\rangle\big|
        &\le P(L)\delta(\|z\|^2+\delta^2).
 \end{split}                                                       \tag{F5}
\]
第一行先用 (F4) 换掉 \(M_{A'}\)，再在 (F3) 的 \(u\) 项使用
\(\|M_Au\|\le P(L)\delta^2\)。这比直接对法向投影取范数少付小频率的逆。对第二行，在同一平坦点 \(A\) 展开 \({\cal F}(e^z A),{\cal F}(e^\eta e^z A)\)，余项均有 \(P(L)(\|z\|+\delta)^2\) 上端。该上端是 \(o(\delta)\)，两个原曲率的模也不大于 \(\delta\)，所以模平方之差得到该行。特别不必对全部软方向另行扩大高斯宽度。

## 4　平均角对法向的一阶正交

在 \(A\) 的常边规中，\(\theta\) 于第 \(i\) 圈的左梯度是单位中性色。逐边搬运不改变它，故以左侧速度坐标读
\[
 \nabla b(A)\in\ker C_A,\qquad
     \|\nabla b(A)\|^2=L_i^2/V,\qquad
 |b(X')-b(X)-\nabla b(A)\cdot\eta|
      \le P(L)\delta(\|z\|+\delta)/s .                              \tag{F6}
\]
前两条在所有规下保持。第三条沿 \(e^{t\eta}X\) 积分。各根 \(i\) 向圈沿途到 \(\{\pm I\}\) 的距离至少 \(cs\)，因为其在平坦场 \(A\) 处的距离与 \(s\) 可比，而原边距至多 \(P(L)\delta/s=o(s)\)。在单位四元数球面上，角距离的一阶导数范数为一，二阶导数范数至多 \(C/s\)，由球面极坐标或对 \(\cos\theta\) 求导得到。圈乘积两阶微分的范数至多 \(P(L)\)。这给出左梯度的所需变化界。

以上没有对 \(X\) 积分时作规固定。平坦代表只用于控制逐点系数，(F5) 的两端仍在同一原边表上。
