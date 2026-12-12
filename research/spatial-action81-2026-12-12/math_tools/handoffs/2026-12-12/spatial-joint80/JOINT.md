# 三根绕圈共同取势

本页在原转移上给任意中心缝 \(\zeta\in Z(G)^3\) 一份统一的倾斜权。群 \(G\) 为固定紧连通群，李代数非阿贝尔简单。采用任一固定忠实归一酉表示，内积取原价 Hessian。\(h=\beta^{-1/2},\ 4\le L_i\le L=h^{-o(1)},\ V=\prod_iL_i\)。以下 \(P\) 表只依 \(L\) 的可增大固定多项式。\(O_*\) 还允许乘 \(1+|\log h|\) 的固定多项式。

## 1　实际格势与三维长度

取极大环面 \(\mathbb T=\mathfrak t/\Gamma\)，在 \(\mathbb T^3\) 上以同一个 Weyl 群元素作用三个坐标。对 \(x=(x_1,x_2,x_3)\)，令
\[
 \begin{split}
  |v|_L^2&=V\sum_{i=1}^3|v_i|^2/L_i^2,\qquad
  |b|_{L,*}^2=V^{-1}\sum_i L_i^2|b_i|^2,\\
  W(x)&=\sum_{\alpha\in\Phi}\sum_p
     \left[\Omega\big(p+(\alpha(x_i)/L_i)_{i=1}^3\big)-\Omega(p)\right],\\
  \Omega(p)&=2\operatorname{arsinh}
           \left[\left(\sum_i \sin^2(p_i/2)\right)^{1/2}\right],
        \qquad p_i=2\pi k_i/L_i,\ 0\le k_i<L_i,\\
  S(z)&=\inf_{x(0)=1,\ x(1)=z}
            \int_0^1 \sqrt{2W(x(s))}\,|\dot x(s)|_L\,ds .
 \end{split}                                                       \tag{G1}
\]
路径取绝对连续，端点在环面上，允许全部绕数。选择不同的环面实提升只重排动量。根取正负两份。实切标架一律用李群左平移识别，\(\alpha\) 取实角。沿平坦常边 \(X_{v,i}=\exp(x_i/L_i)\)，按 [AXIS](../spatial-flux76/AXIS.md) 的记号恰有 \({\cal D}(X)=W(x)\)。\(W\) 的 Lipschitz 常数、总振幅均至多 \(P\)。按单轴下端，对每个 \(i\) 有
\(W(x)\ge c\,\operatorname{dist}(\exp x_i,Z(G))/L_i\)。
故其零点正好是全部中心三元组，且在中心附近
\[
     c L^{-1}\operatorname{dist}(x,Z(G)^3)
         \le W(x)\le P\operatorname{dist}(x,Z(G)^3).
\]
距离默认未加权乘积度量。非单位中心间距离介于 \(1/P\) 与 \(P\)。轴支撑只有一根时，沿该轴投影只会减小速度与势，故 \(S(\xi_i(z))\) 正好是第 76 轮 \(S_i(z)\)。

记 \(\mathcal T\subset G^3\) 是可共同共轭入 \(\mathbb T^3\) 的三元组。取
\(f(x)=\operatorname{dist}_{\sqrt{2W}}(1,x)\)，距离按 (G1)。则
\[
               f(z)=S(z),\qquad |df(x)|_{L,*}^2\le 2W(x)
                                                   \text{ 几乎处处}. \tag{G2}
\]
\(f\) 是共同 Weyl 不变的 Lipschitz 函数。斜率界来自局部短直线。以未加权半径
\(\sigma=h^{17/80}\) 在 \(\mathbb T^3\) 上用非负光滑径向概率作卷积，记 \(f_\sigma\)。于是有
\[
   \|f_\sigma-f\|_\infty\le P\sigma,\quad
   \|df_\sigma\|_\infty\le P,\quad
   \|D^2 f_\sigma\|_\infty\le P/\sigma,\quad
   |df_\sigma|_{L,*}^2/2\le W+P\sigma .                            \tag{G3}
\]
此处在环面自身光滑化。不能直接假设环面三元组的任意光滑不变函数都能按原斜率光滑延到全群三元组。

## 2　奇异轨道上的一阶数据

在 \(y=gxg^{-1}\in\mathcal T\) 上，令 \(F(y)=f_\sigma(x)\)，\(b(y)=\operatorname{Ad}_g\nabla f_\sigma(x)\)。\(b\) 用未加权度量识别微分。该定义与选择无关。事实上两份极大环面都包含在三元组公共中心化子的单位分支中，并在该分支中共轭，剩余变化是同一 Weyl 元。公共中心化子的单位分支又固定 \(\nabla f_\sigma(x)\)。任一在三个分量都取整圈的根的反射固定 \(x\)，由共同 Weyl 不变性，每个梯度分量均与该根正交。上述论证也包括公共中心化子不连通的情形。

采用[联合平坦几何](../small-shape80/README.md)的内部路径界。对足够近的 \(y,y'\in\mathcal T\)，有分段光滑的共同标架路径相接，在 \(G^3\) 的总长至多 \(C\operatorname{dist}(y,y')\)。沿 \(y=gxg^{-1}\) 的这类路径，写 \(A=g^{-1}\dot g\)，则
\[
 |\dot y|^2=|\dot x|^2+
     \sum_{\alpha}\sum_i |1-e^{\mathrm i\alpha(x_i)}|^2|A_\alpha|^2 .
\]
根平面正交，若按正根的实二维平面计，只用一份平面范数。\(b\) 沿路径的变化由 \(D^2f_\sigma\dot x\) 与 \([A,\nabla f_\sigma]\) 两项给出。在环面中投到该根的三个整圈平面，距离至多为
\(C(\sum_i|1-e^{\mathrm i\alpha(x_i)}|^2)^{1/2}\)。在投影点三个梯度分量均与该根正交。用 (G3) 沿环面接回，有
\[
      |\dot b|\le (P/\sigma)|\dot y|,\qquad
             \dot F=\langle b,y^{-1}\dot y\rangle .
\]
即使路径端点是奇异位置，只需在开段上计算，再由连续性取端点。将 \(G^3\) 等距嵌入三个真实矩阵线性空间的乘积，\(b\) 在该空间的切向像记作 \(B_y\)。积分及弦长等价给
\[
 \begin{split}
  |F(y')-F(y)|&\le P|y'-y|,\quad |B_{y'}-B_y|\le P|y'-y|/\sigma,\\
  |F(y')-F(y)-\langle B_y,y'-y\rangle|
                     &\le (P/\sigma)|y'-y|^2 .                     \tag{G4}
 \end{split}
\]
较远的点增大 \(P\) 即可。固定群的空间 \(\mathcal T\) 与非环面可交换三元组相距正数，不能把后一类当作有共同环面角的点。

## 3　有全局导数界的延拓

取常数 \(P_0\le P\) 盖住 (G4)、梯度和振幅。对环境点 \(z\) 置
\[
 U(z)=\min_{y\in\mathcal T}
    \left\{F(y)+\langle B_y,z-y\rangle+
         16P_0\,\frac{|z-y|^2}{\sigma+|z-y|}\right\}.
\]
则 \(U|_{\mathcal T}=F\)，并且 \(U\) 全局 \(P\)-Lipschitz。逐点核对第一式时，在距离不超过 \(\sigma\) 时用 (G4) 的二次式，超过 \(\sigma\) 用两项一阶上端。对 \(y_0\in\mathcal T\)，还有
\[
   |U(z)-F(y_0)-\langle B_{y_0},z-y_0\rangle|
                      \le (P/\sigma)|z-y_0|^2.                     \tag{G5}
\]
上端取 \(y=y_0\)。下端记 \(r=|y-y_0|,\ t=|z-y_0|\)。若 \(r\le2t\)，直接用 (G4) 两个导数误差，保留下界零的末项。若 \(r>2t\)，与 \(y_0\) 的切平面相比，末项至少为 \(4P_0 r^2/(\sigma+r/2)\)，足以覆盖
\[
  P_0\min(r^2/\sigma,2r)+P_0 t\min(r/\sigma,2).
\]
这里用的是 \(|z-y|\ge r/2\) 和单调性。具体地， \(r\le2\sigma\) 时它至少为 \(2P_0r^2/\sigma\)，而 \(r>2\sigma\) 时至少为 \(4P_0 r\)。

先乘一个固定共同共轭不变的距离截断，在 \(\mathcal T\) 的固定邻域为一，远离该邻域且靠近非环面交换组时为零。再在环境线性空间用径向光滑概率、半径 \(s=h^{3/8}\) 作卷积，限制回 \(G^3\)，记为 \(a\)。所得函数共同共轭不变，满足
\[
 \begin{split}
    \|a\|_\infty+\|Da\|_\infty &\le P,\qquad
               \|D^2a\|_\infty\le P/s,\\
       |a(y)-f(x)|&\le P(\sigma+s),\qquad
       |\nabla a(y)-b(y)|\le P s/\sigma\qquad(y=gxg^{-1}).
 \end{split}                                                        \tag{G6}
\]
末式由 (G5) 减切平面后求卷积的一阶导数，费用 \(P s^2/\sigma\) 再除以 \(s\)。在任一距 \(y\) 至多 \(s\) 的点，仍可用同一切平面，梯度误差仍为 \(P s/\sigma\)，切空间识别再花 \(P s\)。这条近点估计避免在下一步用 \(1/s\) 粗乘距平坦误差。

## 4　回到同一张原表

记 \(H_{v,i}\) 为从格点 \(v\) 出发的第 \(i\) 轴整圈，\(H_v=(H_{v,1},H_{v,2},H_{v,3})\)。令
\[
       \varepsilon=h^{1/10},\qquad
       \phi(X)=\frac{1-2\varepsilon}{V}\sum_v a(H_v(X)).
\]
\(\phi\) 在原空间表上规范不变，总振幅与梯度范数 \(\le P\)，Hessian 范数 \(\le P/s\)。每条轴向原边出现在相应的 \(L_i\) 个起点的绕圈中，每次微分均为等距搬运。逐边 Cauchy 再按起点计数给
\[
 \frac12|\nabla\phi(X)|^2
   \le \frac{(1-2\varepsilon)^2}{2V}
           \sum_v\sum_i \frac{L_i^2}{V}|\partial_i a(H_v)|^2.        \tag{G7}
\]
这里三条绕圈用同一格点的规范框架。若逐轴先独立共轭，再求联合势，会改变约束。

若全表每张空间面弦距 \(\le C h^{4/5}\)，由[近平坦估计](../small-shape80/README.md)，可在同一规变下取一张真平坦表 \(X^0\)，使整表和每个绕圈的距差至多 \(P h^{2/5}=o(s)\)。势 \({\cal D}(X)=\operatorname{Tr}\omega(\Delta_X)-F_0\) 在全表上是 \(P\)-Lipschitz。确实 \(\Delta_X=\nabla_X^*\nabla_X\)，每个奇异值的变化由差算子范数控制，\(2\operatorname{arsinh}(u/2)\) 是 1-Lipschitz。若 \(X^0\) 的绕圈是环面型，则各起点三元组皆与同一个 \(x\in\mathbb T^3\) 共同共轭。由 (G3)、(G6) 和 (G7)，
\[
     \tfrac12|\nabla\phi(X)|^2
            \le (1-2\varepsilon){\cal D}(X)+P h^{17/80}.          \tag{G8}
\]
具体地，先对梯度模用 \(s/\sigma=h^{13/80}\) 的误差。由 \((a+b)^2\le(1+\varepsilon)a^2+(1+\varepsilon^{-1})b^2\)，得到 \(P(s/\sigma)^2/\varepsilon=P h^{18/80}\)。平滑的势另付 \(P h^{17/80}\)，且 \((1-2\varepsilon)^2(1+\varepsilon)\le1-2\varepsilon\)。若是非环面型，三元组落在截断为零的开集，梯度为零，(G8) 由 \({\cal D}\ge0\) 仍成立。

对 \(b_0=h^{1/10}\) 和原井距离 \(d_\eta\) 见 [ROOTS (1019)](../small-flat71/ROOTS.md)。在 \(d_\eta\le b_0\) 内，
\[
                |\phi(X)-S(\eta)|\le P h^{1/10},\qquad S(1)=0 .    \tag{G9}
\]
这是 (G6) 和整圈距差上端的直接代入。对其它井间的定向步，可将全部表同时平移同一中心缝。以上式子对紧连通简单型的全部全局形式成立。
