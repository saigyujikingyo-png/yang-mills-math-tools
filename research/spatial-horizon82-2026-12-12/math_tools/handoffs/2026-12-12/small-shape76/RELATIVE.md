# 任意长宽比的真实中心角色指数

本页将 [同轮 BARRIER](../spatial-flux76/BARRIER.md) 和 [BRIDGE](../spatial-flux76/BRIDGE.md) 的方法改为逐轴相对尺度。保留原三维空间格的全部边、原电归一和原真空。另两页 [CAPS](CAPS.md) 和 [COUNT](COUNT.md) 处理多步端点与簇内计数。下文所有 \(o(1)\) 沿
\[
      h=\beta^{-1/2}\downarrow0,\qquad 4\le L_i,\qquad
      L=\max_i L_i=o(h^{-1/15})=o(\beta^{1/30})
                                                                    \tag{1229}
\]
取值，三个整数周期可固定、可独立变化，不要求任意两边可比。群为固定紧连通群、非阿贝尔简单李代数及固定忠实酉表示。每个 \(i\) 的 \(n,M,P,\sigma,\ell_*,A_i,T_*\) 如 [SHAPE (1222)](SHAPE.md)，其依赖在不致混淆时略去。\(h\) 与上一轮慢小参数 \(h\) 含义不同。

## 1　真实谱与结论

用 [TRANSFER (1002)–(1006)](../small-flat71/TRANSFER.md) 的 \(B_h=B_{\beta}\)，\(\Pi\) 为物理 Gauss 投影，\(\Lambda=\lambda_{\rm osc}\)，\(\lambda_0=\|B_h\|\)，\(\psi>0,\ \|\psi\|_2=1\) 为真实首态。对 \(Z=Z(G)\) 和 \(\mathcal Z=Z^3\) 的角色 \(\chi=\prod_i\chi_i\)，令 \(\lambda_{\chi,1}\) 为 \(\Pi B_h\Pi\) 在该角色内的最大谱值，以
\((\mathcal U_\eta f)(X)=f(\eta^{-1} X)=\chi(\eta)f(X)\) 取约定，\(\eta\) 乘三条中心缝。取
\[
 \begin{split}
 d_i(g,g')&=\ell_*\inf_{\gamma:g\to g'}
              \int\sqrt{2U_i(\gamma)}\,|d\gamma|,\qquad
 S_i(z)=d_i(1,z),\\
 S_{\chi,L}&=\min_{\substack{i,\ z\in Z\\ \chi_i(z)\ne1}} S_i(z),
       \qquad A_{\min}=\min_i A_i .
 \end{split}                                                       \tag{1230}
\]
由 [SHAPE (1225)](SHAPE.md) 和中心有限性，\(d_i/A_i\) 对普通群距离一致 Lipschitz 且对不同中心的距离一致有正下端。因此 \(S_i(z)\asymp_G A_i\) 对 \(z\ne1\) 一致。取任意非平凡角色，则
\[
  \boxed{\qquad
       \frac{-h\log(1-\lambda_{\chi,1}/\lambda_0)}{S_{\chi,L}}
                  \ \longrightarrow\ 1 .
       \qquad}                                                     \tag{1231}
\]
若 \(\mathcal Z=1\) 则没有 (1231) 所列的非平凡项。中心数固定，所有界对实际角色一致。[COUNT](COUNT.md) 还给每个角色第二条的不同尺度和有中心时的全谱隙。

本页只调用 [第 71 轮 GAP (1032),(1035)](../small-flat71/GAP.md) 的粗定位及首值，不用后续任何精细低簇识别。它们允许所有矩形，只要求 \(\beta\ge C L^9\)，由 (1229) 有 \(L^9/\beta=o(h^{7/5})\)。具体
\[
  |\log(\lambda_0/\Lambda)|\le C L^3 h^{2/3},\qquad
  \frac{\langle f,B_h f\rangle}{\Lambda}
   \le(1+C L^3 h^{2/3})\|f\|_2^2-\frac{c}{L}\int D_1|f|^2 .
                                                                    \tag{1232}
\]
\(D_1\) 是 [ROOTS (1019)](../small-flat71/ROOTS.md) 的截断加权中心距离。前一式同时给 \(\lambda_0\ge e^{-C V}\)，因 \(L^3 h^{2/3}=o(1),\ -\log\Lambda=O(V)\)。

## 2　沿单轴加权

固定轴 \(i\) 和足够小的 \(\epsilon>0\)，先在普通群上处理
\(r_i(g)=\min_{z\in Z}d_i(g,z)\)。将 \(r_i/A_i\) 减去 \(2\epsilon\) 后取正部，在群上以固定充分小半径的共轭不变光滑概率密度卷积，乘 \(1-2\epsilon\)，最后乘回 \(A_i\) 得 \(a_i\)。有
\[
 \|a_i-r_i\|_\infty\le C\epsilon A_i,\qquad
 \|a_i\|_{C^2}\le C_\epsilon A_i,\qquad
 \tfrac12|\nabla a_i|^2\le(1-\epsilon)\ell_*^2 U_i,\qquad
 a_i=0\ \text{于}\ \operatorname{dist}(g,Z)\le c_\epsilon .
\]
确实 \(|\nabla(r_i/A_i)|\le\sqrt{2U_i/\sigma}\) 几乎处处。由 (1225)，该右端一致连续且在中心固定小邻域外有一致正下端。截断先使卷积时有非零梯度的点与中心相距至少 \(c\epsilon\)，再取足够小的半径。因此卷积的相对梯度误差可由 \(1-2\epsilon\) 吸收。归一后所有半径和常数都独立于形状。\(a_i\) 是非负的类函数并对中心平移不变。

取 \(\phi=M^{-1}\sum_y a_i(H_{i,y}(X))\)，\(H_{i,y}\) 为该列整轴积。每一轴向边只出现一次。由 [AXIS (2)](../spatial-flux76/AXIS.md) 和 (1223) 得
\[
 \begin{split}
 \tfrac12|\nabla\phi|^2
   &\le (1-\epsilon)\frac1M\sum_y U_i(H_{i,y})
    \le(1-\epsilon){\cal D}(X),\\
 \|\nabla\phi\|_\infty&\le C\sqrt{\sigma},\qquad
 \|\operatorname{Hess}\phi\|_{\rm op}\le C_\epsilon A_i n/M
                                     \le C_\epsilon,\\
 \phi>0\quad&\Longrightarrow\quad {\cal D}(X)
               \ge c_\epsilon\sigma/M\ge c_\epsilon L^{-3}.
 \end{split}                                                       \tag{1233}
\]
这里第一行用 \(n\ell_*^2=M\)，二阶型在每列的代价至多 \(C_\epsilon A_i(\sum_{\rm line}|v_e|)^2/M\)。最后一行只要求有一列离全部中心达到固定距离。

## 3　原加权算子的相对定位

令 \(F=e^{\phi/h}\psi,\ B^\phi=e^{\phi/h}B_he^{-\phi/h}\)，在 [TRANSFER (1004)](../small-flat71/TRANSFER.md) 取逐边直径 \(r=h^{4/5}\) 的平方分割。由 (1233) 和测地、弦长可比，
\[
  |\phi(X)-\phi(Y)|/h\le E(X,Y)/(4h^2)+C\sigma,\qquad
                        \sigma\le C V.
\]
故若一个图中某面有一点弦长 \(>C_1 r\)，取 \(C_1\) 足够大，整图的最大面弦长 \(>r\)。由半耦合电卷积，该图双侧限制范数至多
\(e^{C V-c h^{-2/5}}\le\Lambda e^{-c' h^{-2/5}}\)。其余图任取中心 \(X_*\)，沿用 [BARRIER §2 (9)](../spatial-flux76/BARRIER.md) 的逐图估计
\[
  \log\|\mathbf1_{\rm chart}B^\phi\mathbf1_{\rm chart}\|
   \le \log\Lambda-{\cal D}(X_*)+\tfrac12|\nabla\phi(X_*)|^2
                                   +C_\epsilon V h^{2/5}.           \tag{1234}
\]
核对其余项如下。逐边用尺度 \(h\) 的等距指数坐标，磁弦平方的一次近似及电差近似总付 \(O(V r^3/h^2)\)，Haar 和电归一付 \(O(Vr^2+Vh^2)\)，加权指数的线性展开余项由 Hessian 控至 \(C_\epsilon V r^2/h\)。线性项不以其绝对值估计。对任意梯度 \(\zeta\)，带 \(e^{\zeta\cdot(v-w)}\) 的单位 Gaussian 卷积 Fourier 乘子的模恰是 \(e^{|\zeta|^2/2}\) 乘原模，双侧 Cauchy 留下准确的 \(1/2\)。磁一次式的平移在扩张到整欧氏空间后消去，正交残量只降低上端。由 [SPECTRAL (1011)–(1012)](../small-flat71/SPECTRAL.md) 和 \(\omega\) 的平方根连续性，振子迹差的代价至多 \(C V\sqrt r\)。这四项均被 (1234) 的余项支配，允许 \(\sqrt{\sigma}\) 无界。

由于 \(B^\phi F=\lambda_0 F\)，用非负积分 \(F(X)B^\phi(X,Y)F(Y)\) 除 \(\lambda_0\|F\|^2\) 作概率。其 \(e^{E/(4h^2)}\) 矩至多 \(e^{CV}\)，由上一段 Young 界合并电指数再用半耦合电归一。故 (1004) 的相对定位误差为 \(O(V h^2/r^2)=O(V h^{2/5})\)。对接触 \(\{\phi>0\}\) 的图，取 (1234) 中的中心在该集合，额外损失至少 \(c_\epsilon L^{-3}\)。由平方和分割和 (1232) 便有
\[
   c_\epsilon L^{-3}\|\mathbf1_{\{\phi>0\}}F\|^2
    \le C_\epsilon(V h^{2/5}+L^3 h^{2/3})\|F\|^2,\qquad
                         \|e^{\phi/h}\psi\|^2\le2 .
                                                                    \tag{1235}
\]
因 \(L^3 V h^{2/5}\le L^6h^{2/5}=o(1)\)，第一式可吸收，且 \(\phi=0\) 处 \(F=\psi\)。这个估计是分别对每条轴作的。

## 4　相对截断及中心相位

按 [BARRIER §4](../spatial-flux76/BARRIER.md) 对一条固定基点轴积取离它最近的全部中心，以 \(\overline{\chi_i}\) 在这些点的均值作相位，三轴相乘得 \(p(X)\)。则 \(p\psi\) 是目标物理角色内的有界乘子试态。由 (1232)，\(\int D_1\psi^2=O(L^4h^{2/3})\)。在 \(D_1\) 的固定小邻域内，每个轴积到指定中心的普通距离至多 \(C D_1\)，由 \(d_i/A_i\) 的一致 Lipschitz 性和中心间一致分离可知最近点唯一，故 \(\|p\psi\|^2\to1\)。

在两端最大面弦长和两表的总欧氏弦距均至多 \(h^{1/3}\) 的好对上，同轴两表的绕圈相距至多 \(C\sqrt L h^{1/3}\)，同表平行绕圈在适当共轭后相距至多 \(C L^2 h^{1/3}\)。后者逐排比较所跨越的面。若 \(p(X)\ne p(Y)\)，至少一条轴能找到两端最近中心 \(z,z'\) 使 \(\chi_i(z^{-1}z')\ne1\)。相应两个最近距离之和至少为 \(S_i(z^{-1}z')-C A_i\sqrt L h^{1/3}\)，且其差的绝对值不超过 \(C A_i\sqrt L h^{1/3}\)。故在这条轴上
\[
 \phi(X),\phi(Y)\ge \tfrac12 S_i(z^{-1}z')
                     -C A_i(\epsilon+L^2h^{1/3})
              \ge \tfrac12 S_{\chi,L}(1-C'\epsilon-o(1)).
                                                                    \tag{1236}
\]
最后先对**该轴实际跃迁的费用**使用 \(A_i\le C S_i(z^{-1}z')\)，再取全轴最小。若先取最小再减去 \(C\epsilon\max_i A_i\)，在退化盒上会失去相对精度。

坏对的原核范数不超过 \(e^{C V-c h^{-4/3}}\)，而 \(S_{\chi,L}/h\le C L^2/h=o(h^{-4/3})\)。在真空变换的 Dirichlet 型上使用 \(p\psi\)，好对按出现的轴求和，分别取 (1235) 和 \(\|B_h\|=\lambda_0\)。至多三项，得到
\[
  1-\lambda_{\chi,1}/\lambda_0
      \le C e^{-(1-C'\epsilon-o(1))S_{\chi,L}/h}
                     +e^{C V-c h^{-4/3}} .
                                                                    \tag{1237}
\]
固定乘因子的对数付 \(O(h/S_{\chi,L})=O(hL)\to0\)。令 \(\epsilon\downarrow0\) 得 (1231) 的下极限。同一估计保证目标角色的正首值存在，且与全首值的相对差小于 \(L^3 h^{2/3}\)。

## 5　以实际轴势定速

取轴 \(i\) 和 \(z\ne1\)，记 \(S=S_i(z)\)。由 [GEODESIC](GEODESIC.md) 的平坦常边路径 \(\Gamma(s)\)，其总普通长为 \(\ell_*|a_z|\)，相应势为
\({\cal D}(\Gamma(s))=U_i(\exp(sa_z))\)。用
\[
       \ell_* |a_z|\,ds/dt
          =\sqrt{2({\cal D}(\Gamma(s))+\epsilon\sigma)}
\]
取时间，时长 \(T\asymp_\epsilon T_*\)。整表的速度上界和总变差均至多 \(C_\epsilon\sqrt{\sigma}\)，后者由 (1225) 在 \(s\) 上的 Lipschitz 界。逐边速度至多 \(C\sqrt{\sigma/V}\le C\)。连续的作用至多 \(S+C\sqrt{\epsilon} A_i\)，因为加上常值 \(\epsilon\sigma\) 后能量积分变成相应的长度，而平方根差至多 \(\sqrt{\epsilon\sigma}\) 的常倍。

将时间拉长到 \(N h,\ N=\lceil T/h\rceil\)，匀速比重参数。记 \(\Gamma_j=\Gamma(jh),\ v_j=h^{-1}\log(\Gamma_j^{-1}\Gamma_{j+1})\)。这些分步速度是固定一参子群上的区间平均，总变差仍受上述界控制。用 Jensen 和 \({\cal D}(\Gamma)/\sigma\) 的有界变差，
\[
 h\sum_{j=0}^{N-1}\big({\cal D}(\Gamma_j)+|v_j|^2/2\big)
       \le S+C\sqrt{\epsilon}A_i+C_\epsilon h\sigma,\qquad
       h\sigma/S\le C h/T_* .
                                                                    \tag{1238}
\]
这处理了近端低势与全部时间步的离散化。下端的 Gaussian 链和端帽继续见 [CAPS](CAPS.md)。
