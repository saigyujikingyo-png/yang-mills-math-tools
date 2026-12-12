# 特殊酉群的中心分裂第二项

空间格三周期 \(4\le L_i\le L=h^{-o(1)}\)，\(V=\prod L_i\)。\(G=SU(N)\)，\(N\ge2\) 固定。取任一固定忠实酉表示的归一实迹，Wilson 参数 \(\beta=h^{-2}\)，李代数度量为基本度量的 \(\alpha\) 倍。按 [原核](../small-flat71/TRANSFER.md) 在每层作 Gauss 投影。记 \(\lambda_\chi\) 为中心特征 \(\chi\in\widehat{Z(G)^3}\) 下的首值，令
\[
      \delta_\chi=-\log(\lambda_\chi/\lambda_0),\qquad
      \kappa=(h^2/V)^{1/3},\qquad C_{\rm ad}=2N^2/\alpha .
\]
这里的 \(0\) 是平凡特征。取 \(\chi\ne0\)，选 \(i_*\) 为所有被其检测到的轴中最长者，同长可任取。

## 1　两项式

以 \(E_r\) 表 \(SU(r)\) 基本度量下
\[
        -\tfrac12\Delta+\tfrac12\sum_{i<j}|[x_i,x_j]|^2
\]
在三份李代数上归一化的最低能量，\(E_1=0\)。严格正基态同时共轭不变。记
\[
 \begin{split}
 D_N&=E_N-\left(\frac N{N-1}\right)^{1/3}E_{N-1},\\
 c_i&=\frac{\sqrt V}{L_i\sqrt{C_{\rm ad}}},\qquad
 S_i=2(N-1)c_i\int_0^{2\pi}\!\sqrt{2\Phi_i(t)}\,dt,\qquad
 T_i^*=c_i\int_0^{2\pi}\!\frac{dt}{\sqrt{2\Phi_i(t)}} .
 \end{split}
\]
角谱 \(\Phi_i\) 用 [AXIS (1)](../spatial-flux76/AXIS.md) 的真实离散频率。则
\[
 \boxed{
   -h\log\delta_\chi=S_{i_*}
      -\kappa\alpha^{-1/3}D_N T_{i_*}^*
      +O_*(h^{7/10}).}         \tag{E1}
\]
\(O_*\) 可乘 \(L,1+|\log h|\) 的固定多项式。因此只要本结论所设的增长条件成立，误差就是 \(o(\kappa T_{i_*}^*)\)。由 [ORDER (D1)](../small-bridge78/ORDER.md)，
\[
         D_N\ \ge\ e_D\{4N^2(N-1)\}^{1/3}>0 ,
\]
\(e_D\) 是半直线 Dirichlet 线性势 \(-\partial_t^2/2+t\) 的基态。特别 \(E_{N-1}\) 同阶进入分裂的对数。仅把起点能量作为指数修正会在 \(N>2\) 时多计。

**证明。** 取主轴上 \(z=e^{2\pi\mathrm i/N}I\) 的最短对数，中心化子的导出代数是 \(\mathfrak{su}(N-1)\)。原内积在该块为基本度量的 \(\alpha(N-1)/N\) 倍。在正交坐标中括号缩放为此倍数的逆平方根，故能量缩放为其负三分之一次幂。原慢真空和中心化子慢真空之差恰为 \(\alpha^{-1/3}D_N\)。

* [SPLIT (S1)–(S4)](../small-bridge78/SPLIT.md) 沿真实中心缝走完整轴路，给 (E1) 左边的上端。非零动量和破缺色的变频积分产生 \(S_i\)。未破缺的半单常值变量沿路径还有一次慢核积分，所费是 \(\kappa E_H T_i^*\)。用原真空归一后只返还差值。两端邻域是同一真实 Gauss 物理表。
* 反向在离井区域作 [WEIGHT](../small-coulomb78/WEIGHT.md) 的跨簇权。额外的 \(E_H\) 只在单簇内部需要。由 [ENTRY (1342)](../small-shape78/ENTRY.md) 消去非对角变量，再用 [FACTOR (F1)–(F3)](FACTOR.md) 计入剩余紧群核的首值，正好提供 [PATCH (J1)](../small-coulomb78/PATCH.md)。因此 (J7) 的条件已满足。用 [SCALE (P8)–(P10)](../small-coulomb78/SCALE.md) 将内域尺度从 \(h^{3/1000}\) 改成 \(h^{1/15}\)，内域的二次误差变为 \(O_*(h^{11/15})\)，仍严低于所留的 \(h^{7/10}\) 余量。积分端帽的额外费用 \(\kappa E_H\sqrt{h_0}\) 也降到 \(O_*(h^{7/10})\)。把 \(1-\lambda_\chi/\lambda_0\) 换成 \(\delta_\chi\) 只花指数小的相对误差。
* 其他中心步的主作用比为 \(k(N-k)/(N-1)\)。除逆元外均严格较大。对不同周期，按 [ORDER (O5)](../small-coulomb76/ORDER.md) 比较轴谱，长度不同时主作用差至少为一个固定逆多项式，足以吸收次项。故两端都取 \(i_*\)。

## 2　立方及热交叉

立方 \(L_i=L\) 上，以 \(\mathcal S(L)\) 表 \(N=2,\alpha=1\) 的主作用。\(T_L\) 沿用 [CUBE (26)](../spatial-clock77/CUBE.md)。逐因子得
\[
 S_i=\frac{2(N-1)\sqrt\alpha}{N}\mathcal S(L),\qquad
 T_i^*=\frac{\sqrt\alpha}{N} L T_L,\qquad
 h^{1/3}\left(\log\delta_\chi+\frac{S_i}h\right)
          =\frac{\alpha^{1/6}D_N}{N}T_L+o(1).                     \tag{E2}
\]
令 \(L\to\infty\) 且仍有 \(\log L=o(|\log h|)\)，则 \(T_L\to 3.918312863094109891\ldots\)。固定立方时保留相应的 \(T_L\)。取时间格步最接近 \(\exp[S_i/h-\lambda h^{-1/3}]\) 的整数，令 \(D_*=\lim\alpha^{1/6}D_N T_L/N\)。若 \(\lambda<D_*\)，所有中心支的 \(t\delta_\chi\) 均趋于无穷。若 \(\lambda>D_*\)，它们均趋于零。因此按 [THERMAL (22)](../spatial-flux76/THERMAL.md)，全热迹以真空归一后分别趋 \(1,N^3\)，纯度分别趋 \(1,N^{-3}\)。平凡特征投影迹两种情形均趋一。临界等号需要更精细的余项。

这是一条格距单位的带电隙公式。它与中性第一激发的 \(\kappa\) 阶能量、以及无限物理体积中局域场的质量阈值分属不同问题。
