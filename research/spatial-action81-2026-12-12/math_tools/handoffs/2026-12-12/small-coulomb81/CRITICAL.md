# 扭转作用的单轴缩并和最终平台起点

本页只讨论领先作用。采用 [ACTION (A1)](../spatial-action81/ACTION.md) 的真实平坦表商 \(Q_{\rm flat}\)、速度和 \(D(X)=\operatorname{Tr}\omega(\Delta_X)-\mathscr F_0\)。记
\[
         I_\chi(u)=\min_{\zeta:\chi(\zeta)\ne1}\mathcal I_\zeta(u),
            \qquad u>0 .
\]
\(\chi\ne1\) 是下层群 \(G\) 的中心特征。保持 [LEVEL](LEVEL.md) 与 [DIRECTION](DIRECTION.md) 的 \(S=\min_i S_i,\ T_{\rm req}\) 和单连通覆盖。对每个被检测的轴和上层中心步
\((i,z),\ \widehat\chi_i(z)\ne1\)，用上层闭室 \(\mathfrak A\) 及中心作用 \(z\cdot x\)，定义
\[
 \begin{split}
  l_i&=\sqrt V/L_i,\qquad
  \mathcal C_{i,z}=\{x\in H^1([0,1];\mathfrak A):
                                           x(1)=z\cdot x(0)\},\\
  K_i(x)&=\tfrac12 l_i^2\int_0^1|\dot x(s)|^2\,ds,\qquad
  P_i(x)=\int_0^1 U_i(x(s))\,ds ,
 \end{split}                                                       \tag{D53}
\]
其中 \(U_i(x)=\sum_\alpha\Phi_i(\alpha(x))\) 含所有正负根。\(P_i(x)>0\)，因为零势只在离散的中心，非单位中心平移不固定任何中心。

## 1　非共环面分支也给同一下端

有精确等式
\[
 \boxed{\quad
      I_\chi(u)=\min_{i,z:\widehat\chi_i(z)\ne1}\
             \inf_{x\in\mathcal C_{i,z}}\{K_i(x)/u+uP_i(x)\}.
 \quad}                                                            \tag{D54}
\]
这里只在被检测的中心步集合上取最小，不断言给定一份多轴 \(\zeta\) 也能只保留一个方向而取等。

证明。把 \(G\) 中一根轴圈的共轭类写成 \(\mathfrak A/C\) 的点，其中 \(C=\ker\pi\)。共轭类间距离就是该有限等距商的距离，因为两份群元间的最近距离可提升到适当的一对上层逆像，在上层再对共轭取小得到闭室距离。平坦表 \(X\) 的同轴所有圈都共轭，记公共坐标为 \(\bar x_i(X)\)。对两张平坦表，每条平行线的边距离和都至少为
\(d(\bar x_i(X),\bar x_i(Y))\)。按线用 Cauchy，再对 \(M_i=V/L_i\) 条互不共边的线求和，得到
\[
      l_i\, d(\bar x_i(X),\bar x_i(Y))
                   \le d_E(X,Y).
\]
两端均可先取任意站点规变，故沿商路也有
\(l_i|\dot{\bar x}_i|\le|\dot X|_{Q_{\rm flat}}\)。
由 [AXIS (2)](../spatial-flux76/AXIS.md)，
\(D(X)\ge U_i(\bar x_i(X))\)。该单轴热迹比较的证明不需要长宽比条件。

现在给 \(\mathcal I_\zeta(u)\) 中任一条路，选择满足 \(\chi_i(\zeta_i)\ne1\) 的一轴。有限商路径 \(\bar x_i\) 可保速提升到闭室。具体可在越来越细的等距分割上固定起点提升，每一步在终点纤维中选择最近逆像，在闭室作线性插值。对应每个小段的能量不超过原商路该段的能量。由 \(H^1\) 有界性和紧性可取一致收敛子列，商投影等于原路，因为在每个网格点都精确相合。下半连续性给极限提升动能不增，商投影又不增长度，故有速度等号几乎处处。其两端满足 \(x(1)=z\cdot x(0)\)，其中 \(z\) 是 \(\zeta_i\) 的某个提升。它仍被检测。匀速换元到 \([0,1]\)，便得 (D54) 的下端。这个证明允许全部被扭转保持的平坦分支，包括非共环面交换三元组，也允许有限商中根本没有兼容空间提升的分支。

反向只用轴向常边。对 (D53) 的路，取全部 \(i\) 轴边为
\(\pi(\exp(x(s)/L_i))\)，其余边为单位。平坦表在真实末缝乘 \(\pi(z)\) 后首末规等价，因为轴向绕圈已经共轭，可沿各根平行线作同一逐点规变，横向边不受影响。速度上端为 \(l_i|\dot x|\)，势恰为 \(U_i(x)\)。故对应的一个下层单轴扭转达到所需的上端，证明 (D54)。

由 [ACTION (A2)](../spatial-action81/ACTION.md) 与 [LOWER (W1)–(W3)](../small-bridge81/LOWER.md)，在它们相同的时间窗口内，
\[
           -h\log\frac{Z_\chi(B_h)}{Z_0(B_h)}
                        = I_\chi(nh)+O_*(h^{1/8}).                \tag{D55}
\]
确实分子是有限个非负项，非零权有固定正下端。分母的最小作用为零，用单位扭转和常值中心表即可。相对分裂的更高精度另由 [LEVEL (D43)](LEVEL.md) 提供。

## 2　仅含势和动能的最终时间

在 (D53) 的全部候选中，取 \(K=K_i(x)\)，\(P_x=P_i(x)\)。令
\[
  \boxed{\quad
    T^\sharp_\chi=
       \sup_{\substack{i,z,x\\4K P_x<S^2}}
                 \frac{S+\sqrt{S^2-4K P_x}}{2P_x}.
  \quad}                                                            \tag{D56}
\]
该数满足
\[
 \boxed{\qquad
        \max_{i:S_i=S} T_i\ \le\ T^\sharp_\chi
                               \ \le\ b\,T_{\rm req}.
 \qquad}                                                           \tag{D57}
\]
它是 \(I_\chi(u)\) **从此恒等于 \(S\)** 的最早时间。若要逐时刻检验 \(I_\chi(u)<S\)，精确条件是 \(u\) 属于下列开区间的并
\[
       \left(
          \frac{S-\sqrt{S^2-4K P_x}}{2P_x},
          \frac{S+\sqrt{S^2-4K P_x}}{2P_x}
       \right),\qquad 4K P_x<S^2 .                                 \tag{D58}
\]
这直接解 (D54) 中的严格二次不等式得到。无需预先假定该并集连通。

先证 (D57) 上端。固定一个候选，\(S_i,T_i\) 取所在轴的最短被检测步参数。以实际时长 \(u\) 写路，令 \(q_*=\min U_i(x)\)。若 \(q_*\ge S_i/(bT_i)\)，则
\(u q_*\ge S\) 对 \(u\ge b T_{\rm req}\) 成立。否则选
\(q_*<q<S_i/(b T_i)\)，用 (D3) 的权，平台高度至少为
\((S_i-bqT_i)/2\)。将路按 \(x(t+u)=z\cdot x(t)\) 延长，从势最低的时刻剪开，不改变一个周期的动能和势能。两端因 \(U_i<q\) 必为零权，且相位不同，因此路必触平台。由于 \(U_i-q_*\ge(U_i-q)_+\)，平方完成和权沿路径的总变差给
\[
 \begin{split}
      K/u+uP_x
      &\ge u q_*+l_i\int_0^u\sqrt{2(U_i(x)-q)_+}\,|\dot x|\,dt\\
      &\ge u q_*+S_i-bqT_i .
 \end{split}                                                       \tag{D59}
\]
令 \(q\downarrow q_*\)，所得右边不小于
\(\min(S_i,uS_i/(bT_i))\ge S\)。所以 (D58) 中每个区间的右端均不超过 \(b T_{\rm req}\)。

若 \(S_i=S\)，取对应的标记 \(J\)，从 \(0\) 到 \(2\pi J\) 沿 \(tJ\) 取
\(l_i|J|\dot t=\sqrt{2 Q_J\Phi_i(t)}\)。时长 \(T_i\)，作用恰 \(S\)，在两端任意等待都不改变作用。故 \(u\ge T_i\) 时 \(I_\chi(u)\le S\)。下节给每个这样的 \(T_i\) 一列从下侧趋近且 \(I_\chi(u)<S\) 的时间，由此得到 (D57) 下端。结合 (D58)，对 \(u\ge T^\sharp_\chi\) 有等号，对任意更小的候选起点，总有此后某个时间严格小于 \(S\)。这证明了最终平台的表述。

## 3　近临界的一段显式短路

仍取 \(S_i=S\)。设 \(J'\) 是 \(z^{-1}\) 的标记，\(z=\exp(2\pi J)\)。由中心间距离，
\[
      |J'|=|J|=:a,\qquad d=\langle J',J\rangle>0,\qquad
                      z\cdot(\varepsilon J')=(2\pi-\varepsilon)J .
\]
末式用中心作用的仿射性及 \(0,2\pi J'\) 两端的像。正内积也可直接验证。简单根的 Gram 矩阵正定，非对角元非正，图连通。取充分大的正数 \(c_0\)，逆矩阵等于
\(c_0^{-1}\sum_{n\ge0}(I-\operatorname{Gram}/c_0)^n\)，每一项逐项非负且每对指标至少一项严格正。基本余权的 Gram 矩阵就是该逆矩阵。

从零能直路两端各剪去角长 \(\varepsilon\)。设 \(A=Q_J/L_i\)。由 [CONVEX (C8)](../small-coulomb78/CONVEX.md)，\(\Phi_i(t)=t/L_i+O(Pt^2)\) 在零的右邻域成立。故两段合计的原时间及作用为
\[
  2\sqrt2\,l_i a\sqrt{\varepsilon/A}+O(P\varepsilon^{3/2}),
       \qquad
  \tfrac43 l_i\sqrt{2A}\,a\,\varepsilon^{3/2}
                              +O(P\varepsilon^{5/2}).              \tag{D60}
\]
在保留下来的路之前补一段
\[
       x(v)=\varepsilon[(1-v)^2J'+v^2J],\qquad 0\le v\le1 .
\]
这段在闭室中，由 \(\varepsilon J'\) 走到 \(\varepsilon J\)，与保留路末端恰为 \(z\) 扭转。每个正根在两标记上取零或一，所以
\(U_i(x(v))=A\varepsilon[(1-v)^2+v^2]+O(P\varepsilon^2)\)。
按 (D53) 新段的 \(K,P_x\) 分别为
\[
       \frac{l_i^2\varepsilon^2}{3}(4a^2-2d),
                 \qquad \frac{2A\varepsilon}{3}+O(P\varepsilon^2).
\]
取时长 \(l_i\sqrt{(2a^2-d)\varepsilon/A}\)，其作用为
\[
       \tfrac43 l_i\sqrt{A(2a^2-d)}\,\varepsilon^{3/2}
                               +O(P\varepsilon^{5/2}).             \tag{D61}
\]
因 \(d>0\)，新时间和新作用的首项都严格小于 (D60)。故总时长 \(u(\varepsilon)\) 从 \(T_i\) 下侧趋近，且 \(I_\chi(u(\varepsilon))<S\)。固定盒下，由时间关于 \(\sqrt\varepsilon\) 的连续变化及两首项的严格差，还得到整个左邻域内
\[
                  I_\chi(u)\le S-c_L(T_i-u)^3 .                   \tag{D62}
\]
对变动的盒，邻域大小和 \(c_L\) 均可取 \(L\) 的多项式倒数，因为所用的 \(A,l_i\) 有多项式两向界，\(a,d\) 固定，余项仅用 \(\Phi_i\) 的近零二阶上端。

由 (D52) 和 (D57)，对 \(A_r\) 及其有相应特征的有限中心商，
\(T^\sharp_\chi=T_{i_*}\)。这里的显式短路只证明左邻域亏损。[PULSES](../spatial-action81/PULSES.md) 的重复脉冲方法另给更短时间的竞争。对于任一固定盒，\(I_\chi(u)<S\) 经 (D55) 立即排除该时长的相对分裂读出。反过来只知道 \(I_\chi(u)=S\) 尚不足以得到 (D43)，需要低激发和半单真空的精度。
