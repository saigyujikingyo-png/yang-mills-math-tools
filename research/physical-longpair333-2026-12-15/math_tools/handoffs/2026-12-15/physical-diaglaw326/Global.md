# 纵向临界频带，保留两根横整数

2026-12-31。沿 [Twist 第 1 节](Twist.md)、[Joint](Joint.md) 与 [#325 One](../physical-twoarc325/One.md) 的原 S1 同史、峰列和限序。令 \(x=1+v/T,\ Y/T\asymp1,\ |v|\le v_0,\ P=xY\)。只从原普通表删 [#322 R1](../physical-hardzero322/Review.md) 的真平台批 \(I\) 与 One (L1) 的全零批 \(X_0\)。记
\[
 p^\circ(k,L)=\sum_{\substack{i\notin I\cup X_0\\(k_i,\ell_i)=(k,L)}}
 e^{-x(aY-\mu_i(Y))},\qquad (k,L)\in\mathbb Z\times\mathbb Z^2.
\]
所有整数均为真实标记。系数绝对和记为 \(\|\cdot\|_{\mathrm A}\)，Fourier 正号用 \(e(s)=\exp(2\pi i s)\)。设 \(C=H(\sqrt P,\sqrt P)\) 和 \(F\) 如 Joint。则
\[
 \widehat p^\circ(\theta,\omega)=F(\theta,\omega)-C+O_{\mathrm A}(Y^{-1}),\qquad
 M=\sum_{k,L}p^\circ(k,L)=O(1).                                      \tag{G1}
\]
第一项的误差只有一个常数系数，由 One (L2) 及 R1 控制，第二式用 [#322 Shortfilter](../physical-hardzero322/Shortfilter.md) 或 Twist (23)。记 \(W_{\phi}(\theta)=\sum_{n\in\mathbb Z}\phi(Y(\theta+n))\)。

**结论。** 每个固定 \(\varepsilon>0\)，取实偶 \(\phi\in C_c^\infty(\mathbb R)\)，在 \([-1-\varepsilon,1+\varepsilon]\) 等于一，在 \(|t|\ge1+2\varepsilon\) 等于零。存在 \(\delta>0\) 使
\[
 \boxed{\ \|(1-W_\phi)\widehat p^\circ\|_{\mathrm A(\mathbb T^3)}
                  \le C_\varepsilon Y^{-\delta}.\ }                 \tag{G2}
\]
常数可依赖固定窗、紧段及同史输入。这里没有把三个角的逐点上端直接当成系数绝对和。下面先处理最接近临界的一段。

## 1　分母一的外环

对固定 \(\zeta\in C_c^\infty((1,\infty))\)，证明
\[
              \|W_{\zeta}(F-C)\|_{\mathrm A(\mathbb T^3)}
                     \ll_\zeta Y^{-\delta}.                         \tag{G3}
\]
使用稍大的紧区间 \(J=[1+\eta,D]\subset(1,\infty)\)，使 \(\zeta\) 支撑在其内部。下述小窗可在 \(J\) 内略加宽。置
\[
 S(t)=P/t,\quad
 G(t,\omega)=e^{-aP}\left[\sum_i e^{t\mu_i(S(t))}
               e(k_i t/Y+\ell_i\cdot\omega)-h\right],
 \qquad t\in J .
\]
\(G\) 的标记属于空间 \(S(t)\)，依赖层。

**第一步。** 在 \(t_d=Y/d\in J\) 上，\(d\) 为正整数，取 [#325 Narrow (11)](../physical-twoarc325/Narrow.md) 的 \(p=j=1\)。于是
\[
             F(1/d,n/d)=G(t_d,n/d),\qquad n\in(\mathbb Z/d)^2.
\]
这里 \(S(t_d)=dx\)，横角同号，热时为 \(Y/d\)。在模 \(d\) 两横轴上反演。原表的 \(|\ell|_\infty>Y^{3/4}\) 权为 \(O(Y^{-8})\)，见 Narrow (8)。后表也有此界，因为 \(t_d\ge1\)，每项按 \(aS-\mu_i(S)\ge0\) 比到一时，\(S\asymp Y\)。低横行不混叠，故
\[
          \|F(t_d/Y,\cdot)-G(t_d,\cdot)\|_{\mathrm A(\mathbb T^2)}
                       \ll Y^{-8}.                                  \tag{G4}
\]
对实 \(Y,x\) 可逐有限网取有理极限，\(t_d\) 与 \(S(t_d)\) 按同一 \(Y,x\) 移动。

**第二步。** 记 \(b_{k,L}(t)\) 为 \(G\) 的真角色热权，先不作相位乘法，也不含平台减数。在固定小窗 \(J_0\subset J\) 上有
\[
 \sum_{(k,L)\ne0}\big(\sup_{J_0} b_{k,L}+
                  \operatorname{Lip}_{J_0} b_{k,L}\big)
                          \ll Y^{-\delta_0},\qquad \delta_0>0 .      \tag{G5}
\]
具体地，按 [Lift (L7)](Lift.md) 在 \(\Re S>1\) 取 \(L_{\rm slope}=a\)，先在任意有限三角色群用 [#308 Transfer (6)](../physical-rootmarks308/Transfer.md) 逐重数配对。它也适用于每个真整数向量。固定一对端点及每个有限名次，取嵌套整除模数趋无穷。同余类中降序排列的每个正热权趋于那个真角色的同序权，缺项补零。因为两处全迹各自有限，阈值以上的根只有有限份。对数能量亏损缺项取无穷，乘法比较排除只有一端有限。这就给每个 \(i\)（真标记内的名次）
\[
       d_i(t)=a S(t)-\mu_i(S(t)),\qquad
       d_i(t')\le(1+C|t-t'|)d_i(t)
\]
及反向，窗口常数一致。零亏损同样允许。

取小窗中心 \(t_0\)，小窗长只依赖 \(J\)，令 \(t_-=t_0-\eta/2>1\)。逐项上确界和 Lipschitz 常数至多 \(C_\eta e^{-t_-d_i(t_0)}\)，因为 \((1+d)e^{-\eta d/4}\) 有界。由 [#325 Quant (Q1),(Q2)](../physical-twoarc325/Quant.md) 得非平凡行的和为 \(O(Y^{-\delta_0})\)，两类层都成立。上一步只在真实角色内计重，没有跨长度识别特征向量。

还需处理常数行
\[
       b_{0,0}(t)-h e^{-aP}-C
             = H(t,S(t))-C-\sum_{(k,L)\ne0} b_{k,L}(t).
\]
其 Lipschitz 常数为 \(O(1)\)。这从 Lift (L7) 的无缝部分直接得到，用 \(1-\eta/(4D)\) 代替 \(7/8\)，保证稍短时仍在 \(1+\eta/2\) 以上。交换两轴估另一导数时，稍短的是 \(S\) 轴，仍满足同一紧下端。函数值为 \(O(Y^{-\delta_0})\)，必要时减小 \(\delta_0\)。确实在 \(t=t_d\) 由 Narrow (13)、Quant (Q3)、(G4) 及 (G5) 即得，节点间距 \(O(1/Y)\)。这里 \(d\le Y/(1+\eta)\)，始终留有固定余量。Narrow 的参考矩形按 One (L3) 下的做法先将固定整数增大至 (Q3) 所需值，和同面积正方形相差至多 \(O(Y^{-10})\)。

**第三步。** 对支撑在固定区间的 Lipschitz 函数 \(b\)，将 \(b(Y\theta)\) 周期化。按 \(|n|\le RY\) 与余部用两次 Cauchy 及 Parseval，任意 \(R\ge1\) 有
\[
 \|W_b\|_{\mathrm A(\mathbb T)}
            \le C(\sqrt R\|b\|_2+R^{-1/2}\|b'\|_2).
\]
非零角色乘 \(\zeta\) 后用 \(R=1\)，相位 \(e(k\theta+L\cdot\omega)\) 仅平移整数。常数行用 \(R=Y^{\delta_0}\)。有限小窗光滑分割后得到
\[
     \|\zeta(Y\theta)(G(Y\theta,\omega)-C)\|_{\mathrm A(\mathbb T^3)}
                         \ll Y^{-\delta_0/2}.                       \tag{G6}
\]
以下的支撑表达式都在主周期书写，其他周期按整数平移。

**第四步。** 证明 \(\zeta(F-G)\) 的联合范数小。对每个目标 \(t\in\operatorname{supp}\zeta\) 取 \(Y/t\) 附近八个连续正整数 \(d\)，在这八处将 \(G(t_d,\cdot)\) 换为冻结热权
\[
 G_{[t]}(s,\omega)=
 \sum_{k,L} b_{k,L}(t)e(ks/Y+L\cdot\omega)-h e^{-aP},\qquad s=t_d .
\]
常数行及 (G5) 使横 A 误差 \(O(Y^{-1})\)。纵频在
\(K_* = C_*Y^{3/2}\sqrt{\log Y}\) 截断，双方真非零纵行的尾权均 \(O(Y^{-8})\)。这里及下文 \(C_*\) 取足够大的固定数，使用 [#320 Full (F1)](../physical-subarc320/Full.md)，冷表比到一时。截断后的八阶导数在 \(s\) 变量至多 \(C(K_*/Y)^8\)，因两表非零纵行权各自有界。网距上下皆为常数倍 \(1/Y\)，实 Lagrange 权绝对和有界，插值余项至多 \(C(K_*/Y^2)^8\)。用 (G4)，在 \(s=t\) 恰有 \(G_{[t]}=G\)，故
\[
       \sup_t\|F(t/Y,\cdot)-G(t,\cdot)\|_{\mathrm A(\mathbb T^2)}
                            =O(Y^{-1})                              \tag{G7}
\]
在该支撑上一致成立。可对横系数逐一用同一组插值权，余项按每个纵频的真权取绝对值再合计。

乘 \(\zeta\) 后每个纵系数的横 A 误差至多 \(O(Y^{-2})\)，来自支撑长度再乘 \(Y^{-1}\)。加 \(|k|\le2K_*\) 得 \(O(Y^{-1/2}\sqrt{\log Y})\)。外部的 \(G\) 用 (G6) 整笔估计，\(F-C\) 用 (G1)、Full 和
\(\left|\widehat{W_\zeta}(k)\right|\le C_N Y^{-1}(1+|k|/Y)^{-N}\)
作卷积，得 \(O(Y^{-8})\)（此处常数行按有界质量计）。这证明 (G3)。反号 \((\theta,\omega)\mapsto(-\theta,-\omega)\) 后取共轭，给负半轴。关键是冻结**热权**后插值。未对移动谱取高阶导数。

## 2　其余纵角

取 [Net (3)](Net.md) 的目标 \(M_{\rm net}=16,A=18\) 与 \(J_{\rm net}=\{-1,0,1\}\)。由 [Twist (18),(23)](Twist.md)，对 \(F-C\) 在两横角一致满足其输入。节点精度预取 20，固定相应的大 \(D\)。对每个最简 \(\xi=p/q\bmod1,\ 1\le q<D\)，取
\[
         W_\xi(\theta)=W_\psi(\theta-\xi),
\]
其中 \(\psi\in C_c^\infty(\mathbb R)\) 在 \([-2D,2D]\) 等于一，支撑在 \([-3D,3D]\)。这些窗晚层不交。在余域，Net 给
\(\|(1-\sum_\xi W_\xi)(F-C)\|_\infty\ll Y^{-16}\)。
只加 \(|k|\le 2Y^2,\ |L|_\infty\le Y^{3/4}\) 的 \(O(Y^{7/2})\) 个系数，外部用 Full、Narrow (8) 及固定光滑窗卷积，得
\[
 \|(1-\textstyle\sum_\xi W_\xi)(F-C)\|_{\mathrm A(\mathbb T^3)}
                                  \ll Y^{-8}.                      \tag{G8}
\]
两横截点外不需纵向计数，因窗仅沿纵向卷积，范数一致有界。

非零 \(\xi\) 由 [Joint (J2)](Joint.md) 给固定负幂上端。若扩大 \(D\)，只增加有限个固定分母。取 \(D>2+2\varepsilon\)，余下 \(W_0-W_\phi\) 由 (G3) 两侧给出同类上端。代入 (G1) 即得 (G2)。各纵角窗口只乘同一张已扣平台及有限根的正表。

## 3　推论及其限度

令 \(\check\phi(y)=\int\phi(t)e(-ty)\,dt\)。对所有横标签一同成立
\[
 \sum_{k,L}\left|p^\circ(k,L)-
     \frac1Y\sum_j p^\circ(j,L)\check\phi((k-j)/Y)\right|
       \le C_\varepsilon Y^{-\delta}.                              \tag{G9}
\]
逼近核可变号，真表保持非负。在同一表上对**依横标签选择**的任意整数位移 \(n_L\) 有
\[
 \sum_{k,L}|p^\circ(k+n_L,L)-p^\circ(k,L)|
  \le C_\varepsilon\sum_L m_L^\circ\min(1,|n_L|/Y)
                              +2C_\varepsilon Y^{-\delta},          \tag{G10}
\]
\(m_L^\circ=\sum_j p^\circ(j,L)\)。逐行平移保持误差绝对和，光滑核及其导数可和。这里允许实测两根完整横整数后再选移位，纵行不可用来选本行的位移。

例如对任意横事件、任意逐横标签的实中心 \(z_L\)，取
\(2\pi(k-z_L)/Y\) 的非负边缘。其每个模糊极限都是连续带限密度，Fourier 支撑在 \([-1,1]\)（物理频率约定 \(\exp(itp)\)）。证明用 (G9) 等价的连续形式。将每个原子向右等密度铺满半开格，替代有符号卷积的代价再加 \(O_\phi(1/Y)\)，由 \(\|\check\phi'\|_1<\infty\) 直接积分。取中心后连续卷积仍用同一核 \((2\pi)^{-1}\check\phi(\cdot/(2\pi))\)，因核及各导数快速下降，原子总质量有界，模糊取限可在每个紧段交换卷积并一致收敛。故铺满的真密度也沿该子列局部 \(L^1\) 收敛到这个卷积，令固定 \(\varepsilon\downarrow0\) 得所述支撑。于是 [#323 Band 第 5–7 节](../physical-allarc323/Band.md) 的带限常数可逐个此类极限应用。没有从 (G9) 推出单个格点 \(o(Y^{-1})\) 的误差，也没有对稀少的单个横标签除以可能趋零的条件质量。

**仍有的分支。** (G2) 排除同层峰余谱在保留两根横整数后借纵向细交错保持正的一范数偏差。它不迫使余谱在物理动量有界处紧，不控制未删平台内部的根分裂，也没有推出四维正隙。
