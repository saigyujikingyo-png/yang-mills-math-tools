# 统一距离引理　任一平坦分支到整张原表

用 [SPEED (1479)–(1482)](SPEED.md) 的格与规作用。\(G\) 紧连通简单型，允许任意全局形式，度量取固定价格的 Hessian。记
\[
   m=\min_i L_i,\quad L=\max_i L_i,\quad V=\prod_i L_i,\qquad
   a_i=\sqrt V/L_i,\quad a_+=\sqrt V/m,\quad a_-=\sqrt V/L.
\]
所有常数只依赖固定群、价格归一和固定磨光核。对每个分支的任一真平坦规商点 \(q\)，定义全体平坦规商上的测试函数
\[
 f_q([Y])=
   \begin{cases}
     d_{\rm aff}(q,[Y]),&[Y]\text{ 与 }q\text{ 同支},\\
     0,&[Y]\text{ 与 }q\text{ 异支}.
   \end{cases}                                                     \tag{1498}
\]
同支的 \(d_{\rm aff}\) 是**内在无权长度距离**，等于 \(K^3/\Gamma_A\) 在 \(a_i\) 度量下的有限仿射商距。这里无权指未乘势因子。(1480)–(1482) 给下端，上端取最近代表间环面直线的 (1479) 即可。异支根本没有平坦路径相连，第二行是延拓的赋值约定。

**引理。** 给 \(0<s\le\sigma\le1\)，同时对全部 \(q\) 存在光滑规不变函数 \(\phi_q:G^E\to\mathbb R\)，满足
\[
 \boxed{\begin{split}
  \sup_{Y\in\mathcal F}|\phi_q(Y)-f_q([Y])|&\le C a_+\sigma,\\
  \|\phi_q\|_\infty&\le C a_+,\qquad
              \|\nabla\phi_q\|_\infty\le C a_+/a_-,\\
  \|\operatorname{Hess}\phi_q\|_\infty
              &\le C a_+/(a_-^2\sigma),\\
  |\nabla\phi_q(X)|
    &\le 1+\frac{C a_+}{\sigma}
       \left(\frac{s}{a_-}+\frac{\operatorname{dist}_E(X,\mathcal F)}{a_-^2}\right),\\
  \phi_{\theta q}(\theta\cdot X)&=\phi_q(X)
                    \qquad(\theta\in Z(G)^3).
 \end{split}}                                                      \tag{1499}
\]
最后一行允许 \(\theta\) 将整个分支送到另一支。\(\theta\cdot X\) 是三条指定末缝的中心乘法。固定 \(\sigma,s\) 时函数族随同支的 \(q\) 连续，因而可取有限网而不依赖任何可测标架选择。若将 \(\phi_q\) 再减去它在 \(q\) 的值，第一行误差至多乘二，其余行保持同型。也可只用 \(C^{1,1}\) 函数并删去含 \(s\) 的梯度代价。

## 1　逐支磨光以及扭转

在 \(K^3\) 上拉回 (1498)，同支时是各共同仿射代表到目标的最小距离，故关于 \(|\cdot|_a\) 为 1-Lipschitz，振幅至多 \(C a_+\)。在未加权的 \(\mathfrak a^3\) 内用光滑非负径向概率、半径 \(\sigma\) 作平移平均，记为 \(f_{A,\sigma}\)。零维时保持原值。有限仿射作用的线性部分正交，故仍为 \(\Gamma_A\) 不变。记 \(|b|_{a,*}^2=\sum_i a_i^{-2}|b_i|^2\)，则
\[
  \|f_{A,\sigma}-f_q\|_\infty\le C a_+\sigma,\quad
  |df_{A,\sigma}|_{a,*}\le 1,\quad
  \|\nabla f_{A,\sigma}\|_\infty\le a_+,\quad
  \|D^2 f_{A,\sigma}\|_\infty\le C a_+/\sigma .                      \tag{1500}
\]
第一项将 \(f_q\) 理解为拉回。第二项直接对每个固定方向取平均差商，第三、四项是未加权上端。没有对三轴分别选择不同的 Weyl 元。

若 \(\theta\) 将 \(A\) 分支送到 \(A'\) 分支，可择 \(n\in G\) 使
\(n\cdot(\theta A)\in S_{A'}\) 且 \(n K n^{-1}=K'\)。
前一条来自 (1474)，后一条由 (1475) 与在目标公共中心化子的单位分支中调整共同共轭得到。该映射在两份参数环面间既是未加权仿射等距，也是 \(a_i\) 等距，诱导规商间的扭转，任两选择只差目标的有限仿射作用。于是 \(f_{\theta q}\) 的磨光数据就是 \(f_q\) 的中心搬运。特别地，本构造不要求 \(\theta\) 保持起始分支，若要求**一条连续平坦路**连接扭转两端，仍须 [COMPONENT (1477)](COMPONENT.md) 的分支保持条件。

## 2　实际绕圈的导数计数

取 [JET (1492)–(1497)](JET.md) 的 \(M=C a_+\)，全体平坦三元组数据来自 (1500)。记所得光滑函数为 \(a_q\)，取
\[
       H_v(X)=\big(A_i(X;v)\big)_{i=1}^3,\qquad
       \phi_q(X)=\frac1V\sum_v a_q(H_v(X)).
                                                                    \tag{1501}
\]
同一起点三根绕圈共同共轭，故规不变，且 \(H_v(\theta\cdot X)=\theta H_v(X)\)。由上一节和 (1497)，(1499) 最后一行成立。\(Y\in\mathcal F\) 时所有 \(H_v(Y)\) 两两同时共轭。于是 (1500)、(1497) 及 \(s^2/\sigma\le\sigma\) 给出第一行。关于 \(q\) 的连续性由环面距离差的上界、固定卷积求导和 (1495) 的连续极值给出。后者取最大时只需 \(|w-z|\le 65P_0/k\)，可由 Lipschitz 界与 \(w=z\) 比较。

沿任意原表乘积测地线，记边速度模为 \(|\xi_e|\)，\(C(v,i)\) 为起点 \(v\) 的 \(i\) 方向整圈，则
\[
 \begin{split}
 |\dot H_{v,i}|^2&\le L_i\sum_{e\in C(v,i)}|\xi_e|^2,\qquad
 \left|\frac{d^2 H_{v,i}}{dt^2}\right|_{\mathbb E_i}
       \le C L_i\sum_{e\in C(v,i)}|\xi_e|^2,\\
 \frac1V\sum_v|\dot H_v|_a^2&\le \sum_e|\xi_e|^2,\qquad
 \frac1V\sum_v \big(|\dot H_v|^2+|\nabla_t\dot H_v|\big)
       \le C a_-^{-2}\sum_e|\xi_e|^2 .
 \end{split}                                                       \tag{1502}
\]
一阶由每个乘积微分项是等距搬运。二阶用边测地线的环境二阶导数至多为 \(C|\xi_e|^2\)，余下两次微分的交叉项至多为 \(C|\xi_e||\xi_{e'}|\)。协变二阶导数由切向投影得到。对起点平均时，每根 \(i\) 方向边计 \(L_i\) 次，\(a_i^2 L_i^2=V\)，所以带权式常数恰为一。代入 (1497)，用 Cauchy 和二阶链式法则，即得全域梯度与 Hessian 上端。对 Hessian 用同一速度的二次型上界即可控制算子范数。

## 3　管内斜率

在真平坦 \(Y\)，由 (1492)、(1497) 和 (1500)，
\[
 |\nabla a_q(H_v(Y))|_{a,*}\le 1+C a_+s/(a_-\sigma).
\]
与 (1502) 的精确带权式配对，得到同一常数的 \(|\nabla\phi_q(Y)|\) 上界。再从最近真平坦表沿短测地线用全域 Hessian 上端搬运梯度，即为 (1499) 第四行。更一般地，若 \(Y\) 真平坦，\(X\) 与 \(Y\) 的边距或规商距至多 \(r\)，则
\[
 \begin{split}
 |\phi_q(X)-f_q([Y])|
     &\le C a_+\sigma+
          \big(1+C a_+s/(a_-\sigma)\big)r+
                   C a_+ r^2/(a_-^2\sigma),\\
 \sigma=h^{1/5},\quad s=h^{2/5},\quad
 r\le P(L)h^{2/5}
 &\ \Longrightarrow\
 |\nabla\phi_q(X)|\le 1+P_1(L)h^{1/5},\qquad
 |\phi_q(X)-f_q([Y])|\le P_1(L)h^{1/5}.
 \end{split}                                                       \tag{1503}
\]
规商距情形先用规变移动 \(Y\)。这里 \(P_1\) 是只取决于输入多项式和群的固定多项式。确实 \(a_+\le L\)（写 \(V=mL_i L_j\)），\(a_+/a_-\le L\)，\(a_+/a_-^2=L^2/(m\sqrt V)\le L^{3/2}\)。若 \(P\) 还含固定对数幂，结论同样允许它们。在远离 \(q\) 所在分支的其它平坦分支，(1500) 的斜率首项为零，故 (1499) 的管内斜率主项一也可相应删去。
