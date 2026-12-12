# 慢位移的二阶矩，含原电余项的精确值

本页求 [KERNEL (E2)](KERNEL.md) 中与快中点和体积有关的一份电矩。这个矩可接到下一阶慢动能的计算，和 [REDUCTION (E17)](REDUCTION.md) 的三阶角向项是两种不同读数。记号对应同轮 small-shape73 的 METRIC (1094)–(1097)。下文所有式子仅涉及已经给出的电核系数及有限格快基态。

用 (E11) 的独立 \(\xi,d_z,\bar z\)，\(v=I_0\xi+d_z\)。记 \(t_p=\ell(p)\omega'(\ell(p))=\sqrt{\ell(p)/(4+\ell(p))}\)，
\({\cal M}_p(\zeta)=\operatorname{Tr}_{E_p} M_{hh}(\widehat\zeta;p)\) 由 [FREEZE (C15)](../small-coulomb72/FREEZE.md) 给出。沿用 [SCALAR](SCALAR.md) 的单色矩阵 \(P,U,U^+\)，以及 \(c=c_{\rm ad}d,t_\rho\)。令
\[
  u_i=U_{ee}=\frac1V\sum_{p\ne0}t_p(1-\ell_i/\ell)
            \quad(e\text{ 沿 }i\text{ 方向}),\qquad
  b_i=\frac{t_\rho}{2d}(1-u_i)-\frac{c_{\rm ad}}8
                            +\frac{c_{\rm ad}}{12}u_i .
\]
对任意 \(\zeta\in\mathfrak g^3\)，有
\[
 \boxed{\begin{split}
 R_{\rm el}(\zeta)
  &:=V\,\mathbf E[((\zeta\cdot\xi)^2-|\zeta|^2) C_0(v)]\\
  &=\tfrac14\sum_{p\ne0}{\cal M}_p(\zeta)
       +\tfrac{c_{\rm ad}}{48}|\zeta|^2+V\sum_i b_i|\zeta_i|^2 ,
 \end{split}}                                                        \tag{E28}
\]
以及
\[
 \boxed{\begin{split}
 {\cal D}_{\rm el}(\zeta)
  &:= V\,\mathbf E[((\zeta\cdot\xi)^2-|\zeta|^2)
                  (C_0(v)+{\cal H}(M(\bar z),v))]\\
  &=\tfrac14\sum_{p\ne0} t_p^{-1}{\cal M}_p(\zeta)
       +\tfrac{c_{\rm ad}}{48}|\zeta|^2+V\sum_i b_i|\zeta_i|^2 .
 \end{split}}                                                        \tag{E29}
\]
取 \(C_0\) 的无磁均值来代替 (E28) 会使左侧变零。即使是与背景无关的 \(C_0\)，这里仍要保留它和慢位移的相关。

## 1　沿常值方向对协方差求导

令 \(P_{0,i}\) 为沿 \(i\) 方向的单色常值边投影，即 \(P_0=\sum_i P_{0,i}\)。由 (E24) 对任意横向实对称方向 \(S'\) 求导，
\[
 D C(P-U)[S']=\tfrac18{\mathfrak M}(P,S')+
          \sum_e \left[\tfrac{t_\rho}4(1-u_e)
                        -\tfrac c{16}+\tfrac c{24}u_e\right]S'_{ee}.
                                                                    \tag{E30}
\]
这里用到 \(p_e+2(r-s_e)=1\)。定义 \(C(S)\) 的公式是 \(S\) 的二次多项式，在所需常值方向附近协方差仍为正。

由逐轴反射及颜色不变性，\(R_{\rm el}(\zeta)\) 是三个 \(|\zeta_i|^2\) 的线性组合。反射保持 \(C_0\) 可从 (E4)–(E6) 看出，规变顶点表反射、反向边取逆均保持弦价，顶点零均值空间和体积不变。颜色单方向的系数可在全部正交颜色上求和再除以 \(d\)。对慢高斯的第 \(i\) 个三维指标分量，把颜色协方差从 \(I_d\) 变为 \((1+s)I_d\)，其密度在 \(s=0\) 的导数是原密度乘 \((|\xi_i|^2-d)/2\)。故
\[
          R_{\rm el}(\zeta)=\frac{2V}{d}\sum_i
                     |\zeta_i|^2 D C(P-U)[P_{0,i}] .
\]
另一方面，(E4) 的交替性使
\(\langle b,M(w)b\rangle=\langle w,M(b)w\rangle\)。由 (E19) 对单位颜色向量 \(e_a\) 有
\[
  \frac Vd{\mathfrak M}(P,P_{0,i})=
       \operatorname{Tr}_E M(\widehat{\zeta^{i,a}}),\qquad
         \zeta^{i,a}_j=\mathbf1_{i=j} e_a .
\]
确实右端对每个单位颜色取相同的值，按颜色平均等于左端。将这些迹按 \(|\zeta_i|^2\) 合并，常值块给 \(c_{\rm ad}|\zeta|^2/12\)，快块给 \(\sum_{p\ne0}{\cal M}_p(\zeta)\)，跨轴项按格反射成对消失。由 (E30) 即得 (E28)。

## 2　非常值中点

用 \(\xi\) 的标准四阶矩先对 \({\cal H}\) 积分，(E29) 与 (E28) 的差为
\[
     V\,\mathbf E\langle I_0\zeta,M(\bar z) I_0\zeta\rangle
         =\mathbf E\langle\bar z,M(\widehat\zeta)\bar z\rangle
         =\tfrac14\sum_{p\ne0}(t_p^{-1}-1){\cal M}_p(\zeta).
\]
第一式还用 \(\xi\) 独立于 \(\bar z,d_z\)，第二式用交替性，第三式用 (E11)。这证明了 (E29)。

## 3　极端形状的尺度检验

固定 \(L_2,L_3\ge4\)，令 \(L=L_1\to\infty\)，写 \(|\zeta_\perp|^2=|\zeta_2|^2+|\zeta_3|^2\)。对纯长轴非零 \(p\)，(C15) 给
\({\cal M}_p=c_{\rm ad}(\tfrac1{12}+\ell^{-1})|\zeta_\perp|^2\)，长轴方向的贡献严格为零。其余动量的 \(\ell\) 有正下端，贡献至多 \(C_{L_2,L_3,G}L|\zeta|^2\)。在 \(-\pi\le p_1\le\pi\) 内，
\[
       \ell^{-1}=p_1^{-2}+O(1),\qquad
       t_p^{-1}(\tfrac1{12}+\ell^{-1})=2|p_1|^{-3}+O(|p_1|^{-1}).
\]
因此
\[
 \begin{split}
   R_{\rm el}(\zeta)
     &= \frac{c_{\rm ad}}{48}L^2|\zeta_\perp|^2+O(L|\zeta|^2),\\
   {\cal D}_{\rm el}(\zeta)
     &=\frac{c_{\rm ad}\,\zeta_{\rm R}(3)}{8\pi^3}L^3|\zeta_\perp|^2
                              +O(L\log L\,|\zeta|^2).
 \end{split}                                                        \tag{E31}
\]
这里 \(\zeta_{\rm R}(3)=\sum_{j\ge1}j^{-3}\)，两份正负频率分别计数。第一式可用 \(\sum_{j=1}^{L-1}(4\sin^2(\pi j/L))^{-1}=(L^2-1)/12\)，由 \(\sum_{j=0}^{L-1}\cot(t+\pi j/L)=L\cot(Lt)\) 求导、消去零项得到。这些是有限系数在长盒中的行为，不是整个慢动能的渐近结论。

## 4　任意长宽比的严格正性

两个电矩有同号的体积下端，而且去掉常值块产生的 \(c_{\rm ad}/48\) 后仍严格为正。所有 \(L_i\ge4\) 上，
\[
 \boxed{{\cal D}_{\rm el}(\zeta)\ \ge\ R_{\rm el}(\zeta)\
   \ge c_{\rm ad}\left(\frac1{48}+\frac V{560}\right)|\zeta|^2.}       \tag{E32}
\]
取表示空间上的归一 Hilbert–Schmidt 范数。由
\(c_{\rm ad}d=\sum_{a,b}\|[T_a,T_b]\|^2
\le4\sum_{a,b}\|T_aT_b\|^2=4t_\rho\)，及 \(0\le u_i\le1\)，
有 \(b_i\ge-c_{\rm ad}u_i/24\)。这一步对可约表示仍有效。

固定方向 \(i\) 和单位颜色 \(\zeta^{i,a}\)。在含零动量的均匀律下，令
\[
 s=\ell_i,\qquad y=\sum_{j\ne i}\ell_j,\qquad
 w=\frac y{s+y}\quad (w=0\text{ 若 }s+y=0),\qquad
 \mathbf E_w F=\frac{\mathbf E(wF)}{\mathbf E w}.
\]
变量 \(s,y\) 独立，\(\mathbf E s=2,\ \mathbf E y=4,\ \mathbf E y^2=20\) 由每个坐标的余弦均值与二阶矩给出。因 \(s+y\le12\)，有 \(\mathbf E w\ge1/3\)。
在加权律下几乎处处 \(y>0\)。给定这样的 \(y\)，权重关于 \(s\) 递减，故 \(\mathbf E_w(s\mid y)\le2\)。相对于 \(y\) 乘原概率再归一的分布，加权律的 \(y\) 边缘密度比正比于 \(\mathbf E_s[(s+y)^{-1}]\)，也递减，故 \(\mathbf E_w y\le\mathbf E y^2/\mathbf E y=5\)。两处都只用递增与递减函数的协方差非正。于是
\[
 \mathbf E_w t_p\le\sqrt{7/11}<4/5,\qquad
 \mathbf E_w\frac{1-s/4}{s+y}\ge \mathbf E_w\frac1{2(2+y)}\ge\frac1{14}.
\]
第一式用 \(r\mapsto\sqrt{r/(4+r)}\) 的单调凹性。第二式先在给定 \(y\) 时用 \(s\mapsto (1-s/4)/(s+y)\) 的递减凸性，再对 \(y\) 用凸性。

由 (C15)，\({\cal M}_p(\zeta^{i,a})=c_{\rm ad}w(1/12+(1-s/4)/(s+y))\)。将此式、\(u_i=\mathbf E w\,\mathbf E_w t_p\) 和 \(b_i\) 的下端代入 (E28)，逐轴有
\[
 R_{\rm el}(\zeta^{i,a})-\tfrac{c_{\rm ad}}{48}\ge
 \frac{c_{\rm ad}V}{48}\,\mathbf E w
  \left(1+12\mathbf E_w\frac{1-s/4}{s+y}-2\mathbf E_w t_p\right)
 \ \ge\ \frac{c_{\rm ad}V}{560}.
\]
(E29) 再用 \(t_p\le1\) 即得 (E32)。

更精确地，令 \(S_{\nu,i}=\sum_{p\ne0}(1-\ell_i/\ell)\ell^{-\nu/2}\)，则一致于全部周期有
\[
 \begin{split}
 R_{\rm el}(\zeta)-\tfrac{c_{\rm ad}}{48}|\zeta|^2
     &\asymp_{G,\rho}\sum_i S_{2,i}|\zeta_i|^2,\\
 {\cal D}_{\rm el}(\zeta)-\tfrac{c_{\rm ad}}{48}|\zeta|^2
     &\asymp_{G,\rho}\sum_i S_{3,i}|\zeta_i|^2 .
 \end{split}                                                       \tag{E33}
\]
事实上 \(1/3\le1+\ell/12-s/4\le2\)，且 \(2\le t_p^{-1}\sqrt\ell\le4\)。
故 (E28)、(E29) 中第一项分别与上述两个和同阶。又 \(S_{\nu,i}\ge V/(3\cdot12^{\nu/2})\)，故 \(V|b_i|\le C_{G,\rho}V\) 在上界中可直接吸收。为得下界，把第一项写回左边读数减去 \(V b_i\)，用 (E32) 以左边读数控制 \(V|b_i|\) 即可。这一正性只对指定电矩成立，尚未计其余慢动能项的符号。
