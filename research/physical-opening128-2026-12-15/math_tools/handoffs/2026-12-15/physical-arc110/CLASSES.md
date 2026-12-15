# 同一原圆的片分类与多时刻联合近似

[第 109 轮 FLAT](../../2026-12-14/physical-bath109/FLAT.md) 给许多慢根及一把幅度一的慢符号。本页证明，在该稿热秩发散的分支，几乎整个热秩可在**同一个由片事件生成的空间**上读出。这些事件互不相交，概率接近相等，能保留空间平移不变性。同一分类还给任意固定多张间隔开的片的联合律。以下用 \(\|\cdot\|_{\rm HS}\) 表示 Hilbert–Schmidt 范数，概率密度的一范数取完整积分。

## 1　有限格的分类

取 [TRACE (17)](../../2026-12-14/physical-holonomy108/TRACE.md) 与 [FLAT (B13)](../../2026-12-14/physical-bath109/FLAT.md) 的单位首根转移 \(T\)，偶时间 \(l\)，片律 \(\pi\)，在 \(L^2(\pi)\) 的搬运 \(T_\pi\)，以及
\[
 A=T_\pi^{l/2}/\sqrt{K(l)},\quad k=A(x,y),\quad \xi_x=k(x,\cdot),
 \quad L(x,y)=\langle\xi_x,\xi_y\rangle,\quad
 d(x,y)=\sqrt{1-L(x,y)}=\|\xi_x-\xi_y\|/\sqrt2 .
\]
\(k\ge0,\ \|\xi_x\|=1\)，\(k^2\) 是两张对径片的真密度，参照 \(\pi^2\)。\(d\) 允许不同配置距离为零。取任意保持 \(\pi,k\) 的有限群，\(P_0\) 为它的平均。可以只取平凡群。沿用
\[
 \kappa=K(l)/K(2l),\quad X=\kappa K(l),\quad
 y_i=\kappa\nu_i^l,\quad Q=\sum_i y_i(1-y_i)^2 ,
\]
\(\nu_i\) 为 \(T\) 的本征值。记
\[
 e=\iint k^2d^2,\quad \rho=\|(I-P_0)A\|_{\rm HS}^2,\qquad
 z=e+Q/X+\rho .
\]
双积分底测度均为 \(\pi^2\)。有
\[
 \|k-\sqrt X L\|_2^2\le Q/X,\qquad
 \int(\sqrt{R_x}-1)^2\,d\pi\le Q/X,\qquad
 \int Z_x\,d\pi\le 2(e+Q/X)
 \tag{C1}
\]
其中 \(R_x=X\int L(x,y)^2\,d\pi(y)\)，\(Z_x=X\int L(x,y)^2d(x,y)^2\,d\pi(y)\)。第一式按谱逐项，第二式用行的反三角不等式，第三式用 \(d\le1\)。

**结论。** 当 \(z\) 充分小时，存在不交的点规变不变、上述群不变的事件 \(A_1,\ldots,A_r\)，其概率 \(p_i\) 满足
\[
 \begin{split}
 1-\sum_i p_i+\sum_i\Pr\{X_0\in A_i,X_{l/2}\notin A_i\}
       &\le C z,\qquad 1/4\le Xp_i\le2,\\
 \sum_i (\sqrt{p_i}-1/\sqrt X)^2&\le C z,\qquad |r/X-1|\le C\sqrt z,\\
 \Pi(x,y)=\sum_i\frac{1_{A_i}(x)1_{A_i}(y)}{p_i},\qquad
 \|k-\Pi/\sqrt X\|_2^2&\le C z .
 \end{split}                                                     \tag{C2}
\]
\(C\) 是绝对常数。各事件均可按同一真实转移核构造，不要求其复杂度有界。

**证明。** 固定 \(a=1/64\)。称 \(x\) 合格，若
\[
    .99\le\sqrt{R_x}\le1.01,\qquad Z_x\le a^2/100,\qquad
    \|(I-P_0)\xi_x\|^2\le a^2/2 .
\]
由 (C1)、对称性以及 \(\int\|(I-P_0)\xi_x\|^2=\rho\)，不合格质量至多 \(C z\)。对合格 \(x\)，以 \(d\) 取闭球，
\[
 X\pi B(x,a)\ge R_x-Z_x/a^2>.96,\qquad
 X\pi B(x,7a)\le R_x/(1-49a^2)^2<1.1 .
\]
若两合格点满足 \(2a<d(x,y)\le6a\)，两只半径 \(a\) 球不交且均在第一点的 \(7a\) 球内，矛盾。因此合格点之间 \(d\le2a\) 是等价关系。每一类是一个球与合格集之交，类数有限，因为每类取一中心，其半径 \(a\) 的全球互不相交。群作用保持合格性，且
\(d(x,gx)\le\sqrt2\|(I-P_0)\xi_x\|\le a\)，所以每一类各自不变。点规变不改变行。先去掉零质量类。

记 \(D\) 为落在同一合格类的点对集。跨类的合格对距离大于 \(2a\)，所以 \(\int_{D^c} k^2\le C z\)。在 \(D\) 上 \(L\ge1-4a^2\)，故
\[
 X\int_D(1-L)^2\le C\int Z_x\,d\pi,\qquad
                  \|k-\sqrt X 1_D\|_2^2\le C z .
\]
用每行的范数即得 \(\sum p_i(1-\sqrt{Xp_i})^2\le C z\)。删去 \(Xp_i<1/4\) 的总质量至多 \(4Cz\)，保留类全在相应的 \(7a\) 球内。对删后集合仍有同阶的核平方误差，因为与删去类相碰的 \(k^2\) 质量至多两倍所删质量。保留类满足
\[
 \sum_i(\sqrt{p_i}-1/\sqrt X)^2\le4\sum_i p_i(1-\sqrt{Xp_i})^2,
 \qquad
 \|\sqrt X 1_D-\Pi/\sqrt X\|_2^2=\sum_i(Xp_i-1)^2/X\le C z
\]
这里 \(D\) 已换成保留集合。再用反三角不等式和上述质量界，得到 (C2)。\(\square\)

还可把类数误差改为线性。令 \(R\) 为 \(\sqrt X A\) 在本征值至少 \(1/2\) 处的谱投影。对每个 \(y\ge0\)，
\[
 (\sqrt y-1_{y\ge1/4})^2\le4y(1-y)^2,\qquad
 |1_{y\ge1/4}-(2y-y^2)|\le4y(1-y)^2 .
\]
由 \(\sum y=\sum y^2=X\) 得 \(|\operatorname{rank}R-X|\le4Q\)，且
\[
   |r-\operatorname{rank}R|\le\|\Pi-R\|_{\rm HS}^2\le C X z .
\]
另一方面 \(X\int_D(1-L^2)\le C\int Z_x\,d\pi\)。将各类上的 \(k^2\) 换成 \(XL^2\)，总绝对误差至多 \(2\sqrt{Q/X}\)。故
\[
 \boxed{\quad |r/X-1|\le C z,\qquad
  \sum_i |p_i-1/X|\le4\sum_i|p_i-Xp_i^2|
              \le C(z+\sqrt{Q/X}).\quad}                            \tag{C3}
\]
也可再删去 \(Xp_i\) 不在 \([1-\eta,1+\eta]\) 的类，损失质量及类数除以 \(X\) 均至多 \(C z/\eta^2\)。下文除非说明不作这步删除。

## 2　间隔开的任意有限张片

把未分类点都归入第零类。在同一圆上，由 (C2) 对任意 \(0\le t\le l\) 的整数时距都有
\[
     \Pr\{\text{两片不在同一个非零类}\}\le C z .                     \tag{C4}
\]
事实上每一类的两片同中概率为 \(\operatorname{Tr}(T^t M_i T^{l-t}M_i)/K(l)\)，\(M_i\) 为乘指标函数。展开为非负谱和，交换两指标的算术几何平均在 \(t=l/2\) 处取小。端点可直接按边缘计算。

给 \(n\ge2\) 个时间点，间隔为 \(s_1 l,\ldots,s_n l\)，皆为正整数，\(\sum s_i=1\)。记 \(\mathcal P\) 为真联合律，取
\[
 \mathcal U_n=\frac1r\sum_{i=1}^r \pi_i^{\otimes n},\qquad
       \pi_i=\pi(\,\cdot\mid A_i),\qquad
       R_s^2=\sum_k(y_k^s-\sqrt{y_k})^2 .
\]
同一张原圆，完整片各自可读。则
\[
 \boxed{\displaystyle
 \|\mathcal P-\mathcal U_n\|_1
 \le Cn(z+\sqrt{Q/X})+\frac C{\sqrt X}\sum_{i=1}^n R_{s_i}.}          \tag{C5}
\]
写 \(P_s=\kappa^s T_\pi^{sl}\)，两种密度分别为
\(\prod_i P_{s_i}(x_i,x_{i+1})/X\) 和 \(\prod_i\Pi(x_i,x_{i+1})/r\)。下标循环。先给两者都除以 \(X\)，改分母只付 \(|r/X-1|\)。为免每段平方开根，把两密度逐点共同下控为 \(\prod_i \min(P_{s_i},\Pi)/X\)。由 \(\Pi^2=\Pi\) 及所有因子逐点非负，第二密度损失的总质量至多
\[
 \sum_i \frac1X\int(\Pi-P_{s_i})_+(x,y)\,\Pi(x,y)\,d\pi^2.
\]
第一密度到共同下端的损失至多另加 \(|r/X-1|\)。对每个求和项有
\[
 \frac1X\int|\Pi-P_s|\Pi\le
 \frac1X\int|\Pi-XL|\Pi+\frac{\sqrt r}X(R_s+\sqrt Q)
 \le C(z+\sqrt{Q/X}+R_s/\sqrt X).                                  \tag{C6}
\]
第一步由 \(\|P_s-\sqrt X k\|_{\rm HS}=R_s\) 和 (C1)。第二步在同类内用
\(X\int_D(1-L)\le C\int Z_x\,d\pi\)、\(\Pi\le4X\) 及
\(X^{-1}\int_D|\Pi-X|\Pi=\sum_i|p_i-1/X|\)，再用 (C3)。结论对联合读数整体成立，无需先做张量分解。特别两片对径时 \(R_{1/2}=0\)。若把 \(P_s\) 当作对 \(\pi\) 的 Markov 转移来算，会换掉真实联合律。

## 3　同一批类别的整个线性空间

置 \(d_i=\Pr(X_{l/2}\notin A_i\mid X_0\in A_i)\)。任取 \(0<\theta<1\)，仅保留 \(d_i\le\theta\) 的类。由 (C2) 至多再删去 \(C X z/\theta\) 类。保留类指标张成的实空间记 \(V_\theta\)。对所有 \(f\in V_\theta\) 同时有
\[
  \|f(X_0)-f(X_{l/2})\|_2^2\le4\theta\|f\|_\pi^2 .
\]
因为不同类相碰时平方差不超过两端平方和的两倍。对 \(H,m,b\) 如 [原热浴 (B1)](../../2026-12-14/physical-bath109/CHAIN.md)，沿用其 (B5) 得
\[
  \|\mathbf1_{(\delta/m^2,\infty)}(H) f(X_0)\|_2^2
       \le C(1+b/\delta)\theta\|f\|_\pi^2 \quad(f\in V_\theta).        \tag{C7}
\]
例如 \(\theta=\sqrt z,\ \delta=z^{1/4}\) 时，若 \(z\downarrow0\) 且 \(b\) 有界，保留 \((1-o(1))X\) 个全程适用的事件，相应的乘法封闭空间在低窗投影下近于等距。同时删去 \(Xp_i\) 与一相差超过 \(z^{1/4}\) 的类也不改变此结论。若 \(z=0\)，保留所有正质量类并取任意正窗口。未计入丝毫关于时间热浴的额外假设。

上述结论对覆盖整个时间方向的 [原网 (18)](../physical-wilson110/ROUND.md) 也可迁移。对 \(V_\theta\) 中单位向量，\(\|f\|_\infty^2\le4X\)，(B5) 的平滑 \(h=A_0B^{m^2}f\) 仍满足此界。因此 (C7) 对 \(D=I-P\) 成立时须在右侧另加 \(C m^2 X\epsilon_a/\delta\) 倍 \(\|f\|_\pi^2\)，按固定物理层先取原极限即消失。

## 4　应用到物理层序列

沿用 [ODD (B8)](../../2026-12-14/physical-bath109/ODD.md) 的时间、空间、费用上端、真实有标记原格及限序。在 \(X_j\to\infty\) 的任一子列上，可按每个物理层**预先指定**一个固定有限有理空间平移群，三轴半移可同时放入，也可让其分母随 \(j\) 变化。按该群取 \(P_0\)。由 [第 107 轮 (3)](../../2026-12-14/physical-mark107/README.md) 和[整数标记 (6)](../../2026-12-13/physical-shift87/INTEGER.md)，\(\rho\) 的原极限至多 \(C/X_j\)，常数对已取限的群大小一致。这里先固定分母后沿原历史对齐加细，不直接声称包含每张微观格上所有格距平移。

用 (B17) 和 (C1)，
\[
 \overline z_j\le C\left(b_j(\log X_j)^{-1/3}+X_j^{-1/2}\right),\qquad
 R_{s}^2=O_{s}(1)\quad(0<s\le1)
\]
其中第二项按原上极限理解，常数在正紧段一致。\(b_j\) 是首指数，区别于 (C7) 的相碰速率 \(b\)。故 (C5) 同时覆盖有限个宏观时刻。更一般地，若 \(s_i\ge A(\log X_j)^{-1/3}\)，\(A\) 固定充分大，则由 [#106 短端 (4)](../../2026-12-14/physical-hotrisk106/README.md) 对 \(2s_i,1/2+s_i,1\) 的估计可取 \(R_{s_i}=O(X_j^{1/4})\)。因此当 \(n=o((\log X_j)^{1/3})\) 时仍有整个联合误差趋零；若 \(b_j\to0\)，可到 \(n=O((\log X_j)^{1/3})\)。分别要求所列的间隔，实际格步可用邻近整数并留出固定倍余量。

这是一项冷端**必要结构**。类可以很复杂，允许随层、随裸格变化。特别地，(C7) 检查的是全局片函数。排除真实圆上这种分割可排除相应的发散子列，单取几把低次局域场词未必读出这些类。热秩有界的分支仍要单独处理。在[单片符号 (S6)](SIGNS.md) 中，读数沿一条半移变号，若该半移已放入 \(P_0\)，则与本页所有类别严格正交。
