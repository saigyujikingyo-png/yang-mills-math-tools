# 一张中片把两场路径读数固定到 \(1/2\)

只用三套普通的观测后验。以下是 [Drift](Drift.md) 的另一套布局。它有一个有限格、无标签且不需预先判号的下端。

## 1　改变独立对照的方式

取 \(t=1/4\)，三张片依次为 \(X,Z,Y\)（此页以 \(L\) 表示对数热秩，片名 \(X\) 不作热秩）。时间间隔为 \(t,t,T-2t\)。令 \(A=(X,Y)\)。在同一空间上取
\[
 p=\text{峰圆三片律},\qquad
 q=\text{周长 }4t\text{ 的三片律},\qquad
 r=p_A\otimes p_Z .
\]
三片都在同一段 \(2t\) 内。因为真桥相同，\(p_{Z|A}=q_{Z|A}\)。特别 \(r_A=p_A\)。定义
\[
 B'=\log\frac{p^2}{qr}=\log\frac{p_A}{q_A}+i_p(A:Z),\qquad
 B=\log\frac{p_A^2}{q_A(p_X\otimes p_Y)} .
\]
\(B\) 恰为 [CP1](Price.md) 的时距 \(2t\) 版本。逐样本的三变量链式给
\[
 B'-B=i_p(X:Z\mid Y)+i_p(Y:Z\mid X)-i_p(X:Y\mid Z).           \tag{CM1}
\]
这里唯一带负号的条件信息正好只含**长补弧**。写
\(b_v(x,y)=\log[W_v(x,y)/\sqrt{D_T(x)D_T(y)}]\)，则
\[
 i_p(X:Y\mid Z)=b_{T-2t}(X,Y)-b_{T-t}(X,Z)-b_{T-t}(Z,Y).
\]
因此当 \(1\le T-2t,\ F(1)\le F(T)\) 时，CP2 给
\[
 0\le I_p(X:Y\mid Z)\le 2ct,\qquad
 E_p B'\ge L-6ct.                                                \tag{CM2}
\]
更紧地，先将 CM1 中的负项合入 CP1 的 \(2b_{T-2t}\)，得到
\[
 \begin{aligned}
 B'-L
   &=\sum_{(U,V)=(X,Z),(Z,Y),(X,Y)} b_{T-|U-V|}(U,V)
                         +i_p(X:Z\mid Y)+i_p(Y:Z\mid X),\\
 E_p B'&\ge L-4ct=L-c,\qquad
 E_p(L-B')_+\le4ct+5 .
 \end{aligned}                                                   \tag{CM3}
\]
\(|U-V|\) 只指对应片位的时间差。三个长弧项负部各用 \(E\exp(-cb-b_{T-b})\le1\)（此处 \(b=t,2t\) 为短间距），两个信息密度各付一。每个有限格都可另以任意独立律 \(\tilde r=\alpha_A\otimes\gamma_Z\) 替换 \(r\) 来取均值下端，因只增加 \(D(p_A\|\alpha_A)+D(p_Z\|\gamma_Z)\)。后面路径等式仍取指定 \(r\)。

还有一个只用少量热迹和正转移的直接证明，见 [CT5–7](Doubling.md)。这里先给带号的对照。在原主峰条件下，[TP4](../physical-profile292/Path.md) 对前两个条件信息各给 \(o_{L^1}(L)\)：非空号已被第三点击中，空号的三点若在同一连续同号段也被击中。只含近两点而漏第三点的事件需短弧换号或绕长弧，用 [SR6](../physical-relay290/Time.md) 和 PI6 付 \(O(ct+\eta)+o(1)\) 概率。故
\[
                        E_p|B'-L|=o(L).                          \tag{CM4}
\]
先固定 \(q_{\rm grid}\) 足够大使两道间隔各不少于八弧，再按原限序取极限。CM2–3 本身不需要 SR4 分色。

**不依赖标签的指数尾。** 先把 \(Y\) 积掉。在 \(q\) 下 \((X,Z)\) 的密度为 \(W_t W_{3t}/F(4t)\)（逐点）。任意独立 \(\tilde r=\alpha_A\otimes\gamma_Z\) 投影后仍是乘积。由亲和度投影、Cauchy 和 \(\|W_v\|=e^{cv}\)，
\[
 \begin{split}
 E_p\exp[-\tfrac12\log(p^2/(q\tilde r))]
   &=\operatorname{Aff}(q,\tilde r)\\
   &\le \frac{\int \sqrt{\alpha_X(x)\gamma_Z(z)}
                           \sqrt{W_t(x,z)W_{3t}(x,z)}\,dx\,dz}{\sqrt{F(4t)}}
      \le \frac{e^{2ct}}{\sqrt{F(4t)}} .                           \tag{CM5}
 \end{split}
\]
这里对照取正密度。奇异独立律先只取对共同片底的绝对连续部分，亲和度上端仍成立。于是 \(p\{B'<L-c-2l\}\le e^{-l}\)。其实只要求对照的 \((X,Z)\) 为积。CM5 直接给 CM3 的均值下端，但 CM3 保留了各修正项的符号。

## 2　两个时段都只算两种预测

沿 [CD1](Drift.md)，**先揭满 \(A\)，再揭 \(Z\)**。各段内部可以任意分组，一组也可。三律的全部观测使用同一份 \(p\) 起点和同一组噪声。第一段 \(m_r=m_p\)，第二段 \(m_q=m_p\)。这是条件在两端已读满后桥相同的结果，同时对三片从零加噪一般不成立。因而
\[
 {\cal I}=\frac12\sum_H\int_0^\infty |m_q-m_r|^2 ds,\qquad
 B'={\cal I}+N,\quad E_p N=0,\quad E_pN^2=2E_p{\cal I}.            \tag{CM6}
\]
两项均在同一个路径内计一次。第二段 \(q\) 只需给 \(X,Y\) 的真 \(2t\) 桥，\(r\) 只需单张峰圆片。没有 \(p\) 的三片后验。由 CM4、CM6 及 \(E_p{\cal I}=E_p B'\)，
\[
 \frac{\cal I}L\ \longrightarrow 1\quad\text{在 }L^1(p)\text{ 内},
 \qquad E_p{\cal I}\ge L-c.                                      \tag{CM7}
\]
以 CD3 的 \(1/4\) 口径即 \(\Lambda/L\to1/2\)。在两片任意读序中 CD3 还有非负残差，两者的实际 \(r\) 和过滤不同。

**有限格下尾。** 对任何 \(0<e\le1,l>0\)，
\[
 \Pr_p\left\{{\cal I}<\frac{L-c-2l-l/e}{1+e}\right\}\le 2e^{-l}.
                                                                    \tag{CM8}
\]
用 CM5，及噪声项指数鞅给 \(\Pr(N>e{\cal I}+l/e)\le e^{-l}\)。无需等到 \(E B'\) 的上端成立。若提前停止揭示，还须估计未给余量。

## 3　一个真正的简单对照，观测次序完全自由

**进一步消去。** 令
\[
          s_0=q_A\otimes p_Z .
\]
这个对照只用一只普通 \(4t\) 圆的两张对径片，再独立取一只普通 \(T\) 圆的一张中片。由于 \(p/q\) 只读 \(A\)，有
\[
                  qs_0^{-1}=p/r,\qquad
 B'=\log(p/s_0),\qquad
 \operatorname{Aff}(p,s_0)=\operatorname{Aff}(q,r).               \tag{CM9}
\]
于是单比版 CM6 的次序**完全自由**。即对任意共同无前视分组，在 \(p\) 下
\[
 {\cal V}=\frac12\sum_H\int|m_p-m_{s_0}|^2 ds,\quad
 E_p{\cal V}=E_p B',\qquad E_p(B'-{\cal V})^2=2 E_p B'.          \tag{CM10}
\]
CM7–8 全部成立。两阶段的价值是不用三片后验。任意次序要算三片后验，只用 \(q,r\) 的分离预测不再自动相等。

**普通格原理。** 暂时撤去主峰和 S1。给同一空间任意真正正核，普通圆周长 \(s=4t>0\)，\(A\) 两端分开 \(s/2\)，\(Z\) 为其间任一严格内部片。写 \(B_A(dz)\) 为给定 \(A\) 的真桥。若 \(\alpha\) 是任意两端分布，\(\nu\) 是任意单片分布，则
\[
 \boxed{\quad\operatorname{Aff}(\alpha_A B_A,q_A\otimes\nu)
       \le K(s)^{-1/2},\qquad
 D(\alpha\|q_A)+I_{\alpha B}(A:Z)\ge\log K(s).\quad}                \tag{CM11}
\]
此处 \(K(s)=\operatorname{Tr}U_s\) 使用首根归一。交换根号下的 \(\alpha_A\) 与 \(q_A\)，左端等于 \(\operatorname{Aff}(q_A B_A,\alpha_A\otimes\nu)\)。投影至 \(X,Z\)，在两段真实弧 \(v,s-v\) 上分别用 Cauchy 及首根归一的算子范数一，得第一式。取 \(\nu=(\alpha B)_Z\)，由 Jensen 得第二式。常数不可在全体正半群上提高，取 \(d\) 点等权极慢翻转 \(U_t=P+e^{-\epsilon t}(I-P)\)，\(P\) 为常数投影，\(\epsilon\downarrow0\)。取 \(\alpha=q_A\)，则 \(K(s)\to d\)，互信息趋 \(\log d\)。单点情形恰取等。没有假定 \(\alpha\) 是另一只圆，这允许为上界另挑便宜的辅助端点律。若 \(\alpha\) 选得与真短圆端片相差太远，第一项仍要实付。
