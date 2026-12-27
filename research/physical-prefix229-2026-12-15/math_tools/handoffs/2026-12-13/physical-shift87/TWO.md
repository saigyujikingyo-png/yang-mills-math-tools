# 同一张普通大圆，换位费用只需两张片

本页对任一有限盒给出精确比较。时间圆周长 \(R\)，时间转移 \(T\) 取实际的正对称核，归一与否均可。\(K_d=T^{d/a}\) 计全部所需中间片、时间链接及 Gauss 投影，\(Z=\operatorname{Tr}T^{R/a}\)。\(U\) 是任一空间整格平移，保测且与 \(T\) 交换。令
\[
 \begin{split}
 P_d(dx\,dy)&= K_d(x,y)K_{R-d}(y,x)\,dx\,dy/Z,\\
 F&=\operatorname{Tr}(T^{R/a}U)/Z,\qquad
 B_d=d_H^2(P_d,P_d^U),\\
 P_d^U(dx\,dy)&= K_d(x,Uy)K_{R-d}(Uy,x)\,dx\,dy/Z .
 \end{split}
\]
约定 \(d_H^2=\int(\sqrt p-\sqrt q)^2\)。\(P_d\) 是同一张圆上两张完整片的真联合律。星号或逆号选法不影响下面的距离。Wilson 作用在有限格上核严格正。

取两条整带，宽度任意，两条自由空隙分别为 \(b,c\)，满足 \(0<b\le c\)。记两带的真实联合律为 \(P\)，将第二带整个沿 \(U\) 搬动的律为 \(P^U\)。有
\[
 \boxed{\displaystyle
 B_b\ \le\ d_H^2(P,P^U)\ \le\ 2B_b,\qquad
 D_{\rm KL}(P\Vert P^U)\ \le\ 2D_{\rm KL}(P_b\Vert P_b^U).}          \tag{39}
\]
因而可用同一普通圆上**近空隙两端**的读数替代两条带。右侧只要一个上端，不涉及不同圆周长的比值。

## 1　保留一条自由弧的代价

对 \(P_d\) 记
\[
  r=K_d(x,Uy)/K_d(x,y),\qquad
  s=K_{R-d}(Uy,x)/K_{R-d}(y,x).
\]
由卷积和对称性，
\[
   E r=E s=F,\quad E rs=1,\quad
   E(1-\sqrt{rs})^2=B_d,\quad
   E(\sqrt r-\sqrt s)^2=B_d-2(1-F).
\]
故 \(2(1-F)\le B_d\)。令
\(L_d=E(1-\sqrt r)^2,\ C_d=-E\log r\)。有 \(C_d\ge-\log F\ge0\)，\(C_d+C_{R-d}=D_{\rm KL}(P_d\Vert P_d^U)\)。两量 \(L_d,C_d\) 均随 \(d\) 非增。事实上，取间距 \(d,d',R-d-d'\) 的三片，权只改第一段为 \(r\)。积分中间片后，所余两片的权比即 \(K_{d+d'}(x,Uz)/K_{d+d'}(x,z)\)，由条件 Jensen 即得。两比值的均值同为 \(F\)，这里允许单段改权后总质量不为一。

作换元 \((x,y)\mapsto(Uy,x)\)，\(P_d\) 与 \(P_d^U\) 对换，同时 \(r,s\) 各变为倒数。因而 \(E\sqrt r\,s=E\sqrt r\)。由算术几何均值，
\[
      E\sqrt{rs}\le E\sqrt r\,(1+s)/2=E\sqrt r,\qquad
      L_d=1+F-2E\sqrt r\le B_d-(1-F).                            \tag{40}
\]
没有把一条弧的条件似然比与另一条的比值视作独立。

## 2　合上两条弧

只移动第二带，内权不变。令 \(r_b,s_c\) 为两条自由弧的上述比值，方向一正一反，\(dP^U/dP=r_b s_c\)。逐个积分另一带，仍有 \(E r_b=E s_c=F\) 和
\(E(1-\sqrt{r_b})^2=L_b,\ E(1-\sqrt{s_c})^2=L_c\)。各令 \(d_r=(1+r_b)/2-\sqrt{r_b},\ d_s=(1+s_c)/2-\sqrt{s_c}\)。在原场上事先搬第二带，翻转空间平移号，由可逆性和单段换元有
\(E(d_r s_c)=E d_r=L_b/2\) 及 \(E(d_s r_b)=E d_s=L_c/2\)。例如 \(E\sqrt{r_b}\,s_c\) 积掉所有不在近弧两端的片以后，恰为 \(E_{P_b}\sqrt r\,s\)。于是
\[
 \begin{split}
 d_H^2(P,P^U)
     &=1-F+L_b+L_c-2 E(d_r d_s)\\
     &\le B_b+B_c-(1-F),\qquad
 d_H^2(P,P^U)\le2B_b-(1-F).
 \end{split}
\]
末式用 \(L_c\le L_b\)。系数 2 在可逆核类不能统一降低。取二态公平噪声链，单步的非平凡特征值为 \(0<\lambda<1\)，\(U\) 换态。两带等宽、两隙等长 \(b\)，先把带宽送到无穷，则两隙在极限独立，单隙距离趋于 \(D=2(1-\sqrt{1-\lambda^{2b}})\)。两隙距离趋于 \(2D-D^2/2\)，再把 \(b\) 送到无穷即得。
单向相对熵精确等于 \(C_b+C_c\le2 C_b\)。下端由只读最近的两张片获得。证明完成。条件于四张端片时两条带可以独立按原桥补全，所以增加带内全部内部变量也不会另花一项。

公式还对逐项严格正且总体半正定的有限状态可逆转移和其保测对称成立。改为仅逐项正时须保证 \(F\le1\)，例如总周期为偶数。参看[独立复核与奇长反例](../physical-plaquette87/AUDIT.md)。只用 \(B_{R/2}\) 则只有下端 \(2(1-F)\)，不可由 (39) 倒推较短间距的上端。
