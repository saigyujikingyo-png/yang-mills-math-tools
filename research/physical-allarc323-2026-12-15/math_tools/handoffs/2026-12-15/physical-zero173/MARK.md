# 平滑带标记的流，先消去未求导的空间费用

2026-12-17，ZR42–52。沿 [ZR29–41](WEIGHT.md)。任意标量 \(\eta\) 作为一个标记，允许取 Hilbert 值。用 \(a(X)_x=\sum_{x(i)=x} f_i X_i\) 作用于一形式 \(X\)。给出下面的关键估计，所有输入仍在单份原律上。固定一个足够大的常数 \(C_0>0\)，存在固定 \(s>0,\ C_2<\infty\)，和一只只读 \(W\) 及原场热流的函数 \(\nu\ge 1\)，对所有确定中心 \(c\) 同时有
\[
 \boxed{\begin{split}
  \int \nu\,d\rho&\le C_2,\\
  \int e^{C_0(y-c)^2}
      \mathscr G\left(a(P_s^{(1)}(\eta W))-P_s(\eta a(W))\right)d\rho
     &\le C_2\int \nu\, e^{C_2(y-c)^2}|\eta|^2\,d\rho .
 \end{split}} \tag{ZR42}
\]
这里 \(C_0\) 可依赖 [ZR21](RESERVE.md) 中有限阶的常数。选妥后才固定短时 \(s\)，与格数和 \(m\) 无关。可把 \(\nu\) 增大到 \(\nu+|W|^2+|a|^2\)，仍有一致一范上端。下文给出明确构造。若把左边两项各自取模，通常会重新付 \(\mathscr G(a)\)。

## 1　标量乘积的换位子

以下 \(D,H\) 对粗胞向量逐场分量作用，\(a=a(W)\)。对 \(\eta_t=P_t\eta\)，有
\[
 a\eta_s-P_s(a\eta)=
       \int_0^s P_{s-t}\{(Ha)\eta_t-2(Da)\cdot D\eta_t\}\,dt .
 \tag{ZR43}
\]
直接微分 \(P_{s-t}(a\eta_t)\)。\(K_*\) 与标量热流对易。用 ZR29 把权从外层移到括号，ZR30 给
\(|\eta_t|^2+t|D\eta_t|^2\le C P_t|\eta|^2\)。令 \(\mathrm d\lambda(t)=(1+t^{-1/2})dt\)，对时积分用带权 Cauchy，则 ZR43 的加权空间平方费用至多
\[
 C\int_0^s d\lambda(t)\int e^{2C_0(y-c)^2} K_W P_t |\eta|^2\,d\rho .
 \tag{ZR44}
\]
\(t^{-1/2}\) 在取二范时出现，未在积分前平方单独收取 \(1/t\)。

## 2　一形式乘积的换位子

\(B=H_1W\)。同样有
\[
 W\eta_s-P_s^{(1)}(W\eta)=
       \int_0^s P_{s-t}^{(1)}\{B\eta_t-2(DW)\cdot D\eta_t\}\,dt .
 \tag{ZR45}
\]
对任意一形式 \(R'\)，有逐起点的表示
\[
 (P_v^{(1)}R')_i(U)=E_U\sum_k C_{ik} R'_k(U_v),
            \qquad |C_{ik}|\le C e^{-2c d(i,k)},\quad 0\le v\le1 .
 \tag{ZR46}
\]
\(C\) 可依赖路径，\(U_v\) 是标量扩散。说明此式的一个办法是先沿每个边球平行搬运。对沿扩散反向搬回的场用协变 Itô 公式，漂移项为负粗加权 Laplace，二次变差的因子二即给所用缩放。故无矩阵势的热流是该正交搬运的期望。也可在各时刻按短段条件期望拼接这条公式。对余下的 \(\mathcal M+2/\beta\) 展开有序 Duhamel 级数，每次只到同面近邻，行块有绝对上端。第 \(r\) 项的绝对行和至多 \(C^r v^r/r!\)，且 \(r<c'd(i,k)-C'\) 时为零。将有序时刻积分与路径一起取期望得 ZR46。正交搬运只在同边内，不要求矩阵元非负。

固定 \(U,U_v\) 及搬运矩阵，写 \(X=U_v\)。先对 \(K_*a\) 的范数在导数槽 \(j\) 上用三角，再 Cauchy。对每个 \(j\) 用 ZR41，锚点为 \(x(j)\)，并用 \(\ell_{ij}\le C(1+d(i,k))\ell_{kj}\)。由 ZR46 的行衰减得
\[
 \begin{split}
 \mathscr G\left(a\big(C[(DW)(X)\cdot D\eta_t(X)]\big)(U)\right)
 &\le C |D\eta_t(X)|^2
      \sum_{k,j} F_k(U)\ell_{kj}^2 |D_jW_k(X)|^2,\\
 \mathscr G\left(a\big(C[B(X)\eta_t(X)]\big)(U)\right)
 &\le C |\eta_t(X)|^2 L^2\sum_k F_k(U)|B_k(X)|^2 .
 \end{split} \tag{ZR47}
\]
左侧 \(a\) 的力在 \(U\)，第二行直接用最小动量。第一行中每个固定 \(j\) 的空间行先按 \(k\) Cauchy，\(\sum_i e^{-c d(i,k)} |f_i(U)|^2\) 留在 \(F_k(U)\)。最后才对 \(j\) 求平方，不把导数槽数带进上端。用 Jensen 取路径平均。

给定 \(X\) 后，原始 \(U\) 的条件律由平稳可逆性是 \(P_v(X,\cdot)\)。有
\[
 \big(P_v F_k^2\big)^{1/2}(X)\le C F_k(X),\qquad
 E_X e^{C_0(y(U_v)-c)^2} F_k(U_v)
 \le C e^{2C_0(y(X)-c)^2+A|F_v^y(X)|^2} F_k(X).
 \tag{ZR48}
\]
为证首式，可把 ZR39 的 \(F_k\) 取同一指数核。看 \(-H F_k^2\)，由 \(|D F_k|^2\le C F_k\) 和 \(|H F_k|\le C F_k\) 可逐场上控 \(C F_k^2\)，再用标量比较。后一不等式可由 \(H Y=|f|^2-72V+12Y/\beta\) 看出，该式因每面四根、每根球上线性坐标 Laplace 根三。故 \(H_1 f=D H Y=2\mathcal M f+12 f/\beta\)。对整根 \(|f_e|^2\) 的标量式只余 \(\mathcal M f\)、\(f/\beta\) 和 \(|D f_e|^2\)，全部由本根和近邻的 \(1+|f|^2\) 控制。\(D F_k\) 同理，使用 \(\mathcal M\) 的有限邻接。次式用 Cauchy 和 ZR32，\(A\) 取固定足够大，随后缩小 \(s\)。这里不能直接把 \(f_i(U)\) 当作 \(f_i(X)\)。

于是 ZR45 先施 \(a\) 再算加权空间平方费用时，令 \(v=s-t\)，由 ZR30、47、48，上端为
\[
 C\int_0^s d\lambda(t)\int
       e^{2C_0(y-c)^2+A|F_v^y|^2} K_W P_t|\eta|^2\,d\rho .
 \tag{ZR49}
\]
\(L^2|B|^2\) 已由 ZR35 的 \(1/m\) 支付。对 \(\eta\) 的导数均在有正短时的标量热流后出现。

## 3　一只对所有标记共用的权

令 \(K_W\) 按 ZR39，固定足够小的 \(s>0\) 后定义
\[
 \nu(X)=K_W(X)+\int_0^s d\lambda(t)\,E_X
 \left[e^{4C_0(y(U_t)-y(X))^2+A|F_{s-t}^y(U_t)|^2} K_W(U_t)\right].
 \tag{ZR50}
\]
由可逆性先向 \(U_t\) 积分，再用 ZR32 及 ZR40，
\[
 \int\nu\le C+
  C\int_0^s d\lambda(t)\int e^{A'(|F_t^y|^2+|F_{s-t}^y|^2)} K_W
              \le C_2.
 \tag{ZR51}
\]
\(A'\) 在选 \(s\) 之前确定。对 ZR44、49 同样用可逆性，输出点 \(U_t\) 的 \(2C_0(y(U_t)-c)^2\) 拆为 \(4C_0(y(X)-c)^2+4C_0(y(U_t)-y(X))^2\)。ZR50 吸收后一项。两式相减即 ZR42。先取光滑 \(\eta\) 再在右侧有限测度下作二范逼近即可，左侧有限格的两个热算子分别连续。全证没有用到原长时扩散轨道的极大值、裸点比热或 \(\mathscr G(a(W))\) 的统一上端。

## 4　每行可有自己的一只储备乘子

后文要用下列同常数版本。令 \(e\) 走遍 \(K_*\) 的输出行，给每行一个取值于 Hilbert 空间的 \(\eta_e(U)\)，逐场满足 \(\sup_e\|\eta_e(U)\|^2\le h_*(U)\)。在 ZR42 左边先逐行用 \(\eta_e\) 算，再只留下该行的平方并求和，右边仍成立，只把 \(|\eta|^2\) 换成 \(h_*\)。这里不要求在 Hilbert 空间的每个样点上对 \(e\) 同时取上确界。

对 ZR43 用 \(\|P_t\eta_e\|^2+t\|D P_t\eta_e\|^2\le C P_t h_*\) 后再合计 \(\mathscr G(Ha),\mathscr G(Da)\)。对 ZR45，固定 ZR46 的路径和输出行 \(e\)，先按 \(j\) 作 Cauchy，第一行的未求和版本为
\[
 \left\|\sum_j (K_*a(C[D_jW(X)]))_e\, D_j P_t\eta_e(X)\right\|^2
 \le Ct^{-1} P_t h_*(X)\sum_j |(K_*a(C[D_j W(X)]))_e|^2 .
 \tag{ZR52}
\]
右边求和后才能用 ZR41，得到 ZR47 的同一上端。\(B\) 项无需 \(j\) 即可照做。余下 ZR48–51 完全相同。若先对每只 \(\eta_e\) 分别套完整 ZR42 再求和，会多出整格点数。
