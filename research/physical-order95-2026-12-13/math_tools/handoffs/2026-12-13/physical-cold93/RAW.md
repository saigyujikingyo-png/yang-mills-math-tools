# 十个原裸盒的总面读数与有符号一阶矩

用 [BOXES 第 6 节](BOXES.md) 的 \(c=7\)。除本册基本实表外，本页采用
[第 91 轮真实尺度律 (R1)](../physical-renorm91/SCALING.md)。
原运行斜率记作 \(c_G>0\)，与形状倍率 7 无关。

## 1　固定原格边数

把 \(n,7n,49n\) 三种边的重数分别记为 \(i,j,k\)，现在 \(i+j+k=4\)。
在代表物理长度 \(u_0\) 的同一原细格数 \(n\) 上，所有盒的裸参数取同一
\(\beta=B_{N,p}+s\)。令 \(Z_{{\rm raw},ijk}\) 为不扣真空的 Haar 配分，
\(\mathcal S\) 为全方向、全格点的 Wilson 总面作用，归一化同
[GAUGE 第 1 节](../physical-pressure91/GAUGE.md)。
取整数权重

\[
\begin{array}{c|rrrrrrrrrr}
 ijk&301&211&202&121&112&031&022&103&013&004\\ \hline
 m_{ijk}&343&196&49&266&84&-1072&134&7&-8&1
\end{array}
\]
并定义
\[
 \begin{split}
    a_{N,p}(s)&=\frac1{1296}\sum m_{ijk}\log Z_{{\rm raw},ijk},\\
    t_{N,p}(s)&=-\frac1{1296}\sum m_{ijk}\,{\mathbb E}_{ijk,s}\mathcal S .
 \end{split}
\]
按四种空间把三时长差直接展开就得这些整数，\(1296=6^4\)。
\(\sum m=0,\ \sum m\,7^{j+2k}=0\) 分别消去共同常数和共同体积项。
逐格有 \(a'_{N,p}=t_{N,p}\)，且在正裸参数时 \(a_{N,p}\ge0\)，
因为每个格时长割线差非负。只对固定有界的 \(s\) 区间取原极限，
由尺度律有局部一致收敛
\[
                a_{N,p}(s)\longrightarrow a(s)=\mathcal A(-s/c_G).
\]
下文每个 \(\lim_{N,p}\) 均指原限序。没有把 \(s\to-\infty\)
与原细化捆在一起。上述读法不需定形高温主项。

## 2　只检验一列深谷和有符号一阶矩

令
\[
 U(R)=\lim_{N,p}\int_{-R}^0 t_{N,p}(s)\,ds,\qquad
 V(R)=\lim_{N,p}\int_{-R}^0 (-s)t_{N,p}(s)\,ds .
\]
每个 \(R>0\) 都有极限，因由分部积分只需原函数的一致收敛。
以下两个条件合用足以给全部指定支撑相共同正隙，
\[
 \boxed{\qquad
    \limsup_{R\to\infty}U(R)=a(0),\qquad
    \limsup_{R\to\infty}\frac{V(R)}{\log R}<c_G\log7 .
 \qquad}                                                          \tag{G1}
\]
允许 \(t_{N,p}\) 变号。第一项也就是 \(\liminf_{x\to\infty}\mathcal A(x)=0\)，
只需一列，第二项为单侧的全尾上端。
另一种检验只需同一列有
\[
  \liminf_{R\to\infty}
  \frac{V(R)+R[a(0)-U(R)]}{\log R}<c_G\log7 .                      \tag{G2}
\]

**证明。** 写 \(S(R)=\int_0^R a(-s)\,ds\)，由原格积分和分部积分，
\[
  a(-R)=a(0)-U(R),\qquad
  V(R)=S(R)-R a(-R),\qquad (S(R)/R)'=-V(R)/R^2 .
\]
又 \(S(R)=c_G\int_0^{R/c_G}\mathcal A\)，故 (G2) 正是 (X3)。
在 (G1) 下取固定 \(0<d<c_G\log7\)，使充分大 \(R\) 上有 \(V(R)\le d\log R\)。
选 \(R_j\to\infty\) 使 \(a(-R_j)\to0\)，便有
\(0\le S(R_j)/R_j\le a(-R_j)+d\log R_j/R_j\to0\)。
对导数式从 \(R\) 积到 \(R_j\) 后令 \(j\to\infty\)，
\[
                 S(R)\le dR\int_R^\infty s^{-2}\log s\,ds=d(1+\log R).
\]
于是 (G2) 成立。该做法不需要对热端或冷端的面期望逐点求极限。

## 3　可选的热端锚

另采用 [定形 (T1)](../physical-renorm91/THERMODYNAMICS.md) 时，可以不读 \(a(0)\)。
令 \(D=\dim G\)，在 (X1) 的每种空间 \(\mathbf l\) 上写
\[
 f_{\mathbf l}(r)=-2\sum_{n\in\mathbb Z^3\setminus\{0\}}\log(1-e^{-2\pi r|n/\mathbf l|}).
\]
用原 (X1) 组合以下各值，得到 \(a^+=\lim_{s\to+\infty}a(s)\)，
\[
   C_{ijk}^+=D\left[\frac32\log7+
       \frac{f_{\mathbf l}(49)-8 f_{\mathbf l}(7)+7 f_{\mathbf l}(1)}6\right],
                   \qquad i+j+k=3 .
\]
这里各空间的线性首指数、共同零模和不含时长的常数全抵消。
\(f_{\mathbf l}\) 严格凸，故 \(a^+>(67/36)D\log7\)。
由此
\[
        a(0)-U(R)=a^+-\lim_{H\to\infty}\lim_{N,p}
                                   \int_{-R}^H t_{N,p}(s)\,ds .
\]
正裸位移只决定锚点。得到 (G1) 仍需在同一原表示的负裸位移上
证出一列的累计值和有符号一阶矩上端。两项均未由本页验证。

## 4　降幂只看总面一阶矩的负部

令 \(V_-=\max(-V,0)\)。沿真实裸运行，对任意固定 \(\lambda>0\)，
\[
  \boxed{\qquad V_-(R)=O\!\left(R e^{\lambda R/c_G}\right)
           \quad\Longleftrightarrow\quad b(x)=O(e^{\lambda x}) .\qquad} \tag{G3}
\]
两端也可同时用小 \(o\)。此项不需 (G1) 第一行或定形热端锚。
正向由第 2 节的原函数恒等式，对 \(R\ge1\) 有
\[
    0\le a(-R)=S(R)/R-V(R)/R
        \le S(1)+\int_1^R V_-(s)s^{-2}\,ds+V_-(R)/R .
\]
因 \(\lambda>0\)，所给上端蕴含 \(a(-R)=O(e^{\lambda R/c_G})\)，
再用 [BOXES (X4)](BOXES.md) 即可。反向有 \(F=O(e^{\lambda x})\)，
故每个固定形状都给 \(a(-R)=O(e^{\lambda R/c_G})\)，而 \(V_-\le R a(-R)\)。
两向均保留小 \(o\)。

还有只需一列的二次幂结论。由 \(F=O(u^2)\) 有 \(S(R)=O(e^{2R/c_G})\)，
所以 \(0\le a(-R)-V_-(R)/R\le S(R)/R=o(e^{2R/c_G})\)。
据 [BOXES 第 7 节](BOXES.md)，
\[
 \boxed{\quad
       \liminf_{R\to\infty}
         \frac{V_-(R)}{R u_0^2 e^{2R/c_G}}\ge .756\,A,\qquad
       A=\lim_{u\to\infty}u^2P(u,\infty^3).
 \quad}                                                          \tag{G4}
\]
任一列使左侧的商趋零即可得全尾 \(b,F,M=o(u^2)\)。
(G3)、(G4) 的降幂要求只涉及 \(V\) 的下端，(G1) 的共同隙判据则用它的上端。
这两个方向分别来自 \(S(R)/R\) 的正向积分和从深谷向前反推，符号不能互换。
