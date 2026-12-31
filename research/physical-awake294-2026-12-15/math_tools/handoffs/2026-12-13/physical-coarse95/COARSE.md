# 给定两处粗带时怎样扣除静态信息

沿用 [MIDPOINT](MIDPOINT.md) 的 \(F,D_w,{\cal C},I_s\)。
本页只处理同一十月方体的真实层，\(R^4\) 原盒，
先固定盒取任意深的指定细化，再沿原盒取极限。令 \(L=R/2\)，
\(l=C\log R+O(1)\) 为整数物理长度，\(s=l-D\)，
\(D\) 取满足 \(1\le D=o(l)\) 的整数。
可取 \(D=1\) 或 \(D=\lfloor\sqrt l\rfloor\)。
格点不对称量 \(\delta\) 取 \(1\) 或一个粗格步。

## 1　记录和误差

按 [COARSE3 §2](../physical-poweraudit94/COARSE3.md) 取
\(b_m\) 首次越过 \(\log(2R)^\epsilon\)，\(0<\epsilon<1\)，
在上游预先取 \(K>1/\epsilon\)。下文只需 \(N>m\)。
取 [COARSE §1](../physical-speed94/COARSE.md) 的原核粗带，
记为 \(B(t)\)。令 \(w\) 为以第 \(m\) 层格距取整、包住每带整个顶层读锥的半径。
例如可取
\[
 a_m=1/d_m,\qquad
 w={\left\lceil(b_{m+1}+\log(2R))^{303}\right\rceil\over d_m}.
\]
取充分大盒，保留两端完整空间片，顶层法向边也包含在内。
\(w=R^{-o(1)}\)，且 \(w(\log R)^q\to0\) 对任意固定 \(q>0\) 成立。
下文所有中心都对齐到同一第 \(m\) 层网，最小距离 \(\ge s\)。
先用第 84 轮 [原方体递推 (B9)](../../2026-12-12/physical-axis84/RECURSION.md)
及 [几何条件](../../2026-12-12/physical-axis84/TOPOLOGY.md)，按 (C3) 有
\[
      \varepsilon_R=\sum_{i>m}\eta_i=O(e^{-c\log^2(2R)}) .         \tag{B1}
\]
这是上游纸面输入。所得记录保留 \(N,p\) 依赖，包含同带共享的中间标签和噪声。

单栏由 \(A\) 换成下一粗栏 \(A'\)，其余各栏用 \(Y,Z\) 表示，
\[
 I(A;Y\mid Z)\le I(A';Y\mid Z)+I(A;Y,Z\mid A').
\]
末项在第 \(i\) 步可用 \(\eta_i\)。同样把 \(A\) 放在互信息的另一边也成立。
由此 \(I_s\le I(B(0);B(s))+2\varepsilon_R\)。这一替换只对互信息两边成立。
把一张**条件**片直接按同一办法换掉会多出粗带超出原片所获得的信息。

## 2　一个条件片放在近端后方，另一个放在对径附近

令
\[
 n_*=\lceil20\log(2R)\rceil,\qquad
 h_j=2s+jw,\quad v_j=L+jw,\qquad 0\le j\le n_*,
\]
\[
 C_j={\cal C}(s,h_j,v_j),\qquad
 B_j^*=I(B(0);B(s)\mid B(-h_j),B(v_j)).
\]
这里 \(B^*_j\) 的下标是位置序号，层始终是 \(m\)。记 \(h=h_j,v=v_j\)，
\(A=X_0,\ Y=X_s,\ M=(X_{-h},X_v)\)，
\(W=(B(-h),B(v))\)。按**先换正项里的条件片，再换两个目标片**的次序，
\[
 \begin{split}
 C_j&= I(A;Y,M)-I(A;M)\\
    &\le I(A;Y,W)-I(A;M)+2\varepsilon_R\\
    &\le B_j^*+I(A;W)-I(A;M)+4\varepsilon_R .                       \tag{B2}
 \end{split}
\]
中行的 \(A\) 一直是完整原片。若在负项上也先改为有宽度的带，
下式会多出长臂 \(R\) 附近的端点项。

两条条件粗带完整读锥都在从 \(v-w\) 正向走到 \(R-h+w\) 的外弧里。
已知其两端片，内部 \(A\) 与这两份读数独立。因此
\[
 I(A;W)\le I(X_0;X_{-h+w}, X_{v-w}).
\]
沿用 (A1) 的同一正核直接积分，
\(I(X_0;X_{-h},X_v)=F(h)+F(v)-F(h+v)-F(R)+\log Z\)，故
\[
 I(A;W)-I(A;M)
 \le L_j:=D_w(h-w)+D_w(v-w)-D_{2w}(h+v-2w).                       \tag{B3}
\]
这项无需依赖带内的真实姿态或其是否反射对称。

## 3　把超出的宽度收回

原四片在两条件端点同时外移一小步时有
\[
 C_{j+1}-C_j=D_w(s+h)+D_w(v)-D_{2w}(v+h).
\]
由 \(D_{2w}\) 单调，
\[
 L_j-(C_{j+1}-C_j)
 \le D_w(h-w)-D_w(s+h)+D_w(v-w)-D_w(v).                           \tag{B4}
\]
将格上 \(F\) 按相邻点线性插值，令 \(q=-F'\) 为阶梯函数，
忽略折点。它不增，不要求非负。于是
\(C_j=\int_0^h(q(s+x)-q(v+x))dx\)。
对充分大的盒有 \(s+h+w\le v\)，\(h>s+w\)。
第一对差至多 \(w[q(h-w+)-q(s+h+w-)]\)。
在 \(x\in(0,h-w-s)\)，\(q(s+x)\) 不小于前值，\(q(v+x)\) 不大于后值，
故这项至多 \(w C_j/(h-w-s)\)。
第二对差至多 \(w[q(v-w+)-q(v+w-)]\)，在 \(x\in(w,h)\)
也同样被积式控制，故它至多 \(w C_j/(h-w)\)。
代回 (B2)–(B4)，
\[
 \left(2-\frac{2w}{h-w-s}\right) C_j
                 \le B_j^*+4\varepsilon_R+C_{j+1}.                 \tag{B5}
\]
这个系数在全部 \(j\) 上最终大于 \(3/2\)。这里用分段线性插值只为写格差求和，
没有定义非整数格步的物理转移。

由 \(v_{n_*}\le R-s-h_{n_*}\)，(A2) 及第 1 节，
\(C_{n_*}\le I_s\le R^{3+o(1)}\)。最后一步也可直接用
[FRAMES (C1)](FRAMES.md) 的输出密度对数振幅，至多每坐标 \(2\kappa\beta_{m+1}\)。
故以 \(\gamma=2/3\) 迭代得
\[
 \boxed{\quad C_0\le\sum_{j<n_*}\gamma^{j+1} B_j^*+o(1).\quad}        \tag{B6}
\]
最后的 \(o(1)\) 包括 \(8\varepsilon_R\) 与
\(\gamma^{n_*}R^{3+o(1)}=o(1)\)，在各盒的深细化上一致。
\(n_* w=o(1)\)，所以定出三个短边位置及一个对径位置后，
两个条件带只再移很短的物理距离。用单个 \(B_0^*\) 替代这个和没有得到证明。

## 4　只保留局部闭路标量

用 [FRAMES (C5)](FRAMES.md) 的同一字典产生 \(Y(t)\)，并令
\[
 \begin{split}
 {\cal I}&=I(Y(0);Y(s)),\\
 {\cal A}&=\tfrac12\sum_{j<n_*}\gamma^{j+1}
     I\!\left(Y(0);Y(s)\mid Y(-h_j),Y(v_j)\right).
 \end{split}
\]
权重总和 \(1-\gamma^{n_*}\)，也可抽一次 \(j\)，余下小概率用空记录。
每次只需两条或四条粗带，无需在同一样本上联合读出 \(n_*\) 份。
令 \(h_*\) 为 [FRAMES §2](FRAMES.md) 的有限整数，置
\[
 {\cal B}=\min\{\,{\cal I}+2\log h_*,\
                          2{\cal A}+8\log h_*\,\}.
\]
对任一粗栏 \(X\) 及其码 \(x\)，(C5) 给
\(I(X;\text{其余完整粗栏}\mid x)\le\log h_*+o(1)\)。
这也能控制换掉条件栏的损失，因为 \(x\) 是 \(X\) 的函数，
\[
 I(U;V\mid X,D)-I(U;V\mid x,D)
   =I(U;X\mid V,x,D)-I(U;X\mid x,D)
   \le I(X;U,V,D\mid x).
\]
于是由 (B6) 和第 1 节的两栏版本，\(C_0\le{\cal B}+o(1)\)。
结合 (A5)、(A7) 得
\[
 \boxed{\begin{split}
 T_N(l,R-2l-\delta)&\le {2\delta\over D}\,[{\cal B}+o(1)],\\
 T_m(l,R-2l-\delta)&\le {80(w+\delta)\over D}\,[{\cal B}+o(1)] .
 \end{split}}                                                       \tag{B7}
\]
该式第一行的 \(T_N\) 为原片，第二行的 \(T_m\) 为完整有向带。
它们共用同一批真实局部读数上端，范围是 \(0<\delta\le1\) 的原整格位移，
第二行还要求中心有第 \(m\) 层对齐。

## 5　可把系数读成量化检验的要求

若只取一个粗格步 \(\delta=1/d_m\)，用 \(D=1\)，
沿原限序在任意一支上有
\[
          \min({\cal I},{\cal A})=o(d_m)
\]
即足以使第一行趋零。这里 \(\log d_m\asymp\log(2R)^\epsilon\)，
允许固定次对数的互信息。若要求第二行也趋零，可相应取
\(o(1/w)\)。若取固定 \(\delta=1\)，用 \(D=\lfloor\sqrt l\rfloor\)，
则 \(o(\sqrt l)\) 足够两行同时趋零。也可用 \(D\sim\alpha l\)
和 \(0<\alpha<2/3\)，只需 \(D+\delta\le2s,\ 3s\le L\)，同一证明给 \(o(l)\) 的要求。
在这些要求下 [LOCAL (L1)–(L2)](../physical-poweraudit94/LOCAL.md)
传出全部指定支撑相 \(\Delta_\xi\ge3/(2C)\)。
反过来，若指定相在 \((0,3/(2C))\) 有谱，则其 (L7) 和本页第一行迫使
\(\min({\cal I},{\cal A})\ge c\,D/\delta\) 于所有足够大盒及足够深细化。

这些是带真实层输入的纸面上界及条件推论。
没有给出上述两项互信息的次线性增长，也没有把字母表大小当成增长率。

