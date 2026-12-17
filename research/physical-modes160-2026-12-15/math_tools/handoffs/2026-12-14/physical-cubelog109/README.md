# 等长立方的对数积分和最后一次大压强

沿用 [REAL](../physical-cube109/REAL.md) 的条件、单位及记号，尤其使用其 (26)–(32) 与[任意实区间 (23)、(5)](../physical-cube109/README.md)。这里只读同一张第二层实表上时间与空间完全等长的 \(X,Q\)，保留三次幂所用的同一空间。先完成各固定形状的原限序，再在实表上取段、求导和放大段长。以下一律反设没有严格有限初值。

## 1　结论与边界

写 \(\ell=\log2,\ t=s+N\ell,\ s\ge0,\ N\ge1\) 为整块段，令
\[
 D=\log(1+Q),\qquad Y=\log X,\qquad
 E=1+\log(1+b(s-2\ell))+\int_s^t D .
\]
**对数可以放入积分，只付右端热秩。** 有与段首、段长无关的常数使
\[
                  N\le C[E+Y(t)].                                      \tag{L1}
\]
这里不需要另付 \(Y(s)\)。固定起点时，以下两项中任何一项单独成立就给严格初值和指定支撑相共同正隙。
\[
 \limsup_{N\to\infty}\frac1N\int_s^{s+N\ell}D=0,\qquad
 \liminf_{N\to\infty}\frac1{\log(2+N)}\int_s^{s+N\ell}D=0.                \tag{L2}
\]
第一项允许任意稀疏的无界块平均。第二项可以只在一列大前缀上量。任意实长度的前缀也可舍去末尾不足一块，使用非负性。

**只有最后一段可能需要额外费用。** §2 定义一个显式区间 \(J\subset[s,t]\)，长度 \(O(E)\)，及其对应的左端块号 \(k\)。有
\[
 N\le C\left[E+
 \min\left\{Y(t),\ \mathbf1_{\{k=0\}}Y(s)+
   \sqrt{\int_J b(v-\ell)D(v)\mathbf1_{\{D(v)\ge Y(v)/2\}}\,dv}\right\}\right].
                                                                         \tag{L3}
\]
可将积分区间放大为全段，或删去指示函数。另有
\[
              \log(1+N)\le C[E+\log(1+Y(s))].                         \tag{L4}
\]
固定起点时 (L1)、(L4) 中初端压强均为常数。(L3) 的平方根项是证明用量，未声称能从两个等长读数直接复原。

若把 [REAL (24)](../physical-cube109/REAL.md) 的总和改为 \(\int D\) 后失效，就存在 \(N\to\infty,\ E+Y(s)=o(N)\) 的段列。此时 \(J\) 的**右端**距 \(s\) 只有 \(o(N)\)。在 \(J\) 之后整个长段上
\[
 \inf Y\ge cN,\qquad \operatorname{Var}Y=o(N),\qquad
 \int g=o(1),\qquad g=\min(1,\sqrt{Q/X}).                            \tag{L5}
\]
而 \(J\) 内满足 \(D\ge Y/2\) 处的 \(\int b(v-\ell)D(v)\,dv\) 至少为 \(cN^2\)。因而旧压强在那里必须达到 \(\gtrsim N^2/\int_JD\)，且必有 \(\int_J D>0\)。

**末端的奇动量。** [同一体积减法 (O1)–(O2)](ODD.md) 另给
\[
      N\le C\left[E+\log(1+Y(s))+\log(1+W(t))\right]
\]
其中 \(W\) 是等长空间的最低奇动量能量。若 \(E+\log(1+Y(s))=o(N)\)，最后八分之一段上 \(W\ge e^{cN}\) 且 \(b\le e^{-cN}\)，二者同时成立。

[四轴对照](PEAK.md) 在普通矩形实谱上达到局部估计 (L10) 的平方根阶。它解释了为什么把每次大压强之后的热秩直接按 \(\int D\) 计费会失败。对照变动了实表，且不含完整的 Wilson 条件。**单表、单侧左端、只用一列线性长度前缀的原问题仍开放。**

## 2　按三条同余类合并区间

令 \(x_n=s+n\ell,\ I_n=[x_n,x_{n+1}],\ b_n=b(x_n)\)，下标范围 \(0\le n<N\)。在 \(n\ge3\) 定义
\[
 G_n=\int_{x_n-\ell}^{x_n+\ell}g,\quad
 d_n=\int_{x_n-2\ell}^{x_n+\ell}D,\quad \mathcal A=\{n\ge3:G_n>\eta\}.
\]
取 [REAL (32)](../physical-cube109/REAL.md) 的常数 \(C_0\ge1\)，固定 \(\eta=1/(2C_0)\)。因 \(\alpha\le\log(1+\sqrt Q)\le \log2+D/2,\ g^2\le \min(1,Q)\le 2D\)，有
\[
 \#\mathcal A+\sum_{n\ge3}d_n\le C\int_s^t D,\qquad
 b_n\le C_1(1+d_n)+\tfrac12 b_{n-3}\quad(n\notin\mathcal A,\ n\ge3).
\]
首项只用 Cauchy 不等式和区间覆盖次数。所有 \(n\ge3\) 另有 \(b_n\le16^3 b_{n-3}\)。

令 \(B_0=2C_1\)，取 \(C_1\ge1\)。定义
\[
 H_0=H_1=H_2=0,\quad H_n=C_1 d_n+H_{n-3}/2,\qquad
 r_n=(b_n-B_0-H_n)_+,\quad U_n=\log(1+r_n).
\]
超出段尾的指标不使用。则 \(\sum H_n\le C\int_s^tD\)。在 \(\mathcal A\) 外 \(n\ge3\) 有 \(r_n\le r_{n-3}/2\)，若 \(r_n>1\) 则 \(U_{n-3}-U_n\ge\log(3/2)\)。在 \(\mathcal A\) 内 \(U_n-U_{n-3}\le C+H_{n-3}\)。分三条同余类求和，并用 \(b_j\le 16^{j+2}b(s-2\ell)\) 于 \(0\le j\le2\)，可得
\[
 \begin{split}
 \mathcal H&=\{0,1,2\}\cup\mathcal A\cup\{n:r_n>1\},\\
 \#\mathcal H+\log(1+B)&\le C E,\qquad B=\sup_{[s-2\ell,t]} b .
 \end{split}                                                        \tag{L6}
\]
第一行只取本段的指标。第二行中对数项先用 \(U_n\le C E\)，再加 \(B_0+H_n\) 并以逐轴压强单调性控制每块内部。

将 \(\mathcal H\) 内相邻指标之差不超过三的空缺补齐，按极大连续段记成 \([k_i,l_i]\)，按从左至右编号 \(i=1,\ldots,p\)。每段再向右多舍去两块，在段尾截断。舍去的总长度为 \(O(E)\)。若 \(i>1\)，有 \(k_i-3\notin\mathcal H,\ k_i\in\mathcal A\)，因为该段首点原属 \(\mathcal H\)，而 \(r_{k_i}>1\) 在 \(\mathcal A\) 外会强迫 \(r_{k_i-3}>2\)。在 (L3) 中取
\[
      k=k_p,\qquad J=[x_{\max(0,k-1)},\,x_{\min(N,l_p+3)}].
\]
因补齐后相邻段间至少有三块空缺，上述舍去的块均不交。最后一段后若还有余块，其左端正是 \(J\) 的右端。

## 3　从下一处相对误差反向估计热秩

只须看任意 \(E=o(N)\) 的段列。否则改变常数即可。由 \(\alpha\le C(\sqrt D+D)\) 有
\[
       \int_s^t(\alpha+g)=o(N).                                      \tag{L7}
\]
对 \(i>1\)，在 \(I_{k_i-1}\cup I_{k_i}\) 内至少有测度 \(\eta/2\) 的部分满足 \(g\ge\eta/(4\ell)\)。其中有一点 \(y_i\) 使
\[
      Y(y_i)\le C+\tfrac2\eta
                \int_{I_{k_i-1}\cup I_{k_i}}D .
\]
确实该处 \(X\le(4\ell/\eta)^2Q\)。这些 \(Y(y_i)\) 的和为 \(o(N)\)。

第 \(i-1\) 段之后的余块从 \(a_{i-1}=x_{l_{i-1}+3}\) 开始，到 \(x_{k_i}\) 截止，先把积分区间向右延到 \(x_{k_i+1}\)。对最后一段后的余块只到 \(t\)。把这些区间的并记为 \(P\)，空段省略。对其中任一块 \(I_n\)，下标 \(n-2\) 未入补齐前的 \(\mathcal H\)。所以
\[
 b(v-2\ell)\le16(B_0+1+H_{n-2}),\qquad
 b(v-\ell)\le16 b(v-2\ell)\qquad (v\in I_n).
\]
这里向右多舍两块使退两格的压强能使用此式，也允许积分一直延至下一段的首块。由 [REAL (30)–(31)](../physical-cube109/REAL.md) 取 \(h=1/2\) 得
\[
 \int_P |Y'|
   \le C\left[\int_s^t(\alpha+g)+\sum H_n\right]=o(N).              \tag{L8}
\]
含 \(\alpha(v-\ell)\) 和含其积分的两项直接平移或交换积分即可。\(P\) 内各区间互不重叠，每一项 \(H_{n-2}\) 至多付一次。

因此最后一段以前所有余块段首的 \(Y(a_i)\) 之和为 \(o(N)\)，只需从各自的 \(y_{i+1}\) 往回积 (L8)。在每段余块上用 [实区间 (23)](../physical-cube109/README.md) 和 (5)，取 \(\tau=1\)，压强截断 \(16(B_0+1)\)。每个余块内部 \(b(v)\le16(B_0+1+H_n)\)，故段首压强之和为 \(o(N)\)，总积分费用至多
\[
           C\int_s^t\min(1,Q)+C\sum H_n=o(N).
\]
由此最后一段之前的总长度为 \(o(N)\)，加回 (L6) 中已舍去的部分，\(J\) 的右端距 \(s\) 也是 \(o(N)\)。

最后一段后必有余块，长度 \(N\ell-o(N)\)。同一个 (23) 强迫其左端 \(a_p\) 满足 \(Y(a_p)\ge cN\)。由 (L8) 在全段皆如此，特别 \(Y(t)\ge c'N\)，证明 (L1)。又在 \(D<Y/2\) 时 \(g\le e^{-Y/4}\)，其余部分测度至多 \(2\int D/\inf Y=o(1)\)，得到 (L5)。所有反证列均使用同一张实表。

## 4　最后一段的上行，以及 (L2)

先给只用普通四轴实谱的局部估计。取 \(0\le a<d\)，置
\[
 B_*=\sup_{[a-2\ell,d]} b,\quad M=\max_{[a,d]}Y,\qquad
 U=1+Y(a)+\log(1+B_*)+d-a+\int_a^d D.
\]
则
\[
 M^2\le C U M+
    C\int_a^d b(v-\ell)D(v)\mathbf1_{\{D(v)\ge Y(v)/2\}}\,dv .      \tag{L9}
\]
从而
\[
 M\le C\left[U+
    \sqrt{\int_a^d b(v-\ell)D(v)\mathbf1_{\{D(v)\ge Y(v)/2\}}\,dv}\right].
                                                                        \tag{L10}
\]
若 \(M=0\) 立即成立。以下对 \((Y^2-R^2)_+\) 的上行积分，阈值 \(R=4+8\log(1+B_*)\)。起端和阈值至多付 \(M(Y(a)+R)\)，这是因为 \(M^2\le MR\) 于 \(M\le R\)，其余时 \(R^2\le MR\)。

* 前 \(\rho=\ell/(1+B_*)\) 长的部分，用 [REAL (28)](../physical-cube109/REAL.md) 有 \(\int(Y')_+\le C[1+\int_a^d\alpha]\)。此部分若过右端即截断。
* 余下在 \(Y>R,\ D<Y/2\) 处，\(g\le e^{-Y/4}\le (1+B_*)^{-2}\)。在 \(a+\rho\le v\le a+\ell\) 取 \(h=1-e^{a-v}\ge c/(1+B_*)\)。如 [REAL (34) 前](../physical-cube109/REAL.md) 先固定第 \(a\) 层的物理时间再伸三边，得 \(S_{1-h}(v)-S_1(v)\le Y(a)+8B_*\)。代入 (30) 给 \(|Y'|\le C(1+Y(a)+\alpha)\)。在 \(v\ge a+\ell\) 取 \(h=1/2\)，由 (30)、(31) 得 \(|Y'|\le C[1+\alpha(v)+\alpha(v-\ell)+\int_{v-\ell}^v\alpha]\)。两部分的积分共至多 \(C U\)。
* 在 \(D\ge Y/2\) 处直接用 (28)，保留 \(Y\) 乘子，得 \(2Y(Y')_+\le C b(v-\ell)D(v)+C M\alpha(v)\)。

各项相加且 \(\int_a^d\alpha\le C(d-a+\int_a^d D)\)，即得 (L9)。当 \(k>0\) 在 \(a=y_p,\ d=a_p\) 上使用，当 \(k=0\) 取 \(a=s,\ d=a_p\)。两种情况下除起端 \(Y\) 外，\(U\) 均由 \(C E\) 上控，且 \(k>0\) 时 \(Y(y_p)\le C E\)。结合 (L5) 得 (L3)。由 (L6) 直接把平方根上控为 \(\sqrt{B\int_s^t D}\) 即得 (L4)。

最后，若 (L2) 第一项成立而 \(\mathcal A\) 在无限序列上出现无限多次，取其每个 \(k\) 对应的 \(y\in I_{k-1}\cup I_k\)，有 \(Y(y)=o(k)\)。**端点不必在固定网格**，从 \(y\) 向前取 \(\lfloor(y-s)/\ell\rfloor\) 块使用 (L1)，初端 \(s'\in[s,s+\ell)\) 的旧压强由固定紧段控制，矛盾。若 \(\mathcal A\) 最终为空，则 (L6) 之前的 \(r_n\le r_{n-3}/2\) 使 \(r_n\le1\) 最终成立。在整个后尾用一次 (23) 和 (5)，同一压强截断只付 \(O(1)+C\sum H_n=o(N)\)，矛盾。第二项直接由 (L4) 得到。

## 5　核验范围

从项目根运行

~~~sh
python3 -I -B math_tools/handoffs/2026-12-14/physical-cubelog109/check.py
~~~

脚本以有限枚举核对舍块、右端延长和退两格索引，另用四轴模型的主要热项检查尖峰积分、峰值和权重次数，并核对整段减法、短端插值及移动能窗的数值余量。解析不等式与真实原格的接口由正文及所引纸面输入承担。
