# 不限制单点峰值的前缀定理

沿用 [WINDOW §1](WINDOW.md) 的原表、相、群、时钟、代表和限序。本页保留 BRIDGE 列出的上游纸面条件，**不另给 \(d_n,b_n\)、热秩、相邻比或未来层的上界**。所有长度按所选同一尺度 \(u_n\) 度量。令
\[
 X_n(t)=K_n(t)^2/K_n(2t),\quad X_n=X_n(1),\quad
 u_n^\circ=X_n\left(1-\frac{K_n(3/2)^2}{K_n(1)K_n(2)}\right),\quad
 v_n=X_n(1)-X_n(2),\quad U_n=1+X_nJ_n .
\]
这里 \(u_n^\circ\) 是无量纲读数，\(u_n\) 仍指物理长度。下文各对数为自然对数。

**条件定理。** 以下三条等价，其中任一条足以推出严格初值和对所有指定支撑相共同的正质量下端。
\[
 \boxed{\qquad
 \liminf_N\frac1N\sum_{n<N}\log U_n=0,\qquad
 \liminf_N\frac1N\sum_{n<N}\log(1+u_n^\circ)=0,\qquad
 \liminf_N\frac1N\sum_{n<N}\log(1+v_n)=0 .\qquad}                 \tag{18}
\]
例如，\(v_n\) 在删去 \(o(N/\log N)\) 个点后平均趋零，被删点均至多 \(N^A\)（固定 \(A\)）就够。删点及上界只需沿同一条无穷前缀列。每个 \(v_n\) 只读同一短圆的两次算子幂，见 §4。没有证明实际四维历史满足 (18)。

## 1　只在有界前缀中计数

设 \(N\to\infty\) 沿一列满足
\[
         M_N:=\max_{0\le j<N}\log U_j=o(N).                        \tag{19}
\]
此处只限制这些前缀的最高读数，不要求 \(\log U_n=o(n)\)。例如，在非常稀的 \(i\) 有 \(\log U_i=i\)，而只在相邻两次出现之间的远处选 \(N\)，可以满足 (19)。对某个固定正整数 \(D\)，定义
\[
       R_{n,N}=\max_{0\le i<N}U_i^D e^{-|i-n|/2}.
\]
若无严格初值，则存在 \(C<\infty\)，使沿该列一切充分大 \(N\)，对 \(N/4\le n\le N/2\) 有
\[
 \boxed{\quad W_n\le C R_{n,N},\qquad
    \min\{X_nJ_n,\,Z_n(4x;x,Y,Z)-Z_n(2x;2x,Y,Z)\}
                           \ge \exp[-C R_{n,N}].\quad}            \tag{20}
\]
\(x,Y,Z\) 可取任意预定正紧段，所有常数可依赖选定的表和紧段。

**有限端点。** 以下逐项说明[幂次证明 (P2)–(P11)](../physical-winaudit107/POWER.md) 的有限前缀版本。为避免误用它的全序列前提，记
\[
 L_m=1+\max_{0\le i<N}(\log U_i-\sigma|i-m|),\qquad 0<\sigma\le1 .
\]
只对 \(0\le m<N\) 用，\(1\le L_m\le1+M_N,\ |L_{m+1}-L_m|\le\sigma\)。
由[两时长比较 (T2)](../physical-winaudit107/TWO.md) 或其证明中仅用 \(s=1,2\) 的推论，
\[
      \max_{0\le m<N}h_m\le\max_{0\le m<N}X_m
                   \le C(1+N e^{M_N})=\exp(o(N)).
\]
也可仅用下文 (P4) 的 \(h_m\) 增量得到所需上端。(P3) 的压强估计只读过去，或由 [SLIT (13)](SLIT.md) 迭代 \(a_m\le a_{m-1}/2+C d_m\)，其中 \(d_m\le C+\log U_m\)。用 \(L_{m-j}\le L_m+j\)，故 \(d_m+b_m\le C L_m\)，正紧盒上的首指数也受同样上端。固定初段通过加大 \(C\) 处理。

(P4) 在 \(m,m+1<N\) 全部成立，常数 \(C_0\) 对 \(\sigma\le1\) 一致。限制 \(C_0\sigma\le\log 2\)，向未来迭代到 \(N-1\)，截断项满足
\[
  16^{m-(N-1)}|h_{N-1}\gamma_{N-1}|
           \le16^{m-(N-1)}e^{o(N)}=o(1)\qquad(m\le 9N/10).
\]
于是 \(h_m|\gamma_m|\le C e^{C_0 L_m}\)。保留固定层位移后，(P5)–(P6) 在 \(m\le 4N/5\) 及每个固定紧盒上一致成立。移动短时 \(2^{-m}\le v\le1\) 只再读更早的层，所以仍由 \(L_{m-j}\le L_m+j\) 支付。这里没有以更晚的未知 \(U_i\) 作上端。

**从窗推到几何增长。** (P7) 从 \(m\) 层的紧盒伸向第 \(n\) 层，仅在起点用短边压强，其余两轴的长度已在体积中约去。用一个固定起点的真实压强给 \(W_n(S)\le C_I16^n\)，这个常数不随 \(N\) 改变。若全部奇根缺位，按 [WINDOW §5](WINDOW.md) 的半移和 P3 已给严格初值。具体地 \(a_n(2S)/8\le3a_n(S)/4\) 和比较首根所得等号直接迫使 \(a_n(S)=0\)，不依赖先验界。

对于 \(N/4\le n\le3N/4\)，从 \(m=n\) 到停止层只向过去移动。因此 (P8)–(P11) 的 \(r_m=16^{m-n}q/L_m\) 和 \(r_m^{-1/16}\) 的外扩，以及各幂的实际时间都不越界。为明确这里使用的强度，
\[
 \#\{a q\le-\lambda_{ni}(S)\le b q\}
        \le C e^{C_* L_m}
         \quad(r_*\le16^{m-n}q/L_m<32r_*,\quad q\le W_n(S)).
\]
仅当 \(q/L_n\) 达到 \(r_*\) 时用。两个固定相对窗和 (P11) 后的 \(\epsilon,\delta,\eta\) 一律先选。再取整数 \(D\ge\max\{1,4C_*,1/(2\sigma_0)\}\) 及 \(\sigma=1/(2D)\)，这里 \(\sigma_0\) 见 (P4)。则 \(R_{n,N}=e^{D(L_n-1)}\)。当 \(W\ge4R_{n,N}\) 且 \(W\) 大，\(q=W,(1-\epsilon)W/2\) 两种读数均给 \(L_m\le1+2D^{-1}\log q\)。因而中段只有 \(O(\sqrt W)\) 个原指数，近零段的统一余量由 (P11) 后的同一阶数支付。每一轴的 \(19/20\) 保留率由此成立，所有阈值与 \(N\) 无关。三次后得到
\[
 W_n\ge C_1 R_{n,N},\quad N/4\le n\le3N/4
       \quad\Longrightarrow\quad
 W_{n+1}\ge(6859/4000)W_n,\qquad
 R_{n+1,N}\le e^{1/2}R_{n,N}.
\]
关键是 \(6859/4000>e^{1/2}\)。若在 \(N/4\le n\le N/2\) 内启动，则至 \(j=\lfloor3N/4\rfloor\) 时 \(W_j\ge e^{cN}\)。令 \(H_j=h_j+e^{C L_j}=e^{o(N)}\)，无初值给 \(b_j\ge c'H_j^{-9}\)。在该层用 (P2) 证明末段的长时 \(T=W_j^{1/3}\) 比较，
\[
 e^{Tb_j}(1-C H_j e^{-Tb_j/4})
     \le C H_j\exp(C T L_j-c'' W_j/T).
\]
左端趋无穷，右端趋零。这里长时是在第 \(j\) 层实表上按有序根、压强和紧盒上端估计，不调用 \(j\) 之后任意多层的读数。由此启动不可能。余下奇根向指定坐标的搬运、[方形比较](../physical-extremal103/README.md)及[非零标记热权 (T1)](../physical-flataudit103/TRIANGLE.md) 同 (P2)，给 (20)。特别最后一条不要求 \(d_j=O(1)\)。

## 2　只用已知前缀

反设没有初值且 (18) 第一条成立。在对应的前缀列上 (19) 自动成立。对每个 \(i<N\)，不等式
\[
                    U_i^D e^{-|n-i|/2}>2
\]
只可能出现在 \(|n-i|<2D\log U_i\) 内，且必须 \(\log U_i>(\log 2)/D\)。所有此类点的并集大小至多
\[
                  (4+1/\log 2)D\sum_{i<N}\log U_i=o(N).
\]
因此在 \([N/4,N/2]\) 中除 \(o(N)\) 点外有 \(R_{n,N}\le2\)，从 (20) 得
\(\log U_n\ge\log(1+e^{-2C})>0\)，矛盾。该论证也证明以下两个同前缀检验。

* 若无初值，则 \(\liminf_N N^{-1}\sum_{n<N}\log(1+X_nJ_n)>0\)。特别有
\[
                \sum_{n<N}X_n J_n\ge cN\quad(N\text{ 充分大}).    \tag{21}
\]
* 要让 \(R_{n,N}\le A\) 在中段占固定正比例，只给 \(\sum_{i<N}\log U_i=O(N)\) 后再增大 \(A\)，上述并集界还不够用。一次高度 \(\log U_i\asymp N^{1/2}\) 的峰仍可影响同阶多个点。可用的充分条件是
\[
   \lim_{M\to\infty}\limsup_{N}
        \frac1N\sum_{\substack{i<N\\ \log U_i>M}}\log U_i=0 .      \tag{22}
\]
  用 \(A=e^{DM}\) 及同一并集界即可。特别地，若 \(\sum_{i<N}U_i^\eta=O(N)\) 对某个 \(\eta>0\) 成立，则 (19)、(22) 均成立。此时若固定矩形差在这些前缀的中段按密度趋零，也给严格初值。只须在 (22) 适用的同一前缀列上按密度趋零。

## 3　同一谱的三个读数

在一个固定截面上，以 \(\mu_i=e^{-w_i}/K(1)\) 作概率，置
\[
         b=\sqrt{K(1)/K(2)},\qquad Y=b e^{-w_i/2},\qquad
         G(t)=\log E_\mu Y^t .
\]
故 \(G(0)=G(2)=0,\ E_\mu Y^2=1\)，并且
\[
       u^\circ=X[1-(E_\mu Y)^2],\qquad
       v=X[1-e^{-G(6)}],\qquad 2J=G(62)-2G(31).
\]
这里 \(X(2)=K(2)^2/K(4)\)。凸性给
\[
 G(6)\ge-4G(1),\qquad
 G(6)\le(4/29)G(31),\qquad
 2J\ge (2/29)G(31).
\]
因此 \(0\le u^\circ\le v\le4XJ\)。反向须保护一份真空。因 \(E_\mu(Y-1)^2=2(1-E_\mu Y)\le2u^\circ/X\)，首根 \(Y=b\) 且 \(X\mu_1=b^2\)，有 \(b^2(b-1)^2\le2u^\circ\)。又由 \(E Y^{62}\ge1\)，
\[
  1-e^{-2J}
       =\frac{\operatorname{Var}_\mu(Y^{31})}{E_\mu Y^{62}}
       \le 31^2 b^{60} E_\mu(Y-1)^2 .
\]
而 \(2J\le d\le31\log[K(1)/K(2)]=62\log b\)，故
\[
           XJ\le31^2 (1+62\log b)b^{60}u^\circ.                   \tag{23}
\]
最后一步用 \(z\le(1+z)(1-e^{-z})\) 于 \(z\ge0\)。从 \(b\le1+\sqrt{2u^\circ}\) 得
\[
  \log(1+u^\circ)\le\log(1+v)\le4\log U,\qquad
                   \log U\le C\log(1+u^\circ).
\]
后一条在 \(u^\circ\le1\) 用 (23) 的有界系数，在 \(u^\circ\ge1\) 用固定多项式上端。故 (18) 三者等价。对 \(u^\circ,v\) 均有 (21) 的同型下端，以及 (22) 的同前缀替代。这里允许极不平衡的热权，未用热秩有界。

## 4　真实短圆

在短圆对径两片的原联合密度上取逐点平方根 \(A\)，以片 Haar 为底。所有乘幂再按算子乘积解读。其谱为 \(e^{-w_i/2}/\sqrt{K(1)}\)，于是
\[
  u^\circ=\frac1{\operatorname{Tr} A^4}
       \left(1-\frac{(\operatorname{Tr} A^3)^2}{\operatorname{Tr} A^4}\right),
    \qquad
  v=\frac1{\operatorname{Tr} A^4}
              -\frac{(\operatorname{Tr} A^4)^2}{\operatorname{Tr} A^8}.
\]
后者只用四次和八次。右边相对同一短圆先算完整概率，再取原极限。对 \(SU(2)\)，[窄带热幂 (W12)–(W15)](../physical-wilson107/TRACE.md) 证明可用普通报告替换这两项，需保留三位，且每一项的有限格误差在固定物理盒上都要消失。粗表里 \(A\) 的三次幂不能仅按奇异值代换。用整列奇异值恢复 \(u^\circ\) 时改取 \(\sum s_i^3\)，见[整列核验](../physical-wilson107/SPECTRUM.md)。没有将有限样本逐项开根当成总体。

例如在固定未知表上若 \(u_n^\circ=O(1/\sqrt{n+1})\)，则 (18) 成立。更有区别的标量测试是只令 \(u_n^\circ=n\) 于正完全平方数，其余位取 \(1/\sqrt{n+1}\)。此时 \(\sum u_n^\circ/N\to\infty\)，但 \(\sum\log(1+u_n^\circ)/N\to0\)。实际能否出现这种谱还受四轴相容性约束，该测试只核对前缀上端的方向。
