# 正比例副本直接带给同一张壳的维数

仍用 [XC1–11](SHELL.md)。这里的维数只数约束读数投到开顶端谱窗的像。索引极多时不把每列都用同一个上确界。

## 1　整列符号

对全部 \(n\) 份取
\[
 F(U_1,\ldots,U_n)=s(U_1)\otimes\cdots\otimes s(U_n),\qquad
 B=\tfrac12(F-F\circ(12)).
\]
坐标按有序词 \(\mathbf j=(j_1,\ldots,j_n)\) 排。逐点 \(\|F\|=1\)，\(\|B\|\le1\)。只有前两份强制反号，下面不需要每对的字母都互异。记 \(d=D n/D_*\)，取 \(d<1\)。则
\[
 \begin{split}
 \mathbb E\|B\|^2
   &=\tfrac12(1-\mathbb E\langle s(U_1),s(U_2)\rangle^2)
         \ge\tfrac12-O(X^{-3/5}),\\
 \mathbb E_Y\sum_{\mathbf j}\|(I-E_y(d))B_{\mathbf j}\|_y^2
   &\le C/D+2e^{-cV}.                                             \tag{XC12}
 \end{split}
\]
第一行用 XC5 在前两份回到硬号后碰撞率 \(\sum_j\Pr(\bar A=j)^2\)。第二行由 XC2、XC3 与 \(\sum\langle F_{\mathbf j},\sum_i (G_{\rm hb})_i F_{\mathbf j}\rangle\le C n/D_*\)，无需连乘 \(n\) 次近似不等式。给定 \(Y\) 后，一般不能再分解成张量。

## 2　拿排列数而不损失壳的概率

给原场后各自独立抽字母，概率为 \(s_j(U_i)^2\)。令 \(N_j\) 为该词的重数，\(b(\mathbf j)=n!/\prod N_j!\)，仍置 \(m_0=\min(n,X)\)。有
\[
  n\log n-\log(n!)\le n,\qquad
  \mathbb E\,{1\over n}\sum_j N_j\log N_j
  \le\sum_j q_j\log(1+(n-1)q_j)
  \le\log(n/m_0)+C .                                               \tag{XC13}
\]
在每个位置给其取值，另外 \(n-1\) 个独立。最后一步对 \(j\ne0\) 用 \(q_j\le C/X\)，对 \(j=0\) 只需 \(q_0\log X=O(1)\)。要由期望得到一边概率，改用非负量
\[
  H={1\over n}\sum_{j:N_j>0}N_j\log_+(m_0N_j/n).
\]
用 \(\log_+v\le\log(1+v)\) 给 \(E H\le C\)，于是
\[
 \Pr\{b(\mathbf j)<(m_0 e^{-1-R})^n\}\le C/R.                    \tag{XC14}
\]
条件于 \(Y\) 客观的排列对称使每个给定词的概率至多 \(1/b(\mathbf j)\)。故限制到 XC14 的好词（投影 \(\Pi\)）有
\[
 \mathbb E\|B(I-\Pi)\|^2\le C/R,\qquad
 \|B\Pi\|_{\ell^2\to L^2(\rho_y)}^2
 \le 2^n(e^{1+R}/m_0)^n.                                         \tag{XC15}
\]
这里把 \(B\) 视为列算子。只需对 \(F\Pi\) 估计，因输出反号化是条件正交投影。每个原场上 \(F\) 至多 \(2^n\) 个非零项，逐行 Cauchy 后积分即可。小热浴变化只用于 XC12，完全不对好词的选择求导。

任给固定 \(0<\epsilon<1/4\)，依次选 \(D,R\) 充分大。XC12 首行中的 \(1/2-\|B\|^2\) 逐点非负。Markov 给出除去概率小于 \(\epsilon\) 的壳，\(\|E_y(d)B\Pi\|_{\rm HS}^2\ge1/4\)。由 XC15，
\[
 \boxed{\quad
 \log\operatorname{rank}(E_y(D_\epsilon n/D_*) B)
          \ \ge\ n\log\min(n,X)-C_\epsilon n .
 \quad}                                                          \tag{XC16}
\]
维数上界为 \(n\log(M+1)\)（取对数）。取 \(n\asymp X\) 达到同一首项 \(n\log X\)，窗宽仅 \(C_\epsilon/(L^2\log X)\)。热浴的物理格步没有变化。若把步的定义改成一对更新，则另计每步平均的 \(n/2\) 对。

## 3　保留原两片读数

对 \(n\le c_\epsilon X\) 把 \(s\) 换成 \(e_{\bar A}\)，所得表为 \(\bar B\)。由 XC5，\(\mathbb E\|B-\bar B\|^2\le Cn/X\)，其中 \(C\) 不依赖 \(n\)。因此对任意固定 \(\epsilon>0\)，取 \(c_\epsilon\) 小，将 XC12 的第二行右端改为 \(2C/D+4e^{-cV}+C'n/X\) 即可。此时 XC15 无需 \(2^n\) 因子。得到
\[
 \log\operatorname{rank}(E_y(D_\epsilon n/D_*)\bar B)
       \ge n\log n - C_\epsilon n.                               \tag{XC17}
\]
合并后的号是原号的函数，所以换回**全原号**投影，只会增加列空间。若取 \(n\) 为不超过 \(X/\ell\) 的最大偶数，便在 \(D_\epsilon/(L^2\ell^2)\) 窗和至少 \(1-\epsilon\) 的壳概率得到 \((1-o(1))n\log X\) 的对数维数。\(n\) 取常数时 XC17 的右端可以为负。这里没有把 \(n\) 份更新的结论降回两份核。

## 4　为什么均匀排列的计数有用

假设只知硬号概率为 \(1/M\)，每份另带独立均匀扰动 \(\xi_i\in[0,(3n)^{-1}]\)。令标量 \(Y_i=(n+1)^{A_i}+\xi_i\)。总和的整数部分完全给出重数，不提供次序。可将所有 \(Y_i\) 同乘一个很小正数，放进任意指定长度的区间。给定总和后至多 \(n!\) 个有序词可能，头两份也至多 \(\binom n2\) 个不等无序对。若 \(n=o(\sqrt M)\)，所读字母以趋一概率互异，正好有 \(n!\) 个排列。故仅凭标量守恒、连续分布和交换性，XC17 中 \(n\log n\) 与 XC8 的 \(n^2\) 损失不能一概改成 \(n\log X\)、\(X^2\)。此例不用 Wilson 密度，也不宣称是局部保平衡动力学的例子。
