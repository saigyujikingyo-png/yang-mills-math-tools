# 非线性内点解及有限格号

采用 [GREEN (480)](GREEN.md)，令
\[
    \mathcal N(w)=Q(w,w)+M(w,w,w)+\beta^{-1}\mathfrak B w,\qquad
          \rho_*=a^4+\frac{a\ell}{\beta S}.
\]
本页只用 \(\|\mathfrak B\|\le C\)，因此即使保留线性项也可用。\(Q,M\) 是固定支撑的平移不变表达，\(Q\) 的每项可写成一份不带差分的因子乘一份一阶差分，见 [MEAN (398)](../bulk-three63/MEAN.md)。\(M\) 可用三个无差分的因子。由 (402) 对新盒长的验证，\(|u|+S|\nabla u|\le C a\) 在同心半宽 \(S/4\) 的盒中成立。

## 1　保留整个平滑非线性

取内盒 \(D'\) 为半宽 \(S/5\)，令 \(\chi\) 在半宽 \(S/8\) 以内为一，在半宽 \(S/6\) 以外为零，值在 \([0,1]\)。在 \(D'\) 上定义
\[
 \|w\|_*=\|w\|_\infty+S\|\nabla w\|_\infty,\qquad
       v=u+\mathcal T[\chi(\mathcal N(u)+r-\mathcal N(v))],
                 \qquad \mathcal T=\Delta^{-2}D_1 .
\]
差分只用盒内两端，括号内函数在支撑外延零。由 [MEAN (400)](../bulk-three63/MEAN.md)，\(\|\mathcal T[\chi f]\|_*\le CS^2\|f\|_\infty\)。当 \(\|v\|_*,\|w\|_*\le C_0 a\) 时，
\[
 \|\chi(\mathcal N(v)-\mathcal N(w))\|_\infty
       \le C_{C_0}(a/S+a^2+\beta^{-1})\|v-w\|_* .
\]
选 \(C_0\) 至少为 \(2\|u\|_*/a+2\) 的统一上端。由
\[
       Sa+S^2a^2+S^2/\beta=o(1),\qquad S^2\rho_*=o(a)
\]
得上述映射最终为球内严格压缩，唯一不动点 \(v\) 可依可测迭代选取，且
\[
 \boxed{\quad
 \|v\|_*\le C a,\qquad \|u-v\|_*\le C S^2\rho_*,\qquad
       \Delta^2 v=-D_1\mathcal N(v)
                   \quad\text{在半宽 } S/9\text{ 内}.
 \quad}                                                          \tag{484}
\]
最后一式直接用 \(\Delta^2\mathcal T=D_1\)，对 \(D_1\) 预留截断裕量。这样 \(r\) 只用上确界，无需对它求高阶差分。

## 2　前差位移及阶乘上端

任意固定 \(C_1\) 和整数 \(1\le k\le C_1\ell\)，在半宽 \(S/24\) 的内盒有
\[
             \|\nabla^k v\|_\infty\le C a(C k/S)^k.              \tag{485}
\]
这里 \(\nabla^k\) 表任一有序的混合正向差分。证明需保留离散乘积规则中的位置位移。

令 \(B\) 为半宽 \(S/10\) 的盒，\(d(x)=\operatorname{dist}_\infty(x,B^c)\)，取
\[
  d_j(x)=(d(x)-c_0 j)_+,\qquad w_j=\frac{j!}{(j+1)^2},\qquad
  A_j=\max_{d_j(x)>0}\frac{d_j(x)^j |\nabla^j v(x)|}{w_j}.
\]
最大值取所有方向和混合次序，\(c_0\ge2\) 固定，\(A_0\le C a\)。对非负整数 \(k,l\)，权满足
\[
  \sum_{k+l=j}\binom jk w_k w_l\le Cw_j,\qquad
  \sum_{k+l=j}\binom jk w_k w_{l+1}\le Cw_{j+1}.
\]
第一式约去 \(j!\) 后按较小下标求 \(\sum (k+1)^{-2}\)。第二式用 \(\binom jk\le\binom{j+1}k\)。三因子也按第一式两次得到相同阶。

设 \(A_i\le L a B_0^i\) 对 \(0\le i\le j\) 已成立，常数 \(L,B_0\ge1\) 待定。固定 \(x\) 写 \(d_*=d_{j+1}(x)>0\)。若 \(d_*\le C_2(j+1)\)，直接用
\(|\nabla^{j+1} v|\le 2^{j+1}C a\) 和
\((j+1)!\ge ((j+1)/e)^{j+1}\)，得相应归一量至多 \(C a C_3^{j+1}\)，其中 \(C_3\) 固定。取 \(C_2\) 充分大之后，余下情形可用半径
\[
             r_x=\left\lfloor\frac{d_*}{20(j+1)}\right\rfloor
\]
对 \(\nabla^j v\) 应用 [MEAN (401)](../bulk-three63/MEAN.md)。截断和差分的全部位置都在 (484) 的有效区。

具体地，\(Q\) 的 \(j\) 阶差中两因子差分总阶为 \(j+1\)，\(M\) 的为 \(j\)。乘积规则在一个因子上取正差，其他因子可以按次序留在原点或移一步。故差分阶为 \(h\) 的因子，基点离 \(x\) 至多
\(r_x+j+1-h+C_4\)，其中 \(C_4\) 吸收所有固定局部位移和将负向差转为正向差的位移。于是该因子基点 \(y\) 满足
\[
    d_h(y)\ge d_* -r_x-C_4 >0,\qquad
           (d_*/(d_*-r_x-C_4))^{j+1}\le C.
\]
此处 \(C_2\) 先大于固定倍的 \(1+C_4\)。同样的距离估计用于 (401) 中未微分右端所需的 \(\nabla^j v\) 自身。

由 (401)，将点态结论乘 \(d_*^{j+1}/w_{j+1}\)。第一项用
\(r_x^{-1}\le C(j+1)/d_*\)、
\((j+1)w_j/w_{j+1}\le4\)，得 \(C A_j\)。
在 \(Q\) 中，阶数 \(j+1\) 的因子必和零阶因子配对，其合计至多 \(C S A_0 A_{j+1}\)。其余项由上面的卷积权估计，合计至多 \(C S L^2 a^2 B_0^{j+1}\)。
另外两项用 \(r_x d_*\le S^2\)。取全体上确界，可得
\[
 \begin{split}
 A_{j+1}\le{}& C a C_3^{j+1}+C L a B_0^j
       +C S a A_{j+1}+C S L^2 a^2 B_0^{j+1}\\
       &+C S^2(L^3a^3+\beta^{-1}L a) B_0^j .
 \end{split}
\]
先取 \(L\) 支付基阶，再固定 \(B_0\) 充分大，最后取 \(\beta\) 充分大吸收全部带小量的项。常数不随 \(j\) 增长，所以归纳得到 \(A_i\le L a B_0^i\)。在半宽 \(S/24\) 的内盒内 \(d_k(x)\ge cS\) 对 \(k\le C_1\ell\) 一致成立，由 \(w_k\le k^k\) 即得 (485)。

## 3　有限编码

按 [MEAN (405)](../bulk-three63/MEAN.md) 的同一离散 Newton 展开，存在固定 \(c>0\)，在半宽 \(cS\) 的盒中用对数基数 \(O(\ell^5)\) 的格号重造 \(u_{\rm app}\)，使
\[
 \boxed{\qquad
     \|u-u_{\rm app}\|_\infty
                      \le C S^2\!\left(a^4+\frac{a\ell}{\beta S}\right)
                                 +\beta^{-3}.
 \qquad}                                                        \tag{486}
\]
确实选 \(k=\lceil C_1\ell\rceil\)，取小盒左下角作基点，最大步数 \(m_0\le9c S\)。由 (485) 截断误差至多 \(C a(9 e C c)^k\)，先固定小 \(c\) 再取足够大的 \(C_1\)。储存 \(\binom{m_0}j\partial^\nu v\) 的各坐标，\(j=|\nu|<k\)。其模至多 \(C e^{Ck}\)，格号步长取 \(\beta^{-3}/(C'(1+k)^4)\) 即可。恢复系数模至多一，坐标数 \(O(k^4)\)，舍入总误差和截断误差可压到 \(\beta^{-3}\)。最后用 (484) 即得。所有格号只用同一份给定外墙下的原均值，未要求不同外墙彼此独立。
