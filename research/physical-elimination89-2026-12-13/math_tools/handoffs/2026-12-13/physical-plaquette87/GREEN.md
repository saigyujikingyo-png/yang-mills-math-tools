# 正响应的整个谱密度与普通短圆的有限阶检验

采用 [ELECTRIC (2)、(7)](ELECTRIC.md) 与 [ENTROPY (32)](ENTROPY.md) 的记号。短圆长 \(j\) 格。所有源从普通 \(j\) 圆与独立高斯按 (7) 抽取。对每个 \(u,\xi\)，在 \(R=A/Z\) 的正交本征标架中写 \(\lambda_a\) 和 \(B_{i,ab}\)，其中 \(B_i=\partial_{\xi_i}R\)。\(\lambda_a\) 包含零空间。\(p_a\) 专指无源时 \(T^j/Z_j\) 的概率谱。两者不要混用。

## 1　一次性识别所有正响应

对连续实函数 \(\phi\) 置
\[
 \int_0^1\phi(x)\,d\Gamma(x)
 =\frac12\int_0^\beta E_{\mu_u}
      \sum_{i,a,b}|B_{i,ab}|^2
        \int_0^1\phi((1-\theta)\lambda_a+\theta\lambda_b)\,d\theta\,du.
                                                                    \tag{37}
\]
这里 \(\Gamma\) 是正测度，和斜盒比较中同名的费用无关。重根处按投影块取 Hilbert–Schmidt 范数，给出的值不依赖所取标架。多项式情形可写为 \(R,B_i\) 的有限迹乘积，故可测。再由一致逼近及 (32) 的第一项得到任意连续 \(\phi\)。

有精确恒等式
\[
 \boxed{\qquad
    d\Gamma(x)=D(x)\,dx,\qquad
    D(x)=\sum_a\{\min(x,p_a)-xp_a\}
        =1-x-\sum_a(p_a-x)_+ .
       \qquad}                                                      \tag{38}
\]
在 \(\phi(x)=(1-x)^{q-1}\) 时，(37) 中对 \(\theta\) 积分给
\[
 \frac1q\sum_{a'=0}^{q-1}
          (1-\lambda_a)^{a'}(1-\lambda_b)^{q-1-a'} .
\]
因而左侧为 (32) 的第 \(q\) 项，等于
\(\sum_a[(1-p_a)-(1-p_a)^{q+1}]/[q(q+1)]\)。另一方面，单位区间两端取零的 \(-d^2/dx^2\) 的 Green 核是 \(\min(x,p)-xp\)。对 \(x\) 直接积分，即见它与 \((1-x)^{q-1}\) 的积分正是上述标量值。对 \(p_a\) 求和时可用非负收敛。多项式稠密性给 (38)。

特别地，此正响应有一个**与格距、裸参数、体积及群都无关**的上端 \(D(x)\le1-x\)。它自 \(x=p_{\max}\) 起恰好饱和，且此前严格小于。在 \(0<x<1\)，右导数是 \(\#\{a:p_a>x\}-1\)，分布意义的 \(-D''\) 为所有内点概率的计重测度。由 (38) 或 (32)，
\[
          H_j=\int_0^1 D(x)\frac{dx}{x},\qquad
 \frac12\int_0^\beta E_{\mu_u}J_q\,du\le\frac{1}{q+1}.
\]
若只有普遍上端 \(1-x\)，在小 \(x\) 处的熵估计仍是发散的。

## 2　对任一 \(k\) 直接取一次正矩

设 \(k\ge2\) 为整数。定义
\[
 \begin{split}
  \mathcal W_k(u,\xi)
   &=\sum_i\sum_{\ell=1}^{k-1}
       \|R^{(\ell-1)/2}B_i R^{(k-1-\ell)/2}\|_{\rm HS}^2\\
   &=\frac{H}{Z^k}\big(C+(k-1)|z-m|^2\big).
 \end{split}
\]
第一行的和指 \(i\) 遍历全部实分量、\(\ell=1,\ldots,k-1\)。第二行由 (3) 的中心值 \(m\) 改成 \(z\) 逐项展开。\(H=\operatorname{Tr}A^k\) 沿用 [ELECTRIC](ELECTRIC.md) 的长圆配分记号。对 \(\phi=x^{k-2}\) 代入 (37)、(38)，得
\[
 \boxed{\quad
  1-\frac k2\int_0^\beta E_{\mu_u}\mathcal W_k\,du
         =\sum_a p_a^k=\frac{Z_{kj}}{Z_j^k}=e^{-kD_k(j,L)}.
 \quad}                                                            \tag{39}
\]
这给出对所有整数阶的**普通短圆正积分**。与 (8) 的上端比较，这里有加号且保留 \(H/Z^k\)。量的尺度由 \(D_k\) 改为 \(1-e^{-kD_k}\)，大体积时会贴近一。

还有不在末端作近一相减的读法。令
\(Q_k(u)=E_{\mu_u}\operatorname{Tr}R^k\)。按 (32) 的多项式求导，
\(Q_k'=(k/2)E_{\mu_u}\mathcal W_k,\ Q_k(\beta)=1\)，于是
\[
 D_k(j,L)=\tfrac12\int_0^\beta
       \frac{E_{\mu_u}\mathcal W_k}{E_{\mu_u}\operatorname{Tr}R^k}\,du .
                                                                    \tag{40}
\]
分子分母都可从同一原抽法计算。分母可能很小。若以 \(\operatorname{Tr}R^k\) 重新加权，则取到的源律与 [ELECTRIC (4)](ELECTRIC.md) 的 \(\nu_u\) 一般不同。两种正积分的总值相同。

## 3　一个有限形状的单阶检查

定义
\[
 d_q=\frac1{q+1}-\frac12\int_0^\beta E_{\mu_u}J_q\,du
     =\sum_a\int_0^{p_a}(p_a-x)(1-x)^{q-1}\,dx .
\]
以 \(x=p_a\theta\) 代入即得
\[
     \frac{\sum_a p_a^2}{q+1}\le d_q
                          \le\tfrac12\sum_a p_a^2\le p_{\max}/2 .   \tag{41}
\]
故 \(d_q\ge\delta>0\) 给出 \(S_j=-\log p_{\max}\le-\log(2\delta)\)，包括 \(q=1\) 的纯度检测。没有从有限个矩恢复全部熵。还可用任意 \(c>0\)，若 \(M\ge e^c\) 且 \(\operatorname{Tr}h_M(R_j)<c-1\)，则 \(S_j<c\)。若相反 \(p_{\max}\le a=e^{-c}\)，由凹性及标量级数尾和 \(\sum_{q>M}1/[q(q+1)]=1/(M+1)\) 得
\(\sum_b h_M(p_b)\ge h_M(a)/a\ge c-1\)。

现取固定物理 \(t\ge1,\ X=\alpha t,\ \alpha>1\)，原 \(\beta(N,p,N)\)，\(j=\lfloor td_N\rfloor,\ L=\lfloor X d_N\rfloor\)。在同一张形状表上，按先格后原盒取极限。由 [E4](../../2026-12-12/physical-angle85/ENERGY.md) 对三根横边各用一次，
\[
 S_{X,X,X}(t)\ge X^3(1-\alpha^{-2})^3 e_P(t).
\]
[正热谱紧性 (P2)](../../2026-12-12/physical-thermal85/PRESSURE.md) 保证概率谱有序收敛和总质量保持，因此固定阶 \(d_q\) 有极限 \(d_q(t,\alpha)\)。也可以先按 (33) 积分再由 (38) 的多项式读数取极限。于是
\[
 \boxed{\qquad
    t^3e_P(t)\le
       \frac{-\log(2 d_q(t,\alpha))}
                    {\alpha^3(1-\alpha^{-2})^3}.
       \qquad}                                                      \tag{42}
\]
固定 \(\alpha>1\) 时，仅须 \(q=1\) 的积分在全部 \(t\ge1\) 上与 \(1/2\) 保持统一正距离即给三次幂。例如 \(\alpha=2\) 时前因子为 \(8/27\)。在一个长度上也可将 \(2d_q\) 作为纯度下端代入 [PAIR (A1)–(A2)](../../2026-12-12/physical-thermal85/PAIR.md)。特别地，若某一张真实第二层表上存在固定 \(t\) 在 \(\alpha=8\) 时满足
\[
                       \int_0^\beta E_{\mu_u} J_1\,du
                   \ \longrightarrow\ \text{某值}\ \le 2/5,
\]
则纯度至少 \(3/5\)，按该页 §5 有每个指定支撑相 \(\Delta_\xi\ge0.0175/X\)。此处左端是按原限序整个积分的极限。没有断言此阈值已在十月提取上实现。

逐边改变 \(u_e\) 的路径也满足以上各式。此时 (37) 中只计归属该边的 \(i\)，以各自 \(du_e\) 积分并相加。每条路径的总谱密度仍是 (38)。各边单独分到的部分只保证非负。
