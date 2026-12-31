# 高熵端的收敛展开与最优预测

沿 [Capacity C1、C6](Capacity.md) 的平稳符号过程问题。此处只需 \(\sum_{j\ge1}|\delta_j|<\infty\) 和 \(a=\sum_{j\ge1}\delta_j^2>0\)。记
\[
 b_j=\sum_{r\ge1}\delta_r\delta_{r+j},\qquad
 c_j=\sum_{r\ge1}(\delta_r b_{r+j}+b_r\delta_{r+j}),\qquad
 B=\sum_{j\ge1}\delta_j b_j,
\]
\[
 D=\sum_{j\ge1}\delta_j c_j+\tfrac12\sum_{j\ge1}b_j^2
           -\frac{3a^2-2\sum_{j\ge1}\delta_j^4}{12}.
\]
取 \(\zeta=\log2-R,\ t=\sqrt{2\zeta/a}\)（本页 \(t\) 只作局部参数）。则
\[
 \boxed{F(R)=\delta_0+2at+2Bt^2+
              2(D-2B^2/a)t^3+O(t^4).}                         \tag{H1}
\]
对充分小的 \(t\ge0\)，右端可继续展开成有正收敛半径的幂级数，且最优平稳过程唯一。完整过去 \(x_j=\sigma_{-j}\) 下，下一位的条件均值有连续版本，满足一致展开
\[
 m_*(x)=tW(x)+t^2\{V(x)-2BW(x)/a\}+O(t^3),\qquad
 W=\sum_{j>0}\delta_j x_j,\quad V=\sum_{j>0} b_j x_j.             \tag{H2}
\]
该级数描述已经过原场极限的变分问题。没有估计 Wilson 余项与移动热分辨率的相对大小。

## 1　把平稳关系逐项移到最近一位

有限集 \(A\subset\{1,2,\ldots\}\) 对应乘积 \(x_A=\prod_{j\in A}x_j\)，空积为一。用范数
\[
 \Big\|\sum_A f_A x_A\Big\|=\sum_A(1+|A|)|f_A|.
\]
这是完备代数，因乘法对应对称差，且 \(1+|A\triangle B|\le(1+|A|)(1+|B|)\)。级数一致收敛。记 \([f]_0=f_\varnothing\)，即公平独立过去的期望。定义线性算子
\[
 L1=0,\qquad Lx_A=x_{\{j-\min A:j\in A,\ j>\min A\}}\quad(A\ne\varnothing).
\]
有 \(\|L\|\le1\)。对任意平稳过程，令 \(m=E[\sigma_0\mid x]\)，将每个非空乘积的最近一位移到时间零，有精确式
\[
                      E f=[f]_0+E[m Lf].                         \tag{H3}
\]
不要求原过程可由有限记忆预测。

对充分小的实参数 \(\lambda\)，解
\[
 g=\lambda W+L\log\cosh g,\qquad P(\lambda)=[\log\cosh g]_0.      \tag{H4}
\]
在代数的一个足够小的固定球上，\(\log\cosh z\) 的绝对幂级数以二次项起步，故右边把球映入自身，Lipschitz 常数小于 \(1/2\)。同一估计适用复参数小圆盘，由零起迭代一致收敛，解与 \(P\) 解析。\(g\) 是过去全翻号下的奇函数，因为 \(L\) 将无常数的偶次乘积变成奇次乘积。

## 2　精确对偶和条件分布

写 \(\phi(m)=\log2-h_2((1+m)/2)\)，\(D_{\rm Ber}(m\|m')\) 表示两只取值 \(\pm1\)、均值为 \(m,m'\) 的概率律间的相对熵。由 (H3) 与 (H4) 立得
\[
 P(\lambda)-\{\lambda E[\sigma_0 W]+h(\nu)-\log2\}
   =E[\phi(m)-mg+\log\cosh g]
   =E D_{\rm Ber}(m\|\tanh g).                                 \tag{H5}
\]
因此所有取等者的条件均值都等于 \(\tanh g\)。取等过程存在，按此连续条件律从任意过去开始逐步生成符号，再取平移平均的柱概率收敛子列。极限平稳，条件均值恒等式通过过去柱函数测试及一致连续性传入极限。

令 \(m'=\tanh g\)，若两个过去只改第 \(j\) 位，则两只下一位分布的总变差至多 \(a_j=\sum_{A\ni j}|m'_A|\)。小 \(\lambda\) 下 \(\sum a_j\le\|m'\|<1\)。若有两个取等过程，从它们各自的平稳过去开始，用同一个均匀数逐步抽下一位，仍作平移平均取极限，得到保持两边边缘的平稳耦合。由两条件概率之差，单点不等概率 \(d\) 满足 \(d\le d\sum_j a_j\)。故两律相同。此论证只在小参数使用。

记该过程为 \(\nu_\lambda\)。由 (H5) 的取等下支撑直线及 \(P\) 可微，
\[
 P'(\lambda)=E_{\nu_\lambda}[\sigma_0 W],\qquad
 \log2-h(\nu_\lambda)=\lambda P'(\lambda)-P(\lambda).
\]
当 \(\lambda>0\) 小，若右端为 \(\zeta\)，则 (H5) 给 \(F(R)=\delta_0+2P'(\lambda)\)，且任何取等者都必须具有恰好熵率 \(R\) 并在 (H5) 取等。对任意熵率至少 \(R\) 的过程，(H5) 还给
\[
 E|m-m'|^2\le
 \lambda\big\{F(R)-\delta_0-2E[\sigma_0 W]\big\},
\]
因为 \(\phi''\ge1\)。这里 \(m'\) 在被测试过程自身的过去上取值。

## 3　系数和余项

由 (H4) 逐阶比较，
\[
 g=\lambda W+\lambda^2 V+\lambda^3 U+O(\lambda^4),\qquad
 V=L(W^2)/2,\quad U=L(WV)=\sum_{j\ge1} c_j x_j .
\]
平方中的重复指标形成常数，经过 \(L\) 消失。公平独立下的四阶矩为 \([W^4]_0=3a^2-2\sum_j\delta_j^4\)，所以
\[
 P(\lambda)=a\lambda^2/2+B\lambda^3+D\lambda^4+O(\lambda^5).
\]
\(P''(0)=a>0\)，故 \(\lambda P'-P\) 在零右邻域严格递增。对该式除以 \(\lambda^2\) 取正根得 \(t=\lambda+O(\lambda^2)\) 的解析关系，解析反演给
\[
 \lambda=t-2Bt^2/a+(10B^2/a^2-3D/a)t^3+O(t^4).
\]
代回 \(2P'\) 和 \(\tanh g\) 即得 (H1)、(H2)。其中 \(a=A_2,B=A_3\) 与原稿 (C8) 相同。再高阶只需在 (H4) 中用已知低阶系数取下一阶。

