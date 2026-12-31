# 常号二阶读数和奇滞后尾的等价条件

沿 [Spectral](Spectral.md) 的原场定义，令 \(n=\lfloor\beta\rfloor\)。仅假设 \(N/\beta\to\infty\)，保留纵周期偶、横周期及固定横距条件。记
\[
 C_r=C_r^\beta,\qquad a_j=C_{2j+1},\qquad
 V_m=E\left|\sum_{a=0}^{m-1} f_a\right|^2 .
\]
则下列三项等价。

1. \(V_n/n\longrightarrow6D_{\rm const}\)。
2. \(\lim_{L\to\infty}\limsup_\beta\sum_{j=L}^{n} a_j=0\)。
3. 任意固定 \(A>0\) 均有
   \(\lim_{L\to\infty}\limsup_\beta\sum_{r=L}^{\lfloor A n\rfloor}|C_r|=0\)。

证明使用 (3)、(21)、(23) 和共同前缀的正交性。无需预先排除 \(|x|>1\) 的谱，也无需长达 \(\beta^2\) 的中段。

## 1　先取得任意固定倍长度的有界性

由 (21)，\(a_j=\int x^{2j}\,d\mu_\beta\ge0\)，
\[
 |C_{2j+2}|\le \sqrt{a_j a_{j+1}}\le(a_j+a_{j+1})/2.       \tag{M1}
\]
固定倍 \(n\) 范围内所用的全部矩在最终的 \(N-3\) 以下。由 (23) 的公共常数版和 \(\mu_\beta(\mathbb R)=C_1=O(1)\)，
\[
 \sum_{r=2}^{\lfloor Bn\rfloor} (C_r)_-
 \le\sum_{l=1}^{\lfloor Bn\rfloor}\int_{x<0}|x|^l\,d\mu_\beta
 \le C\sum_{l\ge1}(C'/\sqrt\beta)^l=o(1)                         \tag{M2}
\]
对每个固定 \(B\) 成立。第二个不等式只对左侧有限个 \(l\) 以 Cauchy 用到 \(2l\) 次矩，随后仅把数值上界延长。

第一项直接给 \(V_n=O(n)\)。若由第二项出发，固定滞后有界及 M1 也给 \(V_n=O(n)\)。每个相邻 \(n\) 步段去掉共同前缀后，其和的二范均为 \(\sqrt{V_n}\)，故对每个固定正整数 \(b\)，
\[
 V_{bn}\le b^2V_n,\qquad
 \frac{V_{bn}}{bn}=C_0+2\sum_{r=1}^{bn-1}(1-r/(bn))C_r.
\]
选 \(b>4B+4\)，则 \(j\le Bn\) 时奇滞后 \(2j+1\) 的 Fejér 权至少 \(1/2\)。所有负贡献由 M2 控制。因此
\[
                    \sum_{j=0}^{\lfloor Bn\rfloor}a_j=O_B(1).
                                                                  \tag{M3}
\]

## 2　把短范围的小尾传到任意固定倍长度

若第一项成立，去掉 \(V_n/n\) 中固定滞后 \(r<2L+1\)。由 (3) 和 \(D_{\rm const}=\delta_0+2\sum_{r>0}\delta_r\)，余项在依次取 \(\beta\to\infty,L\to\infty\) 后趋零。由 M2 与前半段的权下界，
\[
          \lim_{L\to\infty}\limsup_\beta
                     \sum_{j=L}^{\lfloor n/8\rfloor}a_j=0.        \tag{M4}
\]
第二项也直接给 M4。

给定 \(A>0\)，取整数 \(d>8A+1\)。对每个 \(j\) 令 \(i_j=\lfloor j/d\rfloor,\ k_j=2j-i_j\)。非负偶矩的 Cauchy 给 \(a_j\le\sqrt{a_{i_j}a_{k_j}}\)。每个 \(i_j\) 的值至多重复 \(d\) 次，而 \(k_j\) 严格递增，故
\[
 \left(\sum_{j=L}^{\lfloor A n\rfloor}a_j\right)^2
 \le d\left(\sum_{i=\lfloor L/d\rfloor}^{\lfloor n/8\rfloor}a_i\right)
       \left(\sum_{k=0}^{\lfloor 2An\rfloor}a_k\right).           \tag{M5}
\]
M3、M4 使右端在相同的二重极限下趋零。再用 M1 即得第三项。反过来，第三项取 \(A=3\) 可得第二项，取 \(A=1\) 并展开 \(V_n/n\) 可得第一项。证毕。

第三项逐滞后保留至多 \(t=\sum s_a^2\) 个非零有序对，故对每个 \(m\le A\beta\) 及任意预定表，
\[
 E\left|\sum_{a<m}s_af_a\right|^2
              =6\mathcal D_m(s)+o_A(t).
\]
当 \(t=0\) 时两侧严格为零。该方向可直接接入原稿 (8)。本页只把所需输入改写为等价读数，M3 在证明中仍依赖第一或第二项。
