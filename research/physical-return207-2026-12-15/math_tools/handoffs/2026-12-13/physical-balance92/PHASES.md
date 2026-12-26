# 在同一类读数中分离任意热矩

## 1　相位筛选

沿用 [PROBE](PROBE.md) 的同片独立复高斯、同一 \(G\) 和读数 \(X_j\)。
这里 \(p_n=\sum_i\lambda_i^n\)，\(\Lambda=\max_i\lambda_i=1/K\)。取整数
\(n\ge2\)，\(r\) 为 \(n\) 的正倍数，\(\omega=e^{2\pi i/n}\)。定义
\[
    D_{n,r}=\sum_{j=1}^r\omega^j X_j/\sum_{j=1}^r X_j,\qquad
    A_{n,r}={r^{n-1}\over(n-1)!}\operatorname{Re}\mathbb E D_{n,r}^{\,n}.
                                                                         \tag{6}
\]
取幂在取实部之前。样本值可有负号，不能把实部换成模。对任意这样的 \(n,r\)
\[
  {p_n\over(1+n\Lambda/r)^n}\ \le A_{n,r}\le p_n\le\Lambda^{n-1}.
                                                                         \tag{7}
\]
\(n=r=2\) 给 \(A_{2,2}=2\mathbb E D^2\)。
对任意实秩参数 \(M\ge1\) 还有锐的单向检验
\[
 K\ge M\quad\Longrightarrow\quad
 A_{n,r}\le { M^{1-n}\over\prod_{j=0}^{n-1}(1+j/(rM))}.                  \tag{8}
\]
当 \(M\) 为整数，秩 \(M\) 的平坦谱取等。若 \(K>M\) 则严格小于右侧。
\(M\) 是任意实数，可用作先验待排除的值。高次检验用来读出
\(p_n\) 中占主导的少量重根。一般谱的 \(1/p_2\) 会比 \(K\) 大很多。

## 2　无交叉幂的恒等式

令 \(\operatorname{Tr} G=1\)，\(U=\sum_j \omega^j X_j/r\)，
\(W=\sum_j X_j/r\)，\(L,x_i\) 如 (4)。在零附近展开
\[
 \mathbb E e^{-tW+zU}
 = L(t)\prod_i[1-(z x_i/r)^n]^{-r/n}.
\]
第一项非常数幂恰为 \(n\)，系数只有 \(\sum_i x_i^n\)。
用 \(W^{-n}\) 的 Laplace 积分，交换期望的绝对可积性由 \(|U|\le W\) 保证，得
\[
 A_{n,r}=\int_0^\infty {t^{n-1}\over(n-1)!}L(t)\sum_i x_i^n\,dt .         \tag{9}
\]
\(L(t)\ge e^{-t}\) 且 \(x_i\ge\lambda_i/(1+t\Lambda/r)\)，
用均值为 \(n\) 的 Gamma 测度给 (7) 左端。记
\(\alpha_i=x_i/\sum x_i\)，其前缀被 \(\lambda\) 的前缀控制。
定义
\[
 B_n(\alpha)={n!\over r^n}[z^n]\prod_i(1-z\alpha_i)^{-r}
   =\sum_{\pi\in S_n}
        \prod_{C\ {\rm cycle\ of}\ \pi} r^{1-|C|}\sum_i\alpha_i^{|C|}.
\]
最后一式来自对数的逐幂指数展开，每个长 \(j\) 的循环给 \(1/j\)，
相同长度的循环再除以排列数。\(n!\) 将之转为带标号计数，恒等置换项
恰为 1，故 \(B_n\ge1\)。
对 \(L\) 的 \(n\) 阶导数，
\[
 (-1)^n L^{(n)}(t)=L(t)(\sum_i x_i)^n B_n(\alpha).
\]
因此 (9) 也是 \(\sum_i\alpha_i^n/B_n(\alpha)\) 在
\(t^{n-1}(-1)^nL^{(n)}dt/(n-1)!\) 下的平均。该测度为概率。
由谱前缀和 \(B_n\ge1\) 得 (7) 的右端。

## 3　保留归一分母

对任意 \(n\) 可改用一阶导数的概率律，
\[
 d\nu(t)=-L'(t)\,dt=L(t)\sum_i x_i(t)\,dt .
\]
若 \(K\ge M\)，有
\[
   x_i\le \frac1{M+t/r},\quad \sum_i x_i\ge\frac{1}{1+t/(rM)},\quad
   L(t)\le L_M(t)=(1+t/(rM))^{-rM}.
\]
最后一步积分 \(-(\log L)'\) 即得。由 (9)
\[
 A_{n,r}\le\frac{1}{(n-1)!}
    \int \left(\frac{t}{M+t/r}\right)^{n-1}d\nu(t).
\]
被积函数递增，\(\nu\) 的生存函数正是 \(L\)，故可换为 \(-L_M'\,dt\)。
此时 \(v=t/(rM+t)\) 的分布是 \(\operatorname{Beta}(1,rM)\)，
所需积分为 \(r^{n-1}/\prod_{j=1}^{n-1}(rM+j)\)，得到 (8)。
当 \(K>M\) 时逐点 \(x_i\) 的上界已严格。整个论证只要 (9)，不再限制 \(n^2/(rM)\)。

还可用循环数独立复核 \(rM+1\ge n(n-1)/2\) 的范围。
将 \(B_n\) 中的置换权写成和，每个置换精确出现一次。平坦秩 \(M\) 时
和为 \(B_*=\prod_{j=0}^{n-1}(1+j/(rM))\)，权为 \((rM)^{\#C-n}\)；
往已有 \(j\) 个元素的置换中加一个元素，可单开一圈或插在任一元素之后。
对任意实 \(M>0\) 这给同样的正权分布。
若 \(K\ge M\)，则 \(\max_i\alpha_i\le1/M\)，
\(v=M^{n-1}\sum_i\alpha_i^n\le1\)，每个长度 \(j\ge2\) 的循环满足
\[
 \sum_i\alpha_i^j\ge M^{n-j}\sum_i\alpha_i^n=M^{1-j}v.
\]
固定点权仍为一。以平坦权归一，记 \(N\) 为长度至少二的循环数，
有 \(B_n/B_*\ge\mathbb E_* v^N\)。每个非单点循环至少含一对同圈元素，
任何一对同圈概率恰为 \(1/(1+rM)\)，由先插入这两个元素和共轭不变性可知。
所以 \(\mathbb E_*N\le n(n-1)/(2+2rM)\le1\)，Jensen 给 \(B_n\ge vB_*\)。
若 \(v<1\)，因恒等置换有正权且存在非单点循环，Jensen 严格。
将此代入 (9) 的概率平均即证 (8)。

## 4　适用范围

取 \(r\) 为不小于 \(n^2\) 的倍数后，
\(e^{-1}p_n\le A_{n,r}\le p_n\)。因
\(\Lambda^n\le p_n\le \Lambda^{n-1}\)，固定非零 \(G\) 时
\(A_{n,r}^{1/(n-1)}\to\Lambda\)。这个极限不与细化自动交换。
即使每份读数精确，(6) 的有符号均值也可能很小。
目前没有证明在 \(n\) 或 \(K\) 增长时需要的样本数为多项式。
