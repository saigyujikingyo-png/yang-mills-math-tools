# 仅要求一个有足够总概率的好事件

采用[空间分摊](ENTROPY.md)中的 \(A_i,C_i,W_i,U_i,\chi\)。给定近钉 \(C_i\) 和外壳 \(W_i\) 的原内部 Gibbs 核写作 \(K_i\)，取任一只依 \(C_i\) 的参照核 \(\nu_i\)。本节第一式先取关于 Haar 有严格正且有界密度、倒数有界的参照核。界可依赖整张有限格。适用对象包括所有取固定壳值或平均壳值的内部 Wilson 核。

## 1. 一条真实路径上的分数矩

令 \(U\) 是全部局部对数似然的和，所有项读取同一条 Wilson 路径。设 \(r=1+\chi\)。则
\[
 U=\sum_i\log\frac{K_i(A_i\mid C_i,W_i)}{\nu_i(A_i\mid C_i)},\qquad
 \boxed{\displaystyle \log Z(n)\le-r\log E_\mu e^{-U/r}.}          \tag{1}
\]
特别地 \(E\) 可取任意全路径事件，只要 \(\mu(E)>0\)，就有
\[
 \log Z(n)\le E_\mu[U\mid E]-r\log\mu(E)
           \le \operatorname*{ess\,sup}_{E} U-r\log\mu(E).           \tag{2}
\]
即使 \(\mu(E)\) 很小，也能用其对数计价。例如 \(na\sim C\log R\)，用八色空间块，若事件满足 \(-\log\mu(E)\) 和 \(E_\mu[U\mid E]\) 两个上界都为 \(R^{\delta+o(1)}\)，\(0\le\delta<1\)，则由[低能窗下界](../thermal-entropy/ENTROPY.md)得 \(\Delta_\xi\ge 3(1-\delta)/C\)。这里 \(E\) 可以要求全部局部对数似然之和小，允许正负项抵消。

**证明。** 写 \(H_i=(C_i,X_{<i}\setminus U_i,Y,W_i)\)。对于任意 \(Q\ll\mu\)，
\[
 \begin{split}
 I_Q(X;Y)
 &\le\sum_i E_Q D\big(Q(A_i\mid H_i)\,\|\,\nu_i(\cdot\mid C_i)\big)\\
 &=E_Q U+\sum_i E_Q D\big(Q(A_i\mid H_i)\,\|\,K_i(\cdot\mid C_i,W_i)\big)\\
 &\le E_Q U+\chi D(Q\|\mu).
 \end{split}
\]
第一步对链式互信息加上额外条件变量 \(W_i\) 到第二个输入，再把每项的最优参照换成 \(\nu_i\)。末步是[分色相对熵证明](ENTROPY.md)第 1 节。代入该文的精确变分式，得到所有 \(Q\) 上
\(\log Z(n)\le rD(Q\|\mu)+E_Q U\)。取密度正比于 \(e^{-U/r}\) 的 \(Q\) 即 (1)，取 \(\mu(\cdot\mid E)\) 即 (2)。因此即使 \(K_i/\nu_i\) 在罕见场上极大，也不需要为这些场逐一给出一致比值。

## 2. 任意远片标签与热谱的前几项

设 \(\Lambda=\Lambda(Y)\) 是取至多 \(d\) 个值的可测标签。允许 \(\nu_i\) 再依赖该标签。记
\[
 e= \sum_i E_\mu H^2\!\left(K_i(\cdot\mid C_i,W_i),
                                \nu_i(\cdot\mid C_i,\Lambda)\right).
\]
若 \(e<1/4\)，则对 \(\mathsf T\) 按降序的本征值 \(1=t_0\ge t_1\ge\cdots\)，
\[
 \boxed{\displaystyle
   \frac{\sum_{j<d}t_j^n}{Z(n)}\ge (1-4e)^2,\qquad
          \log Z(n)\le\log d-2\log(1-4e).}                         \tag{3}
\]
故只需一个真实边缘下可检验的有界量来控制给定秩外的总热权。这里不需要指定标签所对应的转移本征向量。

**证明。** 最优标签参照仍由[主文](README.md) (2) 前的条件均值得到，在给定 \(C_i,\Lambda\) 后取平均即可。因此可取严格正核。用主文第 2 节的顺序证明，在 \(Y\) 给定后使用该标签对应的生成核，得到
\[
 {\cal A}\!\left(\mu_{XY},\ \mu_Y(dy)
          \prod_i\nu_i(dA_i\mid C_i,\Lambda(y))\right)\ge1-4e.
\]
第二个联合律的密度平方根是 Hilbert–Schmidt 范数一、秩至多 \(d\) 的核。每个标签给一个 \(y\) 端指示函数乘 \(\sqrt{\mu_Y(y)}\)，与一个 \(x\) 端的生成密度平方根。第一个密度平方根为 \(\mathsf T^{n/2}/\sqrt{Z(n)}\)。将它的值域投影到第二核的值域再用 Cauchy，内积平方至多 \(\sum_{j<d}t_j^n/Z(n)\)。确实任意秩至多 \(d\) 的正交投影在该本征基的对角均落在 \([0,1]\) 且和至多 \(d\)，故前 \(d\) 项最大。最后用 \(t_j^n\le1\) 得 (3)。

若另有只依 \(Y\) 的筛选事件 \(E\)，在 \(E\) 的条件律下算 \(e\)，用同一生成核并将第二个联合律的 \(Y\) 边缘换成 \(\mu_Y(\cdot\mid E)\)，则原联合律的亲和度再乘 \(\sqrt{\mu(E)}\)。第一式的右端乘 \(\mu(E)\)，第二式的右端增加 \(-\log\mu(E)\)。限制事件只依 \(Y\) 保证局部 Gibbs 核原样有效。

当只有比值界 \(\log Z(n)\le \log d+O(1)\)，且 \(d>1\) 时，这条估计本身不能直接排除多个接近首值的本征向量。可在 \(na\sim C\log R\) 下接[热熵判据](../thermal-entropy/ENTROPY.md)。若 \(d=1\) 且 \(e\) 足够小，直接接[固定盒增长](README.md)。所有分支仍缺少实际弱耦合路径上的相应局部小量。
