# 两探针均值的最优一致相对方差

继续用 [EVEN](EVEN.md) 的 \(X,Y,D,\alpha\)。记 \(p=\sum_i\lambda_i^2\)，
\(\alpha\ge1/2\)。对每个整数 \(k\ge1\) 都有
\[
 \mathbb E D^{2k}
   \le \frac{(2k)!\,(\alpha)_k}{k!(2\alpha)^k}(\mathbb E D^2)^k .      \tag{49}
\]
常数不能统一改小。特别是
\[
 \frac{\operatorname{Var}(D^2)}{(\mathbb E D^2)^2}
       \le 2+3/\alpha
       =\begin{cases}5 &\text{复高斯},\\8 &\text{实高斯}.\end{cases}    \tag{50}
\]
这是任意正迹类的全域界，包含谱比 \(K\) 接近一的区间。
它同时改进 [PROBE (5a)](PROBE.md) 中的总体相对方差上端。

## 1　负二项分布的尾

把 \(W=(X+Y)/(2\alpha)\)，\(L(t)=\mathbb E e^{-tW}\)，
\(x_i=\lambda_i/(1+t\lambda_i/(2\alpha))\)，\(\pi_i=x_i/\sum x_j\)。
令
\[
       \mu_n(dt)=\frac{t^{n-1}(-1)^n L^{(n)}(t)}{(n-1)!}\,dt .
\]
这是先抽 \(W\) 再抽形状 \(n\)、率 \(W\) 的 Gamma 变量的律。
对每个 \(t\) 取 \(J\mid W\sim\operatorname{Poi}(tW)\)，则
\[
        \mu_n[0,t]=\Pr(J\ge n),\qquad
        \mu_{2k}[0,t]\le(\mu_2[0,t])^k.                             \tag{51}
\]
确实 \(J\) 是各根独立给出的负二项计数之和。
每项的质量相邻比为常数乘 \((j+2\alpha)/(j+1)\)，关于 \(j\) 非增。
无内部零点的非负对数凹列卷积后仍对数凹。
证明只需把序列放在两边无限的 Toeplitz 矩阵上，二阶子式都非负，
再对乘积用二阶 Cauchy–Binet。无穷和按截断极限取之。
将总质量列同 \(\mathbf1_{j\le0}\) 卷积，可知尾概率也是对数凹列。
尾在 0 为一，故有 (51)。可数根先取有限和，随后无界增加，\(W\) 的极限有限。

## 2　升高阶数的倾斜

令
\[
 B_j(t)=\frac{(-1)^j L^{(j)}(t)}{L(t)(\sum_i x_i)^j}.
\]
它是独立的 Gamma\((2\alpha,2\alpha)\) 变量按 \(\pi_i\)
作加权和后的第 \(j\) 阶矩。故 \(B_{2k}\ge B_2^k\)。
特别地 \(B_2=1+\sum\pi_i^2/(2\alpha)\)。由同一 Laplace 展开，
\[
 \mathbb E D^{2k}
 =\frac{(2k)!}{(2\alpha)^{2k}}
  \int \frac{[z^k]\prod_i(1-z\pi_i^2)^{-\alpha}}{B_{2k}(t)}\,\mu_{2k}(dt).
\]
分子的系数是独立 Gamma\((\alpha,1)\) 按 \(\pi_i^2\) 加权后的第 \(k\) 阶矩除以 \(k!\)。
按归一化的权用 Jensen 得其至多 \((\alpha)_k(\sum\pi_i^2)^k/k!\)。
定义 \(q(t)=(\sum\pi_i^2)/B_2(t)\)，它随 \(t\) 非增，见 (4) 的同一前缀比较。
于是由 (51) 取 \(k\) 个独立的 \(T_j\sim\mu_2\)，有
\[
   \int q(t)^k\mu_{2k}(dt)\le \mathbb E q(\max_jT_j)^k
       \le \mathbb E\prod_j q(T_j)=(2\alpha\mathbb E D^2)^k .
\]
合并即 (49)。

## 3　锐例及概率预算

取 \(\lambda_1=\epsilon\)，余量均分给 \(\lceil\epsilon^{-4}\rceil\) 个根。
则 \(D/\epsilon\) 依分布趋于 \((G-G')/(2\alpha)\)，其中两者是独立
Gamma\((\alpha,1)\)。由 \(2k=2\) 的积分式有
\(\mathbb E D^2\le p/(2\alpha)\)。再以 (49) 的 \(k+1\) 保证一致可积。
极限偶矩由 \((1-z^2)^{-\alpha}\) 展开得到，各阶正好达到 (49) 的比值。

若以独立批的均值读 \(\mathbb E D^2\)，复高斯时
\(\lceil20/\eta^2\rceil\) 对即使相对误差超过 \(\eta\) 的概率至多 \(1/4\)。
重新独立作奇数 \(b\) 批取中位，错误概率至多 \((\sqrt3/2)^b\)，
来自 \(\operatorname{Bin}(b,1/4)\) 的指数矩。实高斯把 20 改为 32。
据此所得下置信限可以用于 (44) 或 (3)。这个预算只按高斯样本计，
仍以同一热臂准确可算为前提。
