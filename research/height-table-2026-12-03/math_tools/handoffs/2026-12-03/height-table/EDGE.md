# 同一截止高度的最坏损失有精确首项

沿用[实际高度](HEIGHT.md)的标准标量比较表，$\alpha\ge 2$ 整数。由[上游变号比较](../corner-team/seed26-proof.md)和[合流极限](../diagonal-table/PHYSICAL.md)，k 个不同高度不超过 L 的最坏损失下确界为
\[
 \eta_k=\min_{\deg p<k}
 \frac{\int(1-e^{-\tau x})|p(x)|^2 w(x)\,dx}
      {\int|p(x)|^2 w(x)\,dx},\quad
 w=x^a e^{-x},\quad a=\alpha-1,\quad\tau=h/(2L).
\]
这里取非零多项式，积分在正半轴。标准表能取逼近此值的互异高度，真正物理壳可能更好。记 $\xi$ 为 $L_k^{(a)}$ 的首个零点。以下给出上下同首项的夹逼，h、L 和导数阶固定。

## 1　一个有理乘子保留首项

由 $x/(x+c)\le1-e^{-\tau x}\le\tau x$，$c=1/\tau$。令 y 为权 $w/(x+c)$ 的 k 次正交多项式首根。则
\[
                    \frac y{c+y}\le\eta_k\le\tau\xi .                \tag{6}
\]
因为在新权下，左边的商恰为均能量除以均能量加 c。乘 x 的压缩最小值等于首根。证明可把首根对应的正交多项式除以其一次因子，得到本征向量，k 个不同根穷尽全部方向。

新权的正交多项式可取
\[
 Q_k=L_k^{(a)}-rL_{k-1}^{(a)},\qquad
 r=\frac{\int L_k^{(a)}w/(x+c)}{\int L_{k-1}^{(a)}w/(x+c)}.
\]
对次数小于 k 的表先除以 $x+c$，只须消掉常数余项。Rodrigues 分部积分给分子 $\int x^{k+a}e^{-x}/(x+c)^{k+1}$，分母同式降一阶。所以对密度正比 $x^{a-1}(x/(x+c))^k e^{-x}$ 的 X 有 $r=E[X/(X+c)]\in(0,1)$。写 $e=1-r$。积分 $(x\cdot\mathrm{density})'$ 给 $EX=a+ke$，Jensen 得
\[
 e\ge\frac c{a+c+ke},\qquad
 e\ge e_*=\frac{2c}{a+c+\sqrt{(a+c)^2+4kc}} .                       \tag{7}
\]

## 2　只需原来的首根

由 $xL_k'=k L_k-(k+a)L_{k-1}$，Q 的首根 y 在 $(0,\xi)$，且
\[
 d=(k+a)/r-k=\sum_i\frac{y}{\xi_i-y},\quad
 d\ge d_*=(a+ke_*)/(1-e_*).
\]
其余根用 Laguerre 方程 $xL_k''+(\alpha-x)L_k'+kL_k=0$ 在首根代入，
$\sum_{i>1} \xi/(\xi_i-\xi)=(\alpha-\xi)/2$。故置
\[
 t=d_*-(\alpha-\xi)/2>0,\qquad y\ge \xi\frac t{1+t}.                 \tag{8}
\]
这里 $d_*>a\ge\alpha/2$。这给可计算下端，无须积高阶条件数极差的矩阵。固定 c 时 $t$ 至少为常数乘 $\sqrt k$，而 $k\xi\to j_{a,1}^2/4$。由 (6)–(8) 直接推出
\[
                  \boxed{\lim k\eta_k=\frac{h}{8L}j_{\alpha-1,1}^2.} \tag{9}
\]
$j_{a,1}$ 为第一正 Bessel 零点。$\alpha=2,h=L$ 时首项系数约 1.83525。公式 (9) 是对最坏合流标准表的结论。单一无质量四维标量固定三阶 x 导数用 $\alpha=8$，即使五阶逆能矩有限也有相同的退化阶数。

[复算](edge.py)用有理数二分夹住首根和式 (7)，另以合流 Gram 直接比对，保留两种分母。首根二分按正交多项式 Jacobi 矩阵正定性，零点以外不使用浮点特征值。外部公式可核 [NIST Rodrigues 及展开](https://dlmf.nist.gov/18.5)、[微分方程](https://dlmf.nist.gov/18.8) 和 [Mehler–Heine 极限](https://dlmf.nist.gov/18.11.E6)。最后一个极限亦由展开项逐个收敛和紧集上的阶乘控制给出，极限函数在零点前为正且穿过首个简单零点。
