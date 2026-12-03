# 时间表越来越长时，导数也在增长会怎样

## 实际高度与三个时刻

沿用[物理表](../diagonal-table/PHYSICAL.md)的同一平面中心、零角、分离配对、共同导数阶 \(\ell\ge1\)。高度不同的 k 行在 \((0,L]\)，所有原场交叉项保留。先做每个有限布局的指定提取。各壳乘 \((E^2-M^2)_+^{\ell-1/2}\)，相对 \(E^{\alpha-1},\ \alpha=2\ell\) 为非减倾斜，故向前比的上端可用标准表。对每个共同质量壳的正矩阵密度取平方根后逐分量用标量不等式，避免逐项除以带符号交叉。

真实指定高度的标准 Gram 为 \(C_{ij}(t)=\Gamma(\alpha)/(r_i+r_j+t)^\alpha\)。最优界是 \(q C(0)-C(h)\succeq0\) 的最小 q。\(D=-C'\)，直接验 \(RD+DR=\alpha C,\ R_{ii}=r_i+t/2\)。故 \({\rm tr}(D^{-1}C)=(2\sum r_i+kt)/\alpha\)。积分得上端 \((2\sum r_i/(2\sum r_i+kh))^{\alpha/k}\)。[单调移动](../corner-team/seed26-proof.md)使最坏表为 L 的合流极限，标准矩阵是 \(\Gamma(\alpha+i+j)/(2L+t)^{\alpha+i+j}\)，\(0\le i,j<k\)。这是一族不同高度的上确界，不能把同高度重复三次当成三维表。

[复算](height.py)以有理正定二分保留全交叉。\(k=3,\ell=1,h=L\) 最坏时间损失在 \((0.323847,0.323849)\)。给具体高度可以直接重算。上述两个比较及其传递条件沿用主稿，下文另给变阶结论。

## 增长导数的临界尺度

固定 \(u=h/(2L)>0\)。令 \(q_{k,\alpha}(u)\) 为最坏合流标准表的向前比。若 \(\alpha_k/\sqrt k\to c\in[0,\infty]\)，则
\[
                 \boxed{\lim q_{k,\alpha_k}(u)=e^{-u c^2/4}.}              \tag{8}
\]
右端在 \(c=\infty\) 取零。这是对**标准表的极限**。原物理壳混合沿逐行极限只继承向前比上端。只需 \(\ell\sim\sqrt k\)，\(h=L\)，标准损失就趋于 \(1-e^{-1/2}\)。这不要求正的物理谱底。

**最小均能。** 按 \(x=2LE\) 缩放，标准空间是次数小于 k 的实多项式，权 \(x^{\alpha-1}e^{-x}dx\)。令 \(\xi_{k,\alpha}\) 为乘 x 的最小压缩特征值。归一多项式 p 的均能 y 满足
\[
  \alpha=y-2\Re\int x\bar p p'\,d\mu_\alpha,\qquad
  \int x|p'|^2d\mu_\alpha\le k-1,\qquad
  y\ge(\sqrt{k-1+\alpha}-\sqrt{k-1})^2 .
\]
第一式分部积分，第二式由 Laguerre 算子 \(-x p''-(\alpha-x)p'\) 在多项式上的对称性和次数对应的对角元得出。对照 [NIST 18.8](https://dlmf.nist.gov/18.8) 和 [18.9](https://dlmf.nist.gov/18.9)。当 c 有限，上界也趋 \(c^2/4\)。在正交 Laguerre 基上，取相邻项交叉为负的符号约定，乘 x 的二次型为
\[
 \sum_{j=0}^{k-1}|\sqrt{j+\alpha}\,v_j-\sqrt{j+1}\,v_{j+1}|^2,\qquad v_k=0 .
\]
取 \(m=\lceil k^{3/4}\rceil<k-1\)（充分大的 k），只在最后 m 个坐标放单位归一的正弦半波 \(v_{k-m+i-1}\propto\sin(\pi i/(m+1))\)，两端外为零。二次型的平方根至多
\[
 \max_{k-m\le j<k}|\sqrt{j+\alpha}-\sqrt{j+1}|+
 \sqrt k\,\pi/(m+1)\ \to c/2 .
\]
下端与之合并，\(\xi\to c^2/4\)。\(c=\infty\) 时只需均能下端。对最小均能方向用 Jensen 给 \(q\ge e^{-u\xi}\)。

**从均能到整段的谱权。** 单有均能下界不能上控向前比。对 \(1\le b<\alpha\) 整数，逐次降低权指数，同一 p 和同一个 k 给
\[
  \frac{\int_{x\le d}|p|^2d\mu_\alpha}{\int|p|^2d\mu_\alpha}
   \le d^b\prod_{i=1}^b\xi_{k,\alpha-i}^{-1},\qquad
 q\le e^{-ud}+(1-e^{-ud})\min(1,d^b\prod_{i=1}^b\xi_{k,\alpha-i}^{-1}).       \tag{9}
\]
每次只用了 \(\int|p|^2d\mu_{\gamma+1}\ge\xi_{k,\gamma}\int|p|^2d\mu_\gamma\)。当 \(0<c\le\infty\)，取 \(b=\lfloor k^{1/4}\rfloor\) 及 \(0<d<c^2/4\)。上面显式平方根下端在全部 b 步一致严格大于 d 并有固定余量。于是右侧尾权趋零，让 d 上趋阈值即可。\(c=0\) 用 Jensen 和 \(q\le1\) 封口。固定小阶只得到趋一，细项可另参工具侧 `height-table/EDGE.md`。

## 直接无隙反例与使用边界

四维无质量标量点源取 \(\partial_x^{\ell_k}\)，每一行先作正时间缓冲和分离点场极限。动量角积分给能量密度常数乘 \(E^{2\ell_k+1}\)，常数逐行相消。故标准表取 \(\alpha_k=2\ell_k+2\) 正好等于真实模型的 Gram 比。取 \(\ell_k=\lceil\sqrt k\rceil,\ h=L\)，就得到上面的 \(1-e^{-1/2}\) 损失。每个 k 的合流表都由实际 k 个不同正高度按误差小于 \(1/k\) 逼近。这一序列的每一项都有正能直抵零，仍有共同正的最坏损失下极限。

因此扩表时若通过加导数挽救收缩，必须另证同一固定源在新范数内保有足够的低能谱权。若只想校验数值实现，式 (9) 是不需外推的有限 k 上界，可按实际高度保留较优的广义根。这里未使用新 Wilson 样本。
