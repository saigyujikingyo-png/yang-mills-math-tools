# DP · 有限精度把最远观测时间推到了哪里

[WP3](new_witness.md) 给出精确矩的极值对。本篇给出两种噪声模型下的分辨率边界。**PROVED-DRAFT**。这些是单源最坏情形的数学判据，不是 Wilson 特有下界。矩阵值矩、多个源、可查询向量以及可利用的误差相关性不在下界的模型内。

## 合同

真实首根归一的 $0\le T\le I$，同一中心化单位源的概率谱 $\mu$。写 $t$ 为传递乘子，$x=N(1-t)$，目标窗 $x\le g$，对照支撑 $x\ge g+d$，$g,d>0$ 固定。$Na\to\tau>0$。数据为 $j=0,\ldots,m$ 的 $\int t^j d\mu$，每项确定性绝对误差至多 $\epsilon$，零阶精确。只研究 $1\le m\le N,\ \epsilon\to0$。问与安全对照的读数区间相交时，另一谱可隐藏的最大低能质量是否趋零。等价地比较前 m 阶真矩差至多 $2\epsilon$ 的两律。上下界允许任意算法。

**结果。** 无额外尾控时，最坏隐藏量趋零当且仅当

$$
 \frac{m\,\min(m,\log(1/\epsilon))}{N}\longrightarrow\infty .
 \tag{D1}
$$

精确输入令对数为无穷。若 $\epsilon=N^{-p}$、$p>0$ 固定，须 $m\gg N/\log N$。有常数倍的 $N/\log N$ 还不足以将最坏残留压到任意小。若有固定物理时间的额外平滑，界限变成 D4。两种情形都可先固定检测精度参数，在原限序下验证，再提高检测精度。

## DP1 · 带误差的同矩对

对 $m\ge1$ 取
$k=\min(m,\lceil\sqrt{2m\log(2/\epsilon)}\rceil)$，精确输入取 $k=m$。以 $b=1-(g+d)/N,\theta=1-g/N$ 调 [WP3](new_witness.md) 的 k 阶同矩对。对 $j\le m$，令 $S_j$ 为 j 次独立对称正负一步的和。由 $t=\cos u$，

$$
 t^j=\mathbb E\cos(S_j u)=\mathbb E\,\mathcal T_{|S_j|}(t).
$$

删去 $|S_j|>k$ 留下 k 阶多项式，差至多 $2e^{-k^2/(2j)}$，因为 $(\cosh a)^j\le e^{ja^2/2}$，对两尾优化。$k=m$ 时差为零。两律所有观测之差故至多 $2\epsilon$。能隐藏的质量至少为
$$
 \frac{2}{1+\mathcal T_k(2\theta/b-1)} .
$$

若 D1 的比值沿某子列有上界，则 $k^2/N$ 也有上界，由 $\operatorname{arcosh}(1+u)\le\sqrt{2u}$ 得该下界一致为正。比值趋零时隐藏量可趋一。危险原子还可改为 $1-N^{-2}$，得到真正趋零的物理能量。两边都可由 WP3 的严格正、可逆、首根单的有限 Markov 链实现，源为同一个符号读数。

**不是靠质量逃到无限能量。** 取上述有界子列，$x_i=b(1+\cos(i\pi/k))/2$ 为乘子节点。设 $z=2\theta/b-1$。对 $i\ge1$，插值基的绝对比为
$$
 |l_i(\theta)/l_0(\theta)|=
 c_i\,\frac{z-1}{z-\cos(i\pi/k)}
 \le C\frac{k^2}{Ni^2},\quad c_i=2\ (i<k),\quad c_k=1 .
$$
比值由节点多项式 $(u^2-1)\mathcal U_{k-1}(u)$ 在内点及端点的导数给出，分母用 $1-\cos(i\pi/k)\ge2i^2/k^2$。首节点的归一质量至多一，所以对两律均可求和。再取子列 $k^2/N\to a_*$。若 $a_*=0$，除危险和首节点外总质量消失。若 $a_*>0$，任意固定前 J 个节点的 $N(1-x_i)$ 均有界，余项 $O(1/J)$。对数能量 $-N\log t$ 在这些固定节点同样有界，零乘子可能有的质量趋零。故可提取紧的物理谱极限，固定时钟的相关矩也收敛。只论单源，未实现共同连续 Wilson 场。

## DP2 · 上界只读稀疏时刻

若 D1 成立，固定 $A>0$。取 $k=\lceil A N/m\rceil,\ r=\lfloor m/k\rfloor$，大 N 下 $m/k\to\infty$。使用 $0,r,\dots,kr$ 时刻。置 $B=b^r,\ \Theta=\theta^r$，
$$
 q(t)=\frac{1+\mathcal T_k(2t^r/B-1)}
 {1+\mathcal T_k(2\Theta/B-1)} .
$$
全段非负，危险窗至少 1，安全段至多 $D=2/(1+\mathcal T_k(2\Theta/B-1))$。每个观测误差按展开系数绝对和付费。根在 $[0,B]$ 意味着 $\mathcal T_k(2y/B-1)$ 系数交替，加常数后有
$$
 \|q\|_{\rm coeff,1}\le
 \frac{1+\mathcal T_k(1+2/B)}{1+\mathcal T_k(2\Theta/B-1)} .
$$
因此与安全谱兼容的低窗质量至多 $D+2\epsilon\|q\|_{\rm coeff,1}$。$B\ge e^{-2(g+d)}$ 对大 N 成立，故系数代价不超过 $e^{O(k)}$。D1 保证 $k=o(\log(1/\epsilon))$。由 $\Theta/B\ge1+rd/N$ 和 $r\ge m/(2k)$ 得 $k\operatorname{arcosh}(2\Theta/B-1)\ge c_d\sqrt A$，所以最后令 $A\to\infty$ 即可。固定 A 时 $k^2 r/N\le A+1$，从 $1/B-1=O(r/N)$ 看出 $q(1)$ 一致有界，故真实安全谱若有趋零缓冲窗污染，也能按 W6 顺序处理。

这也给出了操作决策。试图用逐项绝对误差为多项式量级的**单场标量**矩，在 $O(\log N)$ 时间深度验全低能带，会被 DP1 击穿。可改读稀疏的较长时间矩，或取得 WP2 的联合算子矩和源向量。

## DP3 · 首根误差可以单独付

若只知道归一根比 $s=\lambda_0/\widehat\lambda\in[1-\delta,1+\delta]$，所有矩对应的乘子都是同一个 $st$。在以 $\widehat\lambda$ 归一的读数中，把 $b,\theta$ 分别替换为 $(1+\delta)b,(1-\delta)\theta$。只要后者仍严格更大，DP2 的多项式对两谱仍逐点有效。若 $\delta\le d/(4N)$，间隔至少 $d/(2N)$。这样没有把同一个首根不确定度伪装成每个观测时刻独立的误差。其余统计或积分误差需另付。若区间重叠，两个单原子可用不同允许比例实现完全一样的观测，未知根仍是障碍。此处说的是只有比例区间的输入合同。原始未归一矩怎样获得该区间仍需 AS 或 T2 等证明。

## DP4 · 已经支付固定物理时间平滑时的上界

另假设 $m\to\infty,\ m/N\to0$，并有 $\int e^{\sigma x}d\mu\le M$，$\sigma>0$、$M$ 固定。如源换成 $T^{\lceil\sigma N/2\rceil}f$，则未归一新谱有此界，因 $t^{\sigma N}\le e^{-\sigma x}$。归一时须有平滑后范数正下界。该制备本身要付 $O(N)$ 步；若手上已有平滑源，以下是**额外**观测深度。固定正时间半群在物理谱上无核，作用到稠密线性张成后的像仍稠密，仍须核对场和中心化。

在该类上，充分条件改为
$$
 \frac{\log(1/\epsilon)}{\log(N/m)}\longrightarrow\infty .
 \tag{D4}
$$
固定正偶数 $k$，令 $r=\lfloor m/k\rfloor$，$y=N(1-t^r)/r$。有 $0\le y\le x$，在固定有界 x 上一致趋于 x。令 $a_0=g+d/2$，$L=\max(2a_0, 6k/\sigma)$。对大 N，$x\ge g+d$ 蕴含 $y\ge a_0$，由单调性只须检查端点。取
$$
 Q(y)=\frac{1+\mathcal T_k((L+a_0-2y)/(L-a_0))}
 {1+\mathcal T_k((L+a_0-2g)/(L-a_0))}.
$$
因 k 偶数，全实轴非负，危险窗至少 1，安全的 $a_0\le y\le L$ 上至多为分母倒数的两倍，即 $O(e^{-c\sqrt k})$。对 $y>L$ 用 $|\mathcal T_k(u)|\le(2|u|)^k$（$|u|\ge1$），得 $Q(y)\le(8y/L)^k$，且
$\sup_{y\ge L}e^{-\sigma y}(8y/L)^k\le8^k e^{-6k}$。尾积分由 M 支付。固定 k 展开为 $t^r$ 的幂，系数和 $O_k((N/m)^k)$。D4 恰好使每个固定 k 的误差先消失，再令 k 大。这里不把同一个随 N 增长的 k 与物理限序互换。

## DP5 · 紧支物理能量仍能给出反例

若 D4 的比值在一子列上有界，取固定 k 使 $k+1$ 严格超过该上界。在固定能量区间 $[g+d,g+d+1]$ 取 k 阶极值插值节点，外置 $x=0$（若顶根须单，改为 $x=1/N$）。用 WP3 的正负权分拆，得到前 k 阶 x 矩相同的两律，危险原子有固定正下界。两边所有能量均不超过 $L_0=g+d+1$。对 $j\le m$，$(1-x/N)^j$ 在零处的 k 阶 Taylor 余量至多 $(m L_0/N)^{k+1}/(k+1)!$，低次时余量为零。因此观测差不超过 $2\epsilon$，而低能质量隔开。此必要性针对允许这些紧支对照的统一指数矩类，例如 $M\ge e^{\sigma L_0}$，不主张对空类或额外限定的更小类成立。

以 $\epsilon=N^{-p}$ 为例，$m=N/(\log N)^2$ 对未平滑类失败，对上述已平滑类足够。$m=N^\alpha$、固定 $0<\alpha<1$ 在后一类上仍不够。全程保留真实时间和预制成本。

复验见 [depth.py](depth.py)。来源是 [Sachdeva–Vishnoi 定理 3.1–3.3](https://sachdevasushant.github.io/pubs/fast-algos-via-approx-theory.pdf#page=24) 的随机游走截断、[Wu–Yang 第 2–3 节](https://arxiv.org/pdf/1504.01227) 的同矩构造、[Berrut–Trefethen](https://depts.washington.edu/ph506/BarycentricLagrange.pdf#page=6) 的极值插值，以及 [Lubinsky 第 6 节](https://arxiv.org/pdf/math/0701099) 的加权区间思路。本篇两个时间深度判据均在此直接推导。
