# 第 29 轮　固定短时、任意空间分离时，辨识精度的幂次

2026 年 12 月 3 日。接[上轮精度稿](../unfolded-cone/PRECISION.md)。采用相同的无隙四维标量读数 \(C_0(r)=r^{-8}\)，长度用 T 作单位。令 \(\mathcal K_a\) 为真空扣净、正质量谱底至少为 \(a>0\) 的四维旋转标量二点函数类，采用下式归一
\[
 C(r)=\int G_s(r)\,d\rho(s),\qquad
 G_s(r)=\int_{\sqrt{s}}^\infty e^{-rE}\sqrt{E^2-s}\,dE,
 \qquad \operatorname{supp}\rho\subset[a^2,\infty).
\]
谱测度正且多项式增长，\(s\) 为真实的 Lorentz 质量平方。若固定时间分离 b、空间位移不受限，则 \(r=\sqrt{b^2+|X|^2}\) 可遍历 \([b,\infty)\)。对 \(0<b\le 6.3/a\)，有
\[
 \boxed{\quad
 7.67\,10^{-9} a^8 <
 \inf_{C\in\mathcal K_a}\ \sup_{r\ge b}|C(r)-C_0(r)|
 < 6.43\,10^{-7} a^8 .\quad}                                      \tag{1}
\]
即便要求 \(s>14a^2\) 的谱与原场完全相同，两端仍成立。上端对所有 \(r>0\) 同时成立，故 b 趋零也不影响常数。下端只读两个距离。另在第 3 节给出**同一对场**同时通过上一轮的短带精度和全空间近似，所需共同谱尾从更高质量开始。

## 1　两个距离的正壳检验

在单壳作 \(u=r(E-\sqrt s)\) 代换，有
\[
 e^{ar}r^{3/2}G_s(r)=e^{-(\sqrt s-a)r}
 \int_0^\infty e^{-u}\sqrt{u(2\sqrt s+u/r)}\,du.
\]
右边非增，正叠加保持此性。取 \(r_1=6.3/a,\ r_2=8.4/a\)，所有候选满足
\[
 C(r_2)\le (3/4)^{3/2}e^{-2.1} C(r_1)<q C(r_1),\qquad q=0.07954
\]
（零场只需弱号）。若两点各距参考读数至多 \(\epsilon\)，则
\[
 \epsilon \ge a^8 \frac{8.4^{-8}-q\,6.3^{-8}}{1+q}
 > 7.67\,10^{-9} a^8 .
\]
可直接用带误差区间检验第二点的下端是否大于 q 乘第一点的上端。对 \(a=0.1\)，距离 63、84 即可，允许两点各自相对 \(C_0\) 有 11% 偏差，因为 \((3/4)^8(1-.11)>q(1+.11)\)。若两组待比数据各自带绝对噪声，作两球不相交判断时要计两份误差。固定物理时间只须把空间位移选成 \(\sqrt{r_i^2-b^2}\)。须按真实半径旋转同一标量源，未把任意分量当成标量。

## 2　直接替换八个真实质量壳

单壳另有热核表示
\[
 G_s(r)=\tfrac14\int_0^\infty t^{-2}e^{-st-r^2/(4t)}\,dt,\qquad
 d\rho_0(s)=s^2ds/768 .
\]
第一式由 [DLMF 10.32.8](https://dlmf.nist.gov/10.32#E8) 与 [10.32.10](https://dlmf.nist.gov/10.32#E10) 在阶数一时比较，\(s=0\) 取极限。第二式代入用 \(\int s^2e^{-st}ds=2/t^3\) 积出 \(r^{-8}\)。令 \(B=14a^2\)，记 \(I f=\int_0^1 x^2 f(x)dx\)，Q 为 I 的八点 Gauss 求积，将原谱在 \([0,B]\) 换成
\[
 \tfrac{B^3}{768}\sum_{i=1}^8 w_i\delta_{Bx_i},\qquad Q f=\sum_i w_i f(x_i).
\]
节点由 \(P(x)=\sum_{i=0}^8(-1)^i{8\choose i}{10+i\choose8}x^i\) 给出，复算逐一核对前八个正交矩。矩阵
\[
 \left(\frac1{i+j+4}-\frac1{14(i+j+3)}\right)_{0\le i,j<8}
\]
正定，按 Q 对 \((x-1/14)p(x)^2\) 的精确性逐个取 Lagrange 基即得所有 \(x_i>1/14\)。新谱底严格大于 a。正权、节点内部性和十五次精确度见 [DLMF §3.5(v)](https://dlmf.nist.gov/3.5#v)。两场都是正谱广义自由场，可采用 [Dütsch 与 Rehren 原文第 2 页](https://arxiv.org/pdf/math-ph/0209035v1#page=2) 的正谱表示。

令 \(D=I-Q\)。对 \(e^{-ux}\) 作各节点双重 Hermite 插值，十六阶导数非负，故 \(D e^{-ux}\ge0\)。因此误差非负，随 r 非增，由单调收敛
\[
 \sup_{r>0}(C_0-C)(r)=\frac{B^4}{3072}\int_0^\infty
 u^{-2}D e^{-ux}\,du=\frac{B^4}{3072} D(x\log x).                     \tag{2}
\]
最后一式可先在被积函数中扣掉 \(e^{-u}+(1-x)ue^{-u}\)。D 消去该仿射函数，余项由凸性非负，逐个正测度积分得到 \(x\log x-x+1\)，在零点也有限。故无须分开两个发散的零距值。

有理上下界只需计算
\[
 S=-1/16+\sum_{k=1}^{256}Q[x(1-x)^k]/k,\qquad
 0\le D(x\log x)-S\le (13/14)^{257}/(3\cdot257).
\]
求积前按 P 取余，再对余式用 I。尾部由几何级数和 \(\sum w_i=1/3\) 控制。乘 \(14^4/3072\) 后在 \((6.41,6.43)10^{-7}\) 内。所有 \(s>14a^2\) 的谱原样保留。这里更换的是整个低质量连续段，八个正原子为替换后的段。

## 3　保留短带精度的另一对场

以下固定 \(a=.1,\ b=7/8\)，补强[精度稿第 2 节](../unfolded-cone/PRECISION.md)。取 \(n=138,\ t_0=341/250\)，以 \(d\gamma=x^5e^{-x}dx/120\) 的 n 点 Gauss 规则 H 定义
\[
 C_H(r)=r^{-2}t_0^{-6}H(e^{-z x}),\qquad z=r/t_0-1 .
\]
每项 \(r^{-2}e^{-mr}\) 由真实质量平方谱 \(m\,1_{s>m^2}ds/(\pi s\sqrt{s-m^2})\) 正叠加而成，见上轮积分推导。Hermite 余项给 \(C_H\le C_0\) 对所有 \(r>0\) 成立。**在真实 s 上**将 \(s>1024^2\) 的部分原样换成 \(\rho_0\) 对应部分，得 \(\widetilde C\)。两尾各自至多 \(e^{-512r}C_0(r/2)\)，因为尾上 \(E\ge1024\)。换尾代价在 \(r\ge b\) 小于 \(10^{-189}\)。沿用上轮右半平面 Schwarz 估计，\(c=5/128\)，故
\[
 \sup_{b\le r\le 137/64}|\widetilde C-C_0|
 \le 2b^{-2}c^{-6}(6213/27412)^{276}+10^{-189}<9\,10^{-170}.          \tag{3}
\]
下面将**同一对**的上端延长至任意空间分离。

取带零节点的 Radau 求积 R，其余节点为 \(x\,d\gamma\) 的 n 点 Gauss 节点。把 \(f(x)-f(0)\) 除以 x 后求积即可，精确到 \(2n\) 次，权重可用 Lagrange 基平方检验为正。零点权 \(w=1/{n+6\choose6}\)，由对 \(L_n^{(6)}\) 求积及 \(\int L_n^{(6)}d\gamma=1\) 得到，后式可由 \(L_n^{(6)}=\sum_{k=0}^n L_k^{(5)}\) 求出。H、R 的所有正节点 \(\lambda_j\) 分别为参数 5、6 的 Laguerre 根，复算用三对角递推验证均大于 \(t_0/10\)。故换尾后的谱底仍大于 .1。

当 \(z\ge0\) 时，零点单插值、正节点双插值的余项符号给 \(\int e^{-zx}d\gamma\le R(e^{-zx})\)。若 \(S_*\) 为 \(2n\) 个独立、速率分别为 \(\lambda_j\) 的指数变量之和，则
\[
 (R-H)(e^{-zx})=w\,\Pr(S_*\le z).                                  \tag{4}
\]
确实取 z 的 Laplace 变换，左端分母可取 \(p\prod_j(p+\lambda_j)\)。前 \(2n\) 个矩消去，故在正无穷为 \(O(p^{-2n-1})\)，分子为常数。零点留数 w 确定分子为 \(w\prod_j\lambda_j\)，正是右端变换。此证明无须先判断两套节点的交错顺序。

由 Laguerre 常数和一次项，\(\mu=\sum_j1/\lambda_j=n/6+n/7\)。每项 \(1/\lambda_j<10/t_0<\mu/5\)，故对 \(p\ge0\) 用 \(\log(1+p x)\) 的弦得
\[
 \Pr(S_*\le z)\le e^{pz}\prod_j(1+p/\lambda_j)^{-1}
 \le e^{pz}(1+p\mu/5)^{-5}.
\]
当 \(0<v=z/\mu<1\) 取 \(p=5(1/v-1)/\mu\) 得 \(v^5 e^{5(1-v)}\)，其余 \(v\ge1\) 用一。除以 \(v^2\) 后全域至多 \(e^2(3/5)^3\)，峰值在 \(v=3/5\)。故在 \(r\ge t_0\) 用 \(r=t_0(1+z)\ge t_0 z\) 及 (4)，再合并 (3) 得
\[
 \sup_{r\ge b}|\widetilde C-C_0|\le
 \frac{e^2(3/5)^3}{{n+6\choose6}\mu^2 t_0^8}+10^{-189}
 <6.56\,10^{-15}.                                                   \tag{5}
\]
零参数 z 直接由求积精确性处理。此对照在短带保住原精度，(1) 的下端则保证一旦空间分离放开，两者最坏偏差必超过 \(7.67\,10^{-17}\)。

## 4　核查与交接

- **可接入的步骤。** 对具有上述壳表示的同一参考标量，用两点有误差的反向行即可否证门槛。一般相的标量、反射几何和谱支撑须独立证明。对任意无隙场若不给低能权下端，不能照搬 (1) 的常数，加入任意小正倍数的无隙成分就是反查。这里未控制导数张量的全分量、全局域词、原 Wilson 作用、有限体积或指定相连续性。
- **外部覆盖。** 2026 年 12 月 3 日运行项目 feeds，11 组 GitHub、INSPIRE、arXiv 上次成功记录均在 48 小时内，输出 SHA-256 为 2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd，与[第 28 轮](seed28-sources.md)一致。[Laguerre 展开](https://dlmf.nist.gov/18.5#E12)及[三项递推](https://dlmf.nist.gov/18.9.T1)只用于第 3 节多项式。式 (1) 至 (5) 的比较及数值费用由本稿推导。
- 再读 [OpenAI 二维 O(4) 手稿第 12–50 行](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/build/sections/finite-volume.tex#L12-L50) 的全迹归一与换轴、[Anthropic 形式化不等式第 39–66 行](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/proof/QL/Analysis/Measure/Inequalities.lean#L39-L66) 的可积性前提和 [DeepMind 结果说明第 22–30 行](https://github.com/google-deepmind/alphaproof-nexus-results/blob/0647711a71183c1ea492ad60860776617ce1ea88/README.md#L22-L30) 的尝试全集范围。延续上轮核查，分别检查标量换轴、(2) 分项积分和两种构造的覆盖范围。未发现可直接转成 Wilson 正余量的新方法，未重跑外部形式化工程。

从项目根运行[标准库复算](seed29-sources.py)，不写文件。成败判断只用整数和分数，打印小数供阅读。脚本复算正定性、正交矩、对数尾、两点常数、两组共 276 个顺序主子式与各误差上端。解析表示、余项符号和概率恒等式依赖上文证明。

    python3 -B math_tools/handoffs/2026-12-03/corner-team/seed29-sources.py
