# 一层电表示的局部平均与原时间传播的有限秩截断

2026 年 12 月 3 日。普通周期四维 SU(2) Wilson，半迹，格边长至少四。下列是分析推导，标量核验不覆盖完整证明。保留规范投影。结论只控制截断误差。**没有证明所保留矩阵的低能权消失。**

## 1. 用哪个量截断

设空间体积 V，时间 N 层。用归一化的电卷积，\(j(b)=\int e^{-b(1-P)}dU=2e^{-b}I_1(b)/b\)，\(P=\frac12\operatorname{Tr}U\)。每个电面的权除以 j，原物理期望不变。转移写为
\[
 T=M C\Pi_{\rm G}M,\qquad
 C=\bigotimes_e C_e,\qquad C_e|_\ell=r_\ell(\beta)I,\quad
 r_\ell(b)=I_{\ell+1}(b)/I_1(b).
\]
M 乘空间磁权的正平方根，\(\Pi_{\rm G}\) 是各点规范平均，e 跑过正向空间边，\(\ell=0,1,\ldots\) 是二倍自旋。电表示的各标签投影互相交换且与规范平均交换，通常不与 M 交换。定义
\[
 U_\ell=\beta\partial_\beta\log r_\ell(\beta),\quad
 T[A]=MC\Pi_{\rm G}{\bf1}_A M,\qquad c=3/4.
\]
对同向的任意 m 条不同边，A 取其 U 平均至少 \(x>c\)，或至多 \(0<x<c\)。设最短边长至少 \(\beta^{1/20}\)，β 充分大。则
\[
 \boxed{\quad \frac{\|T[A]\|_N}{\|T\|_N}\le
 \exp\{-m[I(x)-O(\epsilon_\beta)]\},\qquad
 I(x)=\tfrac12(x-c-c\log(x/c)),\quad
 \epsilon_\beta=\beta^{-1/40}\log\beta .\quad}                       \tag{1}
\]
下标 N 指 Schatten 范数。误差对 x 在正紧区间内一致，不乘整个截面体积。固定空间格令时间长度趋于无穷，也得到算子范数版。大偏差上端不是精确速率的断言。

## 2. 真实电卷积的两侧比较

沿用工具侧 arm-plaquette 的 DEFECT 第 3 节对相邻阶的比较，补另一侧及负参数。点表示对数变量导数。对任何 b>0 有
\[
 U_\ell\ge0,\qquad -2U_\ell\le\dot U_\ell\le0,\qquad
 \log\frac{r_\ell(be^s)}{r_\ell(b)}\ge w(s)U_\ell(b),\quad
 w(s)=\tfrac12(1-e^{-2s}).                                          \tag{2}
\]
由 [Bessel 递推](https://dlmf.nist.gov/10.29) 和[正级数](https://dlmf.nist.gov/10.25)，取相邻阶 \(r=I_{n+1}/I_n,\ p=2n+1,\ n\ge1,\ d=br'/r\)。r 是球面倾斜的坐标均值，导数为正方差。\(r/b\) 是对随 b 增加而向大 j 倾斜的正级数取 \(1/[2(j+n+1)]\) 的平均，故 \(0<d<1\)。有
\[
 r'=1-r^2-pr/b,\quad p+d=b(1/r-r),\quad
 B=\sqrt{(p+d)^2+4b^2},\quad \dot d=p+d-Bd.
\]
函数 \(B-3-p/d\) 在零的右极限为 −2，若首次达到零，则 \(\dot d=-2d\)，此时该函数对数导数（即对 \(\log b\) 求导）为
\(((p+d)\dot d+4b^2)/B+p\dot d/d^2<B-2p/d=3-p/d<0\)，矛盾。把 d 从 1 至 ℓ 求和即下端。

另令 \(a_\nu=b I'_\nu/I_\nu\)，其对数变量导数是级数幂次的方差，且等于 \(b^2+\nu^2-a_\nu^2\)。故
\[
 \dot U_\ell=\ell(\ell+2)-(a_{\ell+1}+a_1)U_\ell .
\]
括号至少 \(\ell+2\) 且递增。对 \(\log b\) 从负无穷解此标量方程，初值有界而消失，解是过去平衡值 \(\ell(\ell+2)/(a_{\ell+1}+a_1)\) 的概率加权平均，至少为当前平衡值。因此 \(\dot U_\ell\le0\)。积分下端时 s<0 须同时反向积分和反向比较，得 (2)。另有 \(U_\ell=\ell+b(I_{\ell+2}/I_{\ell+1}-I_2/I_1)\ge\ell-b\)。

## 3. 同向面按轴复制

在每个时间步将选定 m 条边的电面耦合换为 \(\beta e^s\)，同时改 j，得 \(T_{S,s}\)。在事件 A 上，s 与 x−c 同号，(2) 逐标签给出
\(0\le T[A]\le e^{-mxw(s)}T_{S,s}\)。
这里用正算子序和有序特征值，不能将非对易的幂逐项比较。

记 \(Z_{\rm all,s}\) 为全格只改这一种面向的配分，\(Z_N=\operatorname{Tr}T^N\)，\(f(s)=(VN)^{-1}\log(Z_{\rm all,s}/Z_N)\)。则
\[
 \log\frac{\operatorname{Tr}T_{S,s}^N}{Z_N}\le mN f(s).             \tag{3}
\]
证明适用于同一面向的任意掩码。沿长度 L 的一个轴切片。若该轴在面内，修改只进各步的归一电卷积，分别仍是正算子。若轴垂直于面，修改是片上正乘子 \(B_j\)，绕迹写成各个 \(T_0^{1/2}B_jT_0^{1/2}\) 之积，\(T_0\) 为以该轴作时间的原转移。坐标换轴所需的归一化常数与掩码无关，取配分比时消掉。两种情形都用 Schatten Hölder 将对数配分比上控到每步各自铺满该轴所得比值对数的算术平均。继续沿另外三轴做，已铺满的方向保持平移不变。最后的全改比例恰为被改面比例。无须独立性或二幂周期。

## 4. 各向异性的压力上端

对有界 s，一致有
\[
 f(s)\le (3/4)s+O(\epsilon_\beta).                                 \tag{4}
\]
先不除 j。沿用[周期树盒比较](equilibrium_energy.md)式 (2)–(3)，取奇数 \(r\asymp\beta^{1/40}\)。分子仅保留完整自由盒作用。分母用原钉扎盒下端。边界弦数和行列式变化每盒为 \(O(r^3\log\beta)\)，周期末端遗漏比例 \(O(1/r)\)。分子改变某一面向后，自由盒二次型仍夹在原型的两个固定正倍数之间。回路填充给坏盒代价时只损失固定因子，好盒四元数展开余项也只乘固定因子。因此每格误差仍为 \(O(\log\beta/r+r^{12}\log^3\beta/\sqrt\beta)\)。这步只比较原作用与有界比例的作用，不把整个周期作微扰展开。

在自由盒树规范中，令 D 为单色弦至曲率的矩阵，Q 选一种面向。Hessian 行列式比为
\[
 \det[I+(e^s-1)B],\qquad B=(D^*D)^{-1/2}D^*QD(D^*D)^{-1/2}.
\]
\(0\le B\le I\)。由 \(\log(1+(e^s-1)t)\ge st\)，其对数至少 \(s\operatorname{Tr}B\)。D 的像与树无关，立方对称给出
\(\operatorname{Tr}B=[4(r-1)r^3-r^4+1]/6\)，除以 \(r^4\) 得 \(1/2+O(1/r)\)。三色高斯贡献上端为 \(-3s/4+O(1/r)\)。再加每格 \(\log[j(\beta)/j(\beta e^s)]=3s/2+O(1/\beta)\)，由 Haar 坐标密度在单位元附近的展开即得 (4)。结合 (2)–(4)，范数对数比至多 \(m[f(s)-xw(s)]\)，选 \(s=\frac12\log(x/c)\) 得 (1)。

## 5. 切去整层的异常标签

固定物理周期，\(a\to0,\ \beta\to\infty,\ \beta=O(1+\log(1/a))\)。取 \(b=\max\{\beta,\log(1/a)\}\)（物理单位固定），\(\Delta=\beta^{-1/100}\)，边长 \(L=\lceil b^{7/20}\rceil\)。在每个空间平移的 L 方盒中，对每个方向取始点在盒内的 \(L^3\) 条边。要求每一均值都在 \(c\pm\Delta\) 内。记联合事件为 A，\(K=T[A]\)。因 \(I(c\pm\Delta)\gtrsim\Delta^2\gg\epsilon_\beta\)，用交换标签的并界和范数三角不等式，
\[
 0\le K\le T,\qquad
 \frac{\|T-K\|_N}{\|T\|_N}\le 6V\exp(-c_0 b^{103/100})=:\varepsilon_a. \tag{5}
\]
\(c_0>0\) 对充分细格有效，未给出起效 β。右端小于任意固定 a 的正幂。这里写成 b 以免把 β 的上界误当下界。块有重叠并无妨碍。每条边有 \(U_\ell\le(c+\Delta)L^3\)，故 \(\ell\le\beta+(c+\Delta)L^3\)，K 为有限秩。K 的正性是二次型正性，群坐标的核可能变号。

[传播与低能窗](../math_tools/handoffs/2026-12-03/collective-cut/DYNAMICS.md)给出如何对所有空步用同一 K，保留原相极限。[总减弱预算](../math_tools/handoffs/2026-12-03/collective-cut/BUDGET.md)给出另一条只在单切口使用的改作用结果。两者不要求改过的积分拥有独立的连续理论。
