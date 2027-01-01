# DY · 真实场相邻加倍的正偏差

**研究草稿。** 使用 [SH](SHIFT.md) 的各向同性周期 SU(2) Wilson、$R=\lfloor(\beta\ell)^{1/3}\rfloor$、$\ell=\log(e\beta)$、$H_+=\beta^{1/12}\ell^{-1/6}$ 和空间周期下界 $2R$。令
$$
 A(j)=j^3\mathcal D(j)/V,\qquad
 A(2j)-A(j)=j^3[8\mathcal D(2j)-\mathcal D(j)]/V .
$$
任取偶数 $j_0\ge4$，$j_l=2^l j_0$，$J=j_N\le R/2$。得到
$$
 \boxed{\quad\sum_{l<N}[A(2j_l)-A(j_l)]_+
 \le C[(J/H_+)^4+J/R].\quad}\tag{DY1}
$$
故到 $J=O(H_+)$，包括**起点保持不变**的全部加倍链，正偏差总和一致有界。到 $J=o(H_+)$ 总和趋零。更短段 $2j\le cH_+^{2/3}$ 的每次加倍均有严格负增量。这里的 $c>0$ 足够小且未给数值。沿 $\beta\asymp\log n$，这些尺度的物理长度仍然趋零。

## DY1 · 空间开块的逼近误差

记
$$
 f(s)=\log\coth(s/2),\quad \omega(p)=2\operatorname{arsinh}\sqrt{\sum_i\sin^2(p_i/2)},\quad
 A_{\rm lat}(j)=\frac{6j^3}{\pi^3}\int_{[0,\pi]^3} f(j\omega(p))\,dp.
$$
由 (SH2) 可得
$$
 |A(j)-A_{\rm lat}(j)|\le C[(j/H_+)^4+j/R],\qquad 4\le j\le R/2.\tag{DY2}
$$
只需查空间网格误差。换 $x=jp$，每块网距 $h_i=\pi j/r_i$，$j\omega(x/j)\ge c|x|$。被积函数非负，逐轴非增，且受 $f(c|x|)$ 控制。全正 k 的网格和乘小格体积夹在 $\prod_i[h_i,\pi j]$ 上积分与全域积分之间，分别用左、右角。略去的三片坐标薄层各至多 $C h_i$，因为二维 $f(c|x|)$ 可积。恰有一个坐标为零时重数减半，其贡献用另两维的右角和控制为 $O(h_i)$。坐标轴和原点没有模。按块体积加权便得结论，未为原点奇性多付对数因子。

## DY2 · 全部 $j\ge4$ 的格点修正符号

有以下定量符号，右侧常数取保守值，
$$
 A_{\rm lat}(j)-A_{\rm lat}(2j)\ge 0.15\, j^{-2}.\tag{DY3}
$$
在第二个积分中换为 $p$ 在 $[0,2\pi]^3$ 取值、频率 $2\omega(p/2)$，系数与第一项相同。原立方体内 $\omega(p)\le2\omega(p/2)$，由半角和 $\operatorname{arsinh}$ 凹性得到。以下估计内部余量及外部尾项。

**内部。** 取 $r=|p|\le2$，$t=r/2\le1$。由 $\sin x/x$ 递减，
$$
 2\omega(p/2)-\omega(p)\ge4\operatorname{arsinh}(\sin(t/2))-2\operatorname{arsinh}t\ge r^3/100.
$$
最后一式令 $z=\sin(t/2)$，用 $2\operatorname{arsinh}z=\operatorname{arsinh}(2z\sqrt{1+z^2})$。因 $2z\ge t-t^3/24$ 且 $\sqrt{1+z^2}\ge1+0.47z^2$，
$2z\sqrt{1+z^2}-t\ge[0.47(23/24)^3/4-1/24]t^3$。在所用区间 $2z\sqrt{1+z^2}\le\sqrt{5/4}$，反双曲正弦导数至少 $2/3$。又 $2\omega(p/2)\le r$ 且 $-f'(s)=1/\sinh s\ge2e^{-s}$。在正八分球积分，内部余量至少
$$
 \frac{3}{50\pi^2 j^2}\int_0^8 u^5e^{-u}\,du>0.58/j^2.
$$

**外部。** 按某一 $p_i\ge\pi$ 的三个区域求和。$v=\sum_k\sin^2(p_k/4)$ 满足
$$
 3\ge v\ge\tfrac12+(p_i-\pi)/(2\pi)+\sum_{k\ne i}p_k^2/(4\pi^2).
$$
由 $4\operatorname{arsinh}\sqrt v$ 在 $[1/2,3]$ 上的弦线，$2\omega(p/2)\ge 2.63+v-1/2$（左端函数值大于 2.63，弦斜率大于 1）。$s\ge 4\cdot 2.63$ 时 $f(s)\le2.01e^{-s}$。法向积分给 $2\pi/j$，另两轴的高斯积至多 $\pi^3/j$。外部尾项至多
$$
 \frac{6j^3}{\pi^3}\,2.01 e^{-2.63j}\,3\frac{2\pi}j\frac{\pi^3}j\le 0.40/j^2,
$$
末步用 $j^3e^{-2.63j}$ 在 $j\ge4$ 下降。两项相减得到 (DY3)。

## DY3 · 二阶系数及逐档累积

还有更精确的格点展开
$$
 A_{\rm lat}(j)=\frac{\pi^2}{8}+\frac{\pi^4}{20j^2}+O(j^{-4}).\tag{DY4}
$$
写 $x=jp$，$r=|x|$，$u=x/r$。原点附近有
$$
 j\omega(x/j)=r-\frac{r^3}{24j^2}(1+\sum_i u_i^4)+O(r^5/j^4).
$$
在 $r\le c j$ 小固定 c 上作 f 的一阶 Taylor，$-f'=1/\sinh$，$f''=\cosh/\sinh^2$，余项由 $Cj^{-4}(r^4+r^6)e^{-c' r}$ 控制。外部用 $j\omega\ge c' r$ 付指数尾。首项同 CH5，修正项用球面均值 $\sum_i u_i^4\mapsto3/5$，得到
$$
 \frac{3}{\pi^2}\frac{1+3/5}{24}\int_0^\infty\frac{r^5}{\sinh r}\,dr
 =\frac{240}{5\pi^2}(1-2^{-6})\zeta(6)=\pi^4/20 .
$$
因此在真场上，对 $4\le j\le R/4$，
$$
 A(2j)-A(j)=-\frac{3\pi^4}{80j^2}
 +O(j^{-4}+(j/H_+)^4+j/R).
$$
要覆盖固定小 j，不需要假定此余项比首项小。直接使用 (DY2)–(DY3) 得
$$
 A(2j)-A(j)\le-0.15/j^2+C[(2j/H_+)^4+2j/R].
$$
对正部保留右边误差并作几何求和即得 (DY1)，当 $2j\le cH_+^{2/3}$ 时 $j^2$ 乘误差至多 $C'c^6+O(H_+^2/R)$，故得每档严格符号。上述推导只使用**同一空间体积、同一裸耦合**上的相邻周长。

## DY4 · 在长圆上实际留下什么

由 (DY2) 与正谱单调性，所有 $j\ge cH_+$ 有
$$
 \mathcal D(j)/V\le C_c H_+^{-3}= C_c\beta^{-1/4}\ell^{1/2}.
$$
若采用 [ETD50 P1](../etd50-collar-information-20270101/PREFIX.md) 的同一随机读数，则 $B=O_c(\beta^{-5/4}\ell^{1/2})$。对 $j\to\infty$ 且 $j=o(H_+)$，$A(j)\to\pi^2/8$。对 [ETD51 IR1](../etd51-cycle-distinguishability-20270101/LIMIT.md) 的谱尾可用新的 $O(V/H_+^3)$ 上端。可删尾下方仍须计算全部简并度。

对 $J/H_+\to\infty$，(DY1) 右侧会增长。尤其当 $j\asymp n$、$\beta\asymp\log n$ 时目标周长远大于 R。此处没有证明全程正偏差可求和，也没有把 (DY3) 的格点修正符号延伸到整个物理窗口。若暂缓采用 SH，可用 [ETD51 CU5](../etd51-cycle-distinguishability-20270101/CUBIC.md) 原来的 $R,H$ 做独立回退，将 (DY2) 与 (DY1) 右端改为 $C[(J/H)^4+J/R+J^2R/\sqrt\beta]$（单点处 J 换为 j），可保留到 $J=O(H)$ 的正偏差总和界。
