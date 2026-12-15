# 第 114 轮　排除临界原子，比较同一热时间的相邻动量

沿用[第 113 轮](math_tools/handoffs/2026-12-15/physical-modular113/README.md)的十月 Wilson 运行、原群、同一历史、全 Gauss 谱和带整数平移标记的剩余表。令 \(K_n(t)\) 是空间 \((4,8,32)u_n\)、热时间 \(tu_n\) 的首根归零普通迹，\(u_n=2^n u_0\)，
\[
 X_n=K_n(1)^2/K_n(2),\qquad
 J_n=\log\frac{\sqrt{K_n(1)K_n(32)}}{K_n(33/2)} .
\]
本轮要求 \(X_nJ_n=O(1)\) 和 \(b_n\to0\)，其中 \(b_n\) 是共同四体积减法下 \(u_n\) 立方的首指数。先固定有限物理前缀和精度，沿原历史取充分晚外盒、依该盒而定的充分细原格。再在实表上沿层号取带标记聚点 \(G=\lim(Z_n-h_n)\)。后面的缩放、伸长、温度和动量极限都在该表上。

**离原命题最近的一步**是 [V42–V43](math_tools/handoffs/2026-12-15/physical-cone114/README.md)。在上述条件及原相传递、[W17](math_tools/handoffs/2026-12-14/physical-winding108/SIX.md) 的接口下，若无严格初值，必须有
\[
 \liminf_n X_nJ_n\ge \tfrac12(1-e^{-31\pi/32})^2\,512^{-13/12}>1/2000 .
\]
因此在全尾条件成立时，有一列 \(X_nJ_n\le1/2000+o(1)\) 即足以过关。这条短推导用同面积比较中的非负积分和三方向逐轴伸长，独立于下面的长轴极限分析。**未在真实运行上证明所需上端或全尾条件，未证共同正质量间隙。**

## 1　临界分支的处理次序

保持两根旁观空间边 \(Y,Z>0\)。让纵长 \(x\) 先趋无穷，\(\omega_h\) 是按旁观整数 \(h\) 分解的质量平方测度。令 \(D=8\omega_0\{0\}\)。另外可以把时间和纵长按固定比例一起放大，扣同面积方形值得到双长轴表 \(\mathcal F\)。

* [严格余量平方谱 E1–E21](math_tools/handoffs/2026-12-15/physical-energy114/README.md) 用模反演、纵整数平移的平方谱与算术密度，得到 \(D=0\)。[独立核查](math_tools/handoffs/2026-12-15/physical-energycheck114/README.md) 给联合正测度和有限维版本。\(D\) 与原热迹二阶导数的零点质量 \(2A_G\) 含义不同。
* [复时间边界 B1–B7](math_tools/handoffs/2026-12-15/physical-boundary114/BOUNDARY.md) 将任一正频原子转为尖点导数的幂次下端。[整数平方和 B8–B15](math_tools/handoffs/2026-12-15/physical-boundary114/DICHOTOMY.md) 在 \(D=0\) 时排除这个下端。于是 \(\mathcal F=0\)，每个非零纵整数上每个固定的有序编号都有 \(xE_i(x)\to\infty\)。[C1–C14](math_tools/handoffs/2026-12-15/physical-cusp114/README.md) 给另一条证明。
* [C15–C35](math_tools/handoffs/2026-12-15/physical-cusp114/README.md) 回到有限 \(x\)，所有非零纵标记有共同严格正能量下端。非空时其最低能量趋于某个 \(\gamma(Y,Z)>0\)，质量平方测度在 \([0,\gamma^2)\) 无权。在整族条件下，三维非零标记能量下端可取常数除以第二长的空间边。第二长边也增大时，这个界仍会退化。

## 2　从单个原始绕向到逐行最低能量

[B16–B23](math_tools/handoffs/2026-12-15/physical-boundary114/PRIMITIVE.md) 在同面积的全角上选取最短原始向量。公式只丢关于面积平方根指数小的误差，并保留所有分母的 Ramanujan 和。[B24–B28](math_tools/handoffs/2026-12-15/physical-boundary114/SHELL.md) 用实时间平均证明小动量版本。对任意 \(P<\infty\)，有
\[
     \sup_{0<|p_m|\le P}
       |E_m(x)-\sqrt{\gamma^2+p_m^2}|\to0,\qquad p_m=2\pi m/x .
\]
这里 \(E_m\) 取该整数上所有旁观标记的最低能量。[B29–B35](math_tools/handoffs/2026-12-15/physical-boundary114/BESSEL.md) 用同一固定热时间的实半圆积分直接证明，并比较相邻整数的完整热和。[U1–U32](math_tools/handoffs/2026-12-15/physical-boost114/README.md) 用两条独立移线方法证明、量化热和比并得到局部高斯极限。另用 B31 给出增长动量窗的界。能量绝对误差在 \(|p_m|=o(\sqrt{x/\log x})\) 时趋零，质量平方误差在 \(|p_m|=o((x/\log x)^{1/5})\) 时趋零。零行只在扣除同面积方形后参加热和比较。未给单个旁观整数的等式，也没有把纵向阈值认作无限体积中的粒子极点。

## 3　两根空间边同时变大

[两方向的逐根比较及算术重组 V1–V41](math_tools/handoffs/2026-12-15/physical-cone114/README.md) 与 [真实空间的双长轴 X1–X36](math_tools/handoffs/2026-12-15/physical-extend114/README.md) 约束第二个连续动量的临界指数，并给有限盒的方向窗计数。X34、X36 还将固定第三边时能量是否触零化为正方形上固定标记 (1,0,0) 的检验。前者 §§1–5、后者的 X1 和本轮 B16–B23 分别可独立使用。[C36–C47](math_tools/handoffs/2026-12-15/physical-cusp114/README.md) 对临界系数和旁观标记另有检验。使用各页的 \(M\) 时须看清是全部三维非零标记，还是仅纵整数非零。随层号移动的三维全零标记根不在后一类里。

## 4　复算范围

从项目根按每个目录单独运行标准库程序。

~~~sh
for part in boundary energy energycheck cusp cone extend boost
do
  python3 -I -B "math_tools/handoffs/2026-12-15/physical-${part}114/check.py" || exit 1
done
~~~

本页的程序核对 432 组倒数相位、87,358 个最短向量问题、63 个含变号绕向和的 Fourier 积分、242 组移线和极值、168 组半圆积分及 5,427 组双曲极值参数。两份数值积分的最大归一化偏差分别为 \(1.08\,10^{-10},3.68\,10^{-15}\)。其余目录另列自己的反向测试。所有有限测试只检查相应公式和样例。解析延拓、整数谱存在性、极限和原始物理条件保留纸面论证。本轮没有新增生产抽样。
