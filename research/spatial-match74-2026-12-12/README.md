# 第 74 轮　原 Wilson 谱四阶有限项、局域标量和不同表示的配准

取紧连通单 Lie 群及固定忠实酉表示，度量为归一实迹。空间三周期 \(L_i\ge4\)，取固定格长或令 \(L=\max L_i=\beta^{o(1)}\) 和 \(\beta\to\infty\)。时间用 Gauss 投影的原 Wilson 转移，格能从该转移真谱取负对数。两项主要结果如下。

**同一 Lie 代数的两种作用。** 在共同参考内积下，记归一实迹度量的倍数 \(m_\rho\)，Casimir 算子为 \(\mathsf C_\rho\)，\(r_\rho=\operatorname{Tr}\mathsf C_\rho^2/\operatorname{Tr}\mathsf C_\rho\)。用 \(b=m_\rho\beta_\rho\) 配二次项。以 \(h=(bV)^{-1/3}\) 记慢谱尺度，\(V=L_1L_2L_3\)。对同一固定慢簇每条有序激发，在各自固定中心扇区内，减真空的格隙满足
\[
 \delta^\sigma_j\big(b+(r_\sigma-r_\rho)c_L\big)
      =\delta^\rho_j(b)+O((1+L)^C h^5),\qquad
 c_L=1-\frac1V\sum_{p\ne0}\sqrt{\frac{\ell_p}{4+\ell_p}}>\frac14 .
\]
这里 \(\ell_p=\sum_i(2-2\cos p_i)\)。全部空间格长增长时 \(c_L\to1/4\)。基本 \(SU(2)\) 到自旋一 \(SO(3)\)，按基本表示度量，需把后者的 \(b\) 增加 \(5c_L\)。完整热迹中的中心重数仍不同。

**立方基本 \(SU(2)\)。** 用 \(L\delta\) 和 \(\alpha=(4/\beta)^{1/3}\)，四阶为 \(\alpha^4[11\Delta e\log L/(36\pi^2)+C_\gamma+O(L^{-2})]\)，\(\Delta e\) 是首阶系数。两个张量和下一条标量的有限项分别为

| 中性通道 | 首阶约值 | \(C_\gamma\) 的有理开区间 |
|---|---:|---|
| 对角张量 \({\rm E}\) | 1.897779425825 | (.0267848217, .0267848226) |
| 非对角张量 \({\rm T}_2\) | 1.897779425825 | (.0708762784, .0708762793) |
| 标量 \({\rm A}'_1\) | 2.269638487938 | (−.005082948, −.005082932) |

四阶的非交换公共系数按直接势的约定在 \((.6025196953480380,.6025196953480387)\)。三个通道均可用支撑在固定格点邻域的基本面构造读数，取四档裸耦合和各两个格时距即可提取各自的四阶有限项。该提取对真期望成立。

## 依据及复算

1. [曲率切向](math_tools/handoffs/2026-12-12/small-shape74/TANGENT.md)、[切片修正](math_tools/handoffs/2026-12-12/small-shape74/SLICE.md) 给原磁 Hessian 的系数。[轴对式](math_tools/handoffs/2026-12-12/small-shape74/PAIR.md) 与 [REDUCE](math_tools/handoffs/2026-12-12/spatial-match74/REDUCE.md) 给两种证明。[HEAT](math_tools/handoffs/2026-12-12/spatial-match74/HEAT.md)、[AXIAL](math_tools/handoffs/2026-12-12/small-shape74/AXIAL.md) 以不同收敛级数复算常数。[独立格求和](math_tools/handoffs/2026-12-12/small-coulomb74/README.md) 检验直接势约定。
2. [MATCH](math_tools/handoffs/2026-12-12/spatial-match74/MATCH.md) 证明任意格长的表示配准。[WINDING](math_tools/handoffs/2026-12-12/small-shape74/WINDING.md) 量化最短轴控制的绕数误差。[归一核对](math_tools/handoffs/2026-12-12/small-shape74/MATCH.md) 明确一圈耦合常数的关系。[SOURCES](math_tools/handoffs/2026-12-12/spatial-match74/SOURCES.md) 保留旧表的末位差异和优先反驳项。
3. [整数波](math_tools/handoffs/2026-12-12/small-numeric74/RADIAL.md) 给径向响应、带符号预解与误差。[DIRECT](math_tools/handoffs/2026-12-12/spatial-match74/DIRECT.md) 合成三行极限值。[SCALAR](math_tools/handoffs/2026-12-12/spatial-match74/SCALAR.md) 以同一原真空的局域观测提取。

在发行包根目录运行第一行，在项目根运行第二行。使用 Python 3、SymPy 和 NumPy，离线，不需新链。四个目录各有独立检查，有限运算没有替代谱簇、渐近误差和算子域的证明。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B replay-all.py
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/spatial-match74/check.py
~~~

**物理尺度。** 这里有限和增长的格盒在指定对数裸轨迹下物理尺寸均趋零，固定格支撑也趋零。尚缺同一物理体积下的细化、无界空间以及每个支撑相对稠密局域词的统一正指数。本轮未证明克雷问题的质量间隙。
