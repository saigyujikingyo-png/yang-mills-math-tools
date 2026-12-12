# 第 73 轮　原格最低张量隙的分裂和谱的对数斜率

研究对象是三维周期空间上的四维各向同性 Wilson 原转移，在原时间真空中作 Gauss 投影，保留中心扇区。取紧连通单群及固定忠实酉表示，度量由归一实迹给出。先固定空间三边 \(L_i\ge4\)，也允许最大格长 \(L=\beta^{o(1)}\) 和 \(\beta\to\infty\)。涉及立方表示和一档五种尺寸的结果取正方三维环面。

**第一条中性隙的读法。** 基本 \(SU(2)\) 令 \(\kappa=(\beta L^3)^{-1/3}\)、\(\alpha=(4/\beta)^{1/3}\)。第 71、72 轮定位的首个中性五维簇分裂成二维对角表示 \(\mathrm E\) 与三维非对角表示 \(\mathrm T_2\)，重数分别为二和三。两条真能量隙之差满足
\[
    1.100327<\lim(\delta_{\mathrm T_2}-\delta_{\mathrm E})/\kappa^3<1.100337.
\]
**一枚基本面半迹**的去真空相关的精确长时衰减率是 \(\delta_{\mathrm E}\)。其归一平方投影超过 \(0.127\kappa^2/L^6\)。一组同一顶点的两面词可独立读 \(\mathrm T_2\)。支撑占整条轴的绕圈交换子给另一个权重不消失的版本。

**尺寸对数。** \(Y=L\delta_{\rm E}\) 或 \(L\delta_{\rm T_2}\) 的真实前四项为
\[
 Y=d_1\alpha+d_2(L)\alpha^2+d_{3,\gamma}(L)\alpha^3
   +\left[\frac{11d_1}{36\pi^2}\log L+C_\gamma+O(L^{-2})\right]\alpha^4
   +O((1+L)^C\alpha^5).
\]
\(d_1\in(1.8977794156,1.8977794260)\)，\(d_2(\infty)\in(-0.62854700,-0.62854623)\)，\(d_3(\infty)\in(-0.1532184,-0.1527866)\)。\(C_{\mathrm T_2}-C_{\rm E}\) 在 \((0.04409125,0.04409167)\) 内。一般群以 \(t=\beta^{-1/3}\) 写，有序簇的相对对数系数是 \(11C_{\rm Ad}/(72\pi^2)\)。固定倍比的极限可用两种格长三档耦合，或同一耦合五种格长消去低阶未知数。

本页的质量以逆格步为单位。指定裸耦合沿对数轨迹走向连续时，上述空间盒的**物理边长趋于零**。这里没有控制 \(L\asymp1/a\) 或无界物理空间上的真实热熵，也未证明在各支撑相上的共同正质量隙。中心带电的近真空能级另见第 71 轮。

## 复算与审查顺序

1. [SPLIT](math_tools/handoffs/2026-12-12/spatial-anisotropy73/SPLIT.md) 给三阶约化的短证。[原电核](math_tools/handoffs/2026-12-12/small-coulomb73/README.md) 给三阶电余项和动量矩。[完整四阶](math_tools/handoffs/2026-12-12/small-shape73/BLOCK.md) 给 \(H\) 的每个真实簇上的矩阵，包括非交换背景、切片变换和跨步激发回返。[ANGULAR](math_tools/handoffs/2026-12-12/small-shape73/ANGULAR.md) 给形状有限项的速度。
2. [RESPONSE](math_tools/handoffs/2026-12-12/spatial-anisotropy73/RESPONSE.md) 计算慢预解和力平方。[整数张量波](math_tools/handoffs/2026-12-12/small-numeric73/README.md) 用两套微分和投影误差求两种立方态之差。[CUBE](math_tools/handoffs/2026-12-12/spatial-anisotropy73/CUBE.md) 合成三阶和严格排序。[LOCAL](math_tools/handoffs/2026-12-12/spatial-anisotropy73/LOCAL.md)、[LARGE](math_tools/handoffs/2026-12-12/small-numeric73/LARGE.md) 与 [FILTER](math_tools/handoffs/2026-12-12/spatial-anisotropy73/FILTER.md) 给原环可读性。
3. [FINITE](math_tools/handoffs/2026-12-12/spatial-anisotropy73/FINITE.md) 和 [STEP](math_tools/handoffs/2026-12-12/spatial-anisotropy73/STEP.md) 推出尺寸对数及配准。[RUN](math_tools/handoffs/2026-12-12/small-shape73/RUN.md) 证明五尺寸权稳定。[BREAK](math_tools/handoffs/2026-12-12/spatial-anisotropy73/BREAK.md) 单独求无量纲张量分裂的四阶极限。
4. [SOURCES](math_tools/handoffs/2026-12-12/spatial-anisotropy73/SOURCES.md) 列出来源、刊本小数的交叉核对和重点反驳项。当前结论为数学推导、整数残差和有限检验。未新增生产链，没有把整份解析证明形式化。

发行包解压后运行下列命令。依赖 Python 3 与 NumPy，离线，不修改归档。原仓库内可把第二条路径中的目录换成 small-coulomb73、small-numeric73、small-shape73 分别复算。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B replay-all.py
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/spatial-anisotropy73/check.py
~~~

主入口以三次逐阶酉旋转独立核对重谱归一，复算四阶差与尺寸斜率的有理区间，并用上一轮整数波验算慢预解。子目录检验各自的电系数、立方谐波、谱误差和格和。连续性、全空间价和无限格取极限处须随证明核查。
