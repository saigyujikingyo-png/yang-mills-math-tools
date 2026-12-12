# 第 67 轮独立核查　短圆、常值低模与整片热迹

结论均在固定正维紧连通矩阵群及忠实酉表示上取得。取普通四维各向同性 Wilson 作用和概率 Haar，保留全 Gauss 投影与全部中心扇区。时间与空间长度均按格步。记 \(T\) 为除以真实第一本征值的正转移，\(S(t)=\log\operatorname{Tr}T^t,\ S_2(t)=2S(t)-S(2t)\)。\(V\) 为三维空间点数，\(h=\log(2+\beta)\)。

## 主要结论

**长空间轴上的热熵。** 取 \(m\) 为不超过 \(\sqrt\beta h^{-1/4}\) 的最大二幂。三个空间周期均至少 \(2m\)，最长周期至少 \(\sqrt\beta h^{3/4}\)，则 [BUDGET (M4)](BUDGET.md) 给
\[
           S(t)\le S_2(t)\le C_G V\beta^{-3/2}h^{3/4},
                       \qquad t\ge m.
\]
同一有限空间上两张完整片间隔至少 \(m\) 时，互信息可用此上端的两倍。热力学压力的每点展开见 [BUDGET §4](BUDGET.md)。固定裸参数下的多轴推广没有变动作用或挑选扇区。

**小长宽比的精确截距。** \(d=\dim G,\ z=\dim Z(\mathfrak g)\)，\(u\) 为 \(\mathfrak{su}(2)\) 简单理想个数。取 \(\beta^{1/4}\le m\le c_G\sqrt\beta\) 的二幂，在三条偶空间周期各属 \([m,2m]\) 的原格上，
\[
    S(m),\ S_2(m)
       = (d/2+z)\log\beta+u\log\log\beta+
                 O_G(1+\beta^{-2}m^4\log(2m)).
\]
上式分别对两个量成立。取 \(m\asymp c_0\sqrt\beta\) 且 \(c_0\) 足够小时，两者都至少为 \((d/2+z)\log\beta/2\)。所以 [第 66 轮 SHARP](../spatial-maxwell66/SHARP.md) 的对数在这一长宽比下有真实下端。\(m\asymp\sqrt\beta h^{-1/4}\) 时误差有界，主项在长度改变时保持相同，可以在最长轴的首值估计中减掉。取 \(G=SU(2)\) 时，截距为 \(\frac32\log\beta+\log\log\beta\)。

**两片的 Maxwell 主项。** 在立方空间 \(L\ge\lfloor\sqrt\beta\rfloor\)，[RATE (G1)–(G2)](RATE.md) 将 [第 66 轮短圆估计](../spatial-maxwell66/FAR.md) 的误差参数改为 \(\beta^{-1/2}\)。固定 \(L,\beta\) 先取时间真空。令 \(w\to\infty,\ w=o(\beta^{1/8})\)，则 \(w^3 I_\infty(w)/V\to d\pi^2/720\)。在相同增长范围的偶时间周期 \(N\)，对径的 \(N^3 I_N(N/2)/V,\ N^3 S_2(N)/V\) 都趋于 \(d\pi^2/24\)。

## 证明次序

1. [AUDIT](AUDIT.md) 记录原稿审计、已更正的 Dirichlet 分母及未核事项。[PATHS](PATHS.md) 将端点比较推广到带标号的重复路径，[CHART](CHART.md) 用每个小胞的一个独立旋转保留少量纵向坐标，[CYLINDER](CYLINDER.md) 用切面二维生成树保留全部跨缝 Haar 主项。这三步给 [RATE](RATE.md) 的桥和真空比较。
2. [ZERO](ZERO.md) 分解四个低模矩阵的有限半径积分。[DET](DET.md) 逐频处理非交换扭转，舍去的零模精确贡献 \(2k\log m\)。[LOW](LOW.md) 将它与商体积和常值方向的体积配对，给出两圆配分的共同截距。[MASS](MASS.md) 以平坦背景的行列式二次变分，消掉首个体积系数中多余的对数。
3. [COVER](COVER.md) 用多组有限端点投影将漏图概率压至指定负幂。[READ](READ.md) 在空间片单独读取三个绕圈的共同共轭类，给定图内的误差矩。[TUBE](TUBE.md) 证明时间低模积分正好补偿空间共轭轨道的网数，包括稳定子退化。[BUDGET](BUDGET.md) 先得到同一真概率下两片失配与一片小球的联合上端，再用正核平方和行 Cauchy 转到完整热迹。最后延长最长轴，余下两轴沿用普通热概率的 Jensen 界。

## 使用边界

给定的对数裸参数轨迹上，所有新增可控格步区间的起点仍对应趋零的物理长度。热熵密度尚要乘 \(V\asymp(R/a_{\rm lat})^3\)。小盒的低模截距不能按独立盒直接复制到物理大盒。新的上端还不足以证明指定连续理论的正质量隙。原件、前轮依赖、对照文献、离线标准库检查命令和结果均见 [SOURCES](SOURCES.md)。
